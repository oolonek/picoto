#[path = "adduct_batch.rs"]
mod input;
#[path = "adduct_raw.rs"]
mod raw;
#[path = "adduct_shape.rs"]
mod shape;

use crate::files::{digest, install, table};
use anyhow::{Context, Result, bail, ensure};
use clap::Parser;
use indicatif::{ProgressBar, ProgressStyle};
use input::{Bundle, Observation, Row, Source, SpectrumLink, TraceLine};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::{self, File},
    path::{Path, PathBuf},
};

#[derive(Parser)]
#[command(about = "Test pairwise singly charged ion-form hypotheses on native batch trace points")]
pub(crate) struct Command {
    /// Existing Picoto batch directory.
    bundle: PathBuf,
    /// New output directory outside the batch.
    output: PathBuf,
    #[arg(long)]
    raw_root: PathBuf,
    /// Relative neutral-mass tolerance in parts per million.
    #[arg(long, default_value_t = 5.0)]
    mass_ppm: f64,
    /// Absolute floor for neutral-mass tolerance in daltons.
    #[arg(long, default_value_t = 0.002)]
    mass_floor_da: f64,
    /// Maximum native apex separation in seconds.
    #[arg(long, default_value_t = 2.0)]
    max_apex_seconds: f64,
    /// Minimum within-injection Pearson correlation.
    #[arg(long, default_value_t = 0.9)]
    min_shape_r: f64,
    /// Allow complete shared half-height cores to qualify peaks with unequal tails.
    #[arg(long, value_enum, default_value = "whole-trace")]
    shape_coverage: shape::Coverage,
    /// Minimum distinct nonblank co-detections passing every gate. Must be at least two.
    #[arg(long, default_value_t = 2)]
    min_injections: usize,
}

type Forms = [(&'static str, f64); 4];
const POSITIVE: Forms = [
    ("[M+H]+", 1.007276467),
    ("[M+NH4]+", 18.033825553),
    ("[M+Na]+", 22.989220702),
    ("[M+K]+", 38.963157906),
];
const NEGATIVE: Forms = [
    ("[M-H]-", -1.007276467),
    ("[M+Cl]-", 34.969401262),
    ("[M+HCOO]-", 44.998202851),
    ("[M+CH3COO]-", 59.013852915),
];

#[derive(Default)]
struct Pair {
    rows: [usize; 2],
    forms: [usize; 2],
    supporting: usize,
    weak: usize,
    conflicting: usize,
}

#[derive(Clone, Copy, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
enum Disposition {
    Supported,
    ReplicatedIncomplete,
    Insufficient,
    Conflicting,
    Ambiguous,
}

impl Command {
    fn tolerance(&self, neutral: f64) -> f64 {
        self.mass_floor_da.max(neutral * (self.mass_ppm * 1e-6))
    }

    fn pairs(&self, rows: &[Row], forms: &Forms, alignment_window: f64) -> Vec<Pair> {
        let mut ordered: Vec<_> = (0..rows.len()).collect();
        ordered.sort_by(|&first, &second| {
            rows[first]
                .mz
                .total_cmp(&rows[second].mz)
                .then(first.cmp(&second))
        });
        let mut pairs = Vec::new();
        for &first in &ordered {
            for (lower, &(_, lower_shift)) in forms.iter().enumerate() {
                let neutral = rows[first].mz - lower_shift;
                if neutral <= 0.0 {
                    continue;
                }
                let tolerance = self.tolerance(neutral);
                for (upper, &(_, upper_shift)) in forms.iter().enumerate().skip(lower + 1) {
                    let target = neutral + upper_shift;
                    let start =
                        ordered.partition_point(|&index| rows[index].mz < target - tolerance);
                    for &second in &ordered[start..] {
                        if rows[second].mz > target + tolerance {
                            break;
                        }
                        if rows[second].mz <= rows[first].mz
                            || rows[second].mz <= upper_shift
                            || (rows[first].aligned_rt_seconds - rows[second].aligned_rt_seconds)
                                .abs()
                                > alignment_window
                        {
                            continue;
                        }
                        pairs.push(Pair {
                            rows: [first, second],
                            forms: [lower, upper],
                            ..Pair::default()
                        });
                    }
                }
            }
        }
        pairs
    }
}

struct Primary {
    trace: usize,
    mass: f64,
    seconds: f64,
    height: f64,
    apex: String,
    points: usize,
}

#[derive(Default)]
struct Injection {
    primary: BTreeMap<usize, Primary>,
    trace_rows: HashMap<usize, usize>,
    charge_scans: HashMap<String, Vec<usize>>,
    requests: Vec<raw::TraceRequest>,
}

impl Injection {
    fn add(&mut self, row: usize, observation: Observation) -> Result<()> {
        let primary = Primary {
            trace: observation
                .trace_index
                .context("missing primary trace index")?,
            mass: observation.mz.context("missing observed mass")?,
            seconds: observation.raw_rt_seconds.context("missing native time")?,
            height: observation.height.context("missing trace height")?,
            apex: observation.apex_scan_id,
            points: observation
                .ms1_data_points
                .context("missing contributor count")?,
        };
        ensure!(
            observation.reason == "primary_ms1"
                && primary.mass.is_finite()
                && primary.mass > 0.0
                && self.trace_rows.insert(primary.trace, row).is_none(),
            "invalid or reused primary trace"
        );
        self.primary.insert(row, primary);
        Ok(())
    }

    fn request(&mut self, line: TraceLine) -> Result<()> {
        let Some(row) = self.trace_rows.get(&line.trace_index) else {
            return Ok(());
        };
        let observed = &self.primary[row];
        ensure!(
            !line.scan_lapse
                && !line.contested
                && line.mz == observed.mass
                && line.raw_rt_seconds == observed.seconds
                && line.height == observed.height
                && line.apex_scan_id == observed.apex,
            "primary observation conflicts with trace {}",
            line.trace_index
        );
        let contributors: Vec<(String, usize)> = serde_json::from_str(&line.contributors)?;
        ensure!(
            contributors.len() == observed.points,
            "contributor count mismatch"
        );
        self.requests.push(raw::TraceRequest {
            trace_index: line.trace_index,
            contributors,
            apex_scan_id: line.apex_scan_id,
            native_apex_seconds: line.raw_rt_seconds,
            height: line.height,
        });
        Ok(())
    }
}

struct Scoring<'a> {
    command: &'a Command,
    forms: &'a Forms,
    polarity: i8,
    rows: &'a [Row],
    /// Only the lower-mass endpoint schedules a given pair for scoring.
    outgoing: Vec<Vec<usize>>,
    charge_conflicts: HashSet<usize>,
    pairs: Vec<Pair>,
    evidence: csv::Writer<File>,
}

impl Scoring<'_> {
    fn injection(&mut self, source: &Source, raw_root: &Path, injection: Injection) -> Result<()> {
        let path = source.resolve(raw_root)?;
        let (profiles, charged) = raw::profiles(
            &path,
            &source.raw_sha256,
            self.polarity,
            injection.requests,
            &injection.charge_scans,
        )?;
        ensure!(
            profiles.len() == injection.primary.len(),
            "missing native trace in {}",
            source.acquisition_id
        );
        self.charge_conflicts
            .extend(charged.iter().map(|trace| injection.trace_rows[trace]));
        for (&row, left) in &injection.primary {
            for &index in &self.outgoing[row] {
                let pair = &mut self.pairs[index];
                let Some(right) = injection.primary.get(&pair.rows[1]) else {
                    continue;
                };
                let first_mass = left.mass - self.forms[pair.forms[0]].1;
                let second_mass = right.mass - self.forms[pair.forms[1]].1;
                let delta = second_mass - first_mass;
                let apex_delta = (left.seconds - right.seconds).abs();
                let shape = shape::compare(
                    &profiles[&left.trace],
                    &profiles[&right.trace],
                    [left.height, right.height],
                    self.command.shape_coverage,
                );
                let reason = if charged.contains(&left.trace) || charged.contains(&right.trace) {
                    "charge_conflict"
                } else if first_mass <= 0.0
                    || second_mass <= 0.0
                    || delta.abs() > self.command.tolerance(first_mass)
                {
                    "mass_conflict"
                } else if apex_delta > self.command.max_apex_seconds {
                    "apex_conflict"
                } else if let Some(pearson) = shape.pearson {
                    if pearson >= self.command.min_shape_r {
                        "supports"
                    } else {
                        "shape_conflict"
                    }
                } else {
                    "insufficient_profile"
                };
                match reason {
                    "supports" => pair.supporting += 1,
                    "insufficient_profile" => pair.weak += 1,
                    _ => pair.conflicting += 1,
                }
                let values = (
                    index + 1,
                    &source.acquisition_id,
                    &self.rows[row].batch_feature_id,
                    &self.rows[pair.rows[1]].batch_feature_id,
                    left.trace,
                    right.trace,
                    first_mass,
                    second_mass,
                    delta,
                    left.seconds,
                    right.seconds,
                    apex_delta,
                    shape.shared,
                    shape.fraction,
                    shape.pearson,
                    reason,
                );
                if self.command.shape_coverage == shape::Coverage::SharedCore {
                    self.evidence.serialize((
                        values,
                        shape.core.map(|counts| counts.shared),
                        shape.core.map(|counts| counts.first),
                        shape.core.map(|counts| counts.second),
                    ))?;
                } else {
                    self.evidence.serialize(values)?;
                }
            }
        }
        Ok(())
    }

    fn disposition(&self, pair: &Pair) -> Disposition {
        if pair.conflicting > 0
            || pair
                .rows
                .iter()
                .any(|row| self.charge_conflicts.contains(row))
        {
            Disposition::Conflicting
        } else if pair.supporting < self.command.min_injections {
            Disposition::Insufficient
        } else if pair.weak > 0 {
            Disposition::ReplicatedIncomplete
        } else {
            Disposition::Supported
        }
    }

    fn write_pairs(&self, directory: &Path) -> Result<()> {
        let mut claims = HashMap::<usize, (usize, HashMap<usize, usize>)>::new();
        let mut competing_at = HashMap::new();
        let mut record_claim = |pair: &Pair, disposition| {
            for side in 0..2 {
                let (form, partners) = claims
                    .entry(pair.rows[side])
                    .or_insert_with(|| (pair.forms[side], HashMap::new()));
                if *form != pair.forms[side]
                    || partners
                        .insert(pair.forms[1 - side], pair.rows[1 - side])
                        .is_some_and(|other| other != pair.rows[1 - side])
                {
                    competing_at.entry(pair.rows[side]).or_insert(disposition);
                }
            }
        };
        let mut review = Vec::new();
        for pair in &self.pairs {
            match self.disposition(pair) {
                Disposition::Supported => record_claim(pair, Disposition::Supported),
                Disposition::ReplicatedIncomplete => review.push(pair),
                _ => {}
            }
        }
        for pair in review {
            record_claim(pair, Disposition::ReplicatedIncomplete);
        }
        let mut writer = table(
            &directory.join("relationships.tsv"),
            &[
                "relationship_id",
                "feature_a",
                "feature_b",
                "form_a",
                "form_b",
                "neutral_mass_da",
                "neutral_delta_da",
                "supporting_injections",
                "insufficient_profile_injections",
                "conflicting_injections",
                "known_charge_conflict",
                "disposition",
                "competing_assignment",
            ],
        )?;
        for (index, pair) in self.pairs.iter().enumerate() {
            let [left, right] = pair.rows.map(|row| &self.rows[row]);
            let [first, second] = pair.forms.map(|form| self.forms[form]);
            let masses = [left.mz - first.1, right.mz - second.1];
            let mut disposition = self.disposition(pair);
            let competing_assignment = match disposition {
                Disposition::Supported => Some(
                    pair.rows
                        .iter()
                        .any(|row| competing_at.get(row) == Some(&Disposition::Supported)),
                ),
                Disposition::ReplicatedIncomplete => {
                    Some(pair.rows.iter().any(|row| competing_at.contains_key(row)))
                }
                _ => None,
            };
            if disposition == Disposition::Supported && competing_assignment == Some(true) {
                disposition = Disposition::Ambiguous;
            }
            writer.serialize((
                index + 1,
                &left.batch_feature_id,
                &right.batch_feature_id,
                first.0,
                second.0,
                (masses[0] + masses[1]) * 0.5,
                masses[1] - masses[0],
                pair.supporting,
                pair.weak,
                pair.conflicting,
                pair.rows
                    .iter()
                    .any(|row| self.charge_conflicts.contains(row)),
                disposition,
                competing_assignment,
            ))?;
        }
        writer.flush()?;
        Ok(())
    }
}

pub(crate) fn run(command: Command) -> Result<()> {
    ensure!(
        command.mass_ppm.is_finite()
            && (0.0..1e6).contains(&command.mass_ppm)
            && command.mass_floor_da.is_finite()
            && command.mass_floor_da >= 0.0
            && command.mass_floor_da.max(command.mass_ppm) > 0.0
            && command.max_apex_seconds.is_finite()
            && command.max_apex_seconds >= 0.0
            && (0.0..=1.0).contains(&command.min_shape_r)
            && command.min_injections >= 2,
        "invalid mass, shape, apex or replicate gate"
    );
    let root = command.bundle.canonicalize()?;
    let raw_root = command.raw_root.canonicalize()?;
    let parent = command
        .output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
        .canonicalize()?;
    ensure!(
        !parent.starts_with(&root) && !command.output.try_exists()?,
        "output must be a new directory outside the batch"
    );
    let staging = tempfile::tempdir_in(parent)?;
    let provenance = fs::read(root.join("provenance.json"))?;
    let bundle: Bundle = serde_json::from_slice(&provenance)?;
    ensure!(
        bundle.schema_version == 1
            && !bundle.sources.is_empty()
            && bundle.scientific_settings.match_rt_seconds.is_finite()
            && bundle.scientific_settings.match_rt_seconds > 0.0,
        "unsupported batch schema or settings"
    );
    let (polarity, forms) = match bundle.scientific_settings.polarity.as_str() {
        "positive" => (1, &POSITIVE),
        "negative" => (-1, &NEGATIVE),
        _ => bail!("unsupported polarity"),
    };
    let mut raw_hashes = HashSet::new();
    let mut source_index = HashMap::new();
    for (index, source) in bundle.sources.iter().enumerate() {
        ensure!(
            raw_hashes.insert(&source.raw_sha256)
                && source_index
                    .insert(source.acquisition_id.as_str(), index)
                    .is_none()
                && matches!(source.sample_type.as_str(), "blank" | "sample" | "QC"),
            "duplicate acquisition, repeated raw content or invalid role"
        );
    }
    let progress = ProgressBar::new(bundle.sources.len().try_into()?);
    progress.set_style(ProgressStyle::with_template(
        "{msg} [{bar:24.cyan/blue}] {pos}/{len} files {elapsed_precise}",
    )?);
    progress.set_message("Indexing adduct candidates");
    progress.force_draw();
    let mut rows = Vec::new();
    bundle.table(&root, "matrix.tsv", |row: Row| {
        ensure!(
            row.mz.is_finite()
                && row.mz > 0.0
                && row.aligned_rt_seconds.is_finite()
                && !row.batch_feature_id.is_empty(),
            "invalid aligned row"
        );
        rows.push(row);
        Ok(())
    })?;
    ensure!(
        {
            let mut identifiers = HashSet::with_capacity(rows.len());
            rows.iter()
                .all(|row| identifiers.insert(row.batch_feature_id.as_str()))
        },
        "duplicate aligned row identifier"
    );
    let align_window = 2.0 * bundle.scientific_settings.match_rt_seconds + command.max_apex_seconds;
    let pairs = command.pairs(&rows, forms, align_window);
    let mut outgoing = vec![Vec::new(); rows.len()];
    let mut eligible = vec![false; rows.len()];
    for (index, pair) in pairs.iter().enumerate() {
        outgoing[pair.rows[0]].push(index);
        for row in pair.rows {
            eligible[row] = true;
        }
    }
    let mut injections: Vec<_> = bundle
        .sources
        .iter()
        .map(|_| Injection::default())
        .collect();
    let mut next_cell = 0;
    bundle.table(&root, "observations.tsv", |observed: Observation| {
        let row = next_cell / bundle.sources.len();
        let run = next_cell % bundle.sources.len();
        next_cell += 1;
        ensure!(
            rows.get(row)
                .is_some_and(|row| row.batch_feature_id == observed.batch_feature_id)
                && observed.acquisition_id == bundle.sources[run].acquisition_id
                && observed.clock_id == bundle.clock_id,
            "observations do not match the ordered batch matrix"
        );
        if eligible[row]
            && observed.state == "detected"
            && bundle.sources[run].sample_type != "blank"
        {
            injections[run].add(row, observed)?;
        }
        Ok(())
    })?;
    ensure!(
        next_cell == rows.len() * bundle.sources.len(),
        "incomplete observations table"
    );
    bundle.table(&root, "spectra.tsv", |link: SpectrumLink| {
        let run = *source_index
            .get(link.acquisition_id.as_str())
            .context("unknown spectrum acquisition")?;
        if injections[run].trace_rows.contains_key(&link.trace_index) {
            injections[run]
                .charge_scans
                .entry(link.native_scan_id)
                .or_default()
                .push(link.trace_index);
        }
        Ok(())
    })?;
    let mut evidence_fields = vec![
        "relationship_id",
        "acquisition_id",
        "feature_a",
        "feature_b",
        "trace_a",
        "trace_b",
        "neutral_a_da",
        "neutral_b_da",
        "neutral_delta_da",
        "apex_a_seconds",
        "apex_b_seconds",
        "apex_delta_seconds",
        "shared_scans",
        "shared_fraction",
        "shape_pearson_r",
        "evidence",
    ];
    if command.shape_coverage == shape::Coverage::SharedCore {
        evidence_fields.extend(["core_shared_scans", "core_points_a", "core_points_b"]);
    }
    let evidence = table(
        &staging.path().join("injection-evidence.tsv"),
        &evidence_fields,
    )?;
    let mut scoring = Scoring {
        command: &command,
        rows: &rows,
        forms,
        polarity,
        outgoing,
        pairs,
        charge_conflicts: HashSet::new(),
        evidence,
    };
    progress.set_message("Comparing native ion traces");
    let mut current = 0;
    let mut score_run = |index: usize, injection: Injection| {
        scoring
            .injection(&bundle.sources[index], &raw_root, injection)
            .with_context(|| format!("validating {}", bundle.sources[index].acquisition_id))?;
        progress.inc(1);
        Ok::<(), anyhow::Error>(())
    };
    bundle.table(&root, "traces.tsv", |line: TraceLine| {
        ensure!(
            line.run_index >= current
                && bundle
                    .sources
                    .get(line.run_index)
                    .is_some_and(|source| source.acquisition_id == line.acquisition_id),
            "invalid trace acquisition order"
        );
        while current < line.run_index {
            score_run(current, std::mem::take(&mut injections[current]))?;
            current += 1;
        }
        injections[current].request(line)
    })?;
    for (index, injection) in injections.into_iter().enumerate().skip(current) {
        score_run(index, injection)?;
    }
    scoring.evidence.flush()?;
    scoring.write_pairs(staging.path())?;
    let mut implementation = Sha256::new();
    for source in [
        include_str!("adducts.rs"),
        include_str!("adduct_raw.rs"),
        include_str!("adduct_shape.rs"),
        include_str!("adduct_batch.rs"),
        include_str!("files.rs"),
        include_str!("spectrum.rs"),
        include_str!("mzml.rs"),
        include_str!("mzxml.rs"),
    ] {
        implementation.update(source);
        implementation.update([0]);
    }
    let sources: Vec<_> = bundle.sources.iter().map(|source| json!({"acquisition_id":source.acquisition_id,"sample_type":source.sample_type,"raw_path":source.raw_path,"raw_sha256":source.raw_sha256})).collect();
    let members: BTreeMap<_, _> = [
        "matrix.tsv",
        "observations.tsv",
        "traces.tsv",
        "spectra.tsv",
    ]
    .into_iter()
    .map(|name| (name, &bundle.members_sha256[name]))
    .collect();
    let method = json!({
        "schema_version": 2,
        "method": "picoto-native-adduct-pairs-v2",
        "batch_digest": bundle.batch_digest,
        "batch_provenance_sha256": digest(&provenance),
        "consumed_members_sha256": members,
        "sources": sources,
        "polarity": bundle.scientific_settings.polarity,
        "forms_and_mass_shifts_da": forms,
        "cargo_lock_sha256": digest(include_bytes!("../Cargo.lock")),
        "algorithm_sha256": format!("{:x}", implementation.finalize()),
        "mass_ppm": command.mass_ppm,
        "mass_floor_da": command.mass_floor_da,
        "max_apex_seconds": command.max_apex_seconds,
        "aligned_candidate_window_seconds": align_window,
        "min_shape_r": command.min_shape_r,
        "min_injections": command.min_injections,
        "shape_coverage": command.shape_coverage,
        "min_shared_scans": shape::MIN_SHARED,
        "min_shared_fraction_of_longer_trace": shape::MIN_FRACTION,
        "min_shared_scans_per_flank": shape::MIN_FLANK,
        "flank_max_relative_height": 0.5,
        "shape": "Pearson on matched native contributor scans only. Both apices and both half-height flanks required.",
        "support": "Distinct nonblank primary co-detections only. Supported requires every joint profile to pass. Replicated incomplete requires the same minimum passing count and at least one incomplete profile. A conflicting mass, apex, assessed shape or known precursor charge vetoes both tiers.",
        "competing_assignment": "An endpoint claims incompatible ion forms or distinct partners for the same counterpart form among otherwise eligible direct pairs. Strict calls consider strict competitors only and become ambiguous when flagged. Replicated-incomplete calls consider both tiers and retain their review label. Empty for insufficient or conflicting evidence.",
        "interpretation": "Pairwise singly charged monomer hypotheses only. No structural or MS2 identity transfer."
    });
    fs::write(
        staging.path().join("provenance.json"),
        serde_json::to_vec_pretty(&method)?,
    )?;
    install(staging.path(), &command.output)?;
    progress.finish_with_message("Adduct report written");
    Ok(())
}
