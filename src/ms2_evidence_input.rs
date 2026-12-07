use super::{Settings, Source, Trace};
use anyhow::{Context, Result, ensure};
use csv::{ReaderBuilder, StringRecord};
use serde::Deserialize;
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs,
    path::Path,
};

use crate::files;

const MEMBERS: [&str; 5] = [
    "observations.tsv",
    "traces.tsv",
    "spectra.tsv",
    "unplaced_ms2.tsv",
    "batch_ms2.mgf",
];

#[derive(Deserialize)]
struct Provenance {
    schema_version: usize,
    scientific_settings: ScientificSettings,
    members_sha256: BTreeMap<String, String>,
    sources: Vec<Source>,
    batch_digest: String,
}
#[derive(Deserialize)]
struct ScientificSettings {
    polarity: String,
    detector: Detector,
    coverage: Coverage,
}
#[derive(Deserialize)]
struct Detector {
    max_ms2_rt_offset: f64,
    min_ms2_peaks: usize,
}
#[derive(Deserialize)]
struct Coverage {
    max_scan_gap_seconds: f64,
}

pub(super) struct Bundle {
    pub(super) settings: Settings,
    pub(super) sources: Vec<Source>,
    pub(super) members: BTreeMap<String, String>,
    pub(super) batch_digest: String,
    pub(super) provenance_sha256: String,
    pub(super) covered: HashSet<String>,
    pub(super) reserved: HashMap<String, HashSet<String>>,
    detected: Vec<HashMap<usize, String>>,
    source_indices: HashMap<String, usize>,
}

/// Reads the named columns in a frozen table, ignoring unrelated schema fields.
fn rows<const COUNT: usize>(
    root: &Path,
    name: &str,
    columns: [&str; COUNT],
    mut consume: impl FnMut([&str; COUNT]) -> Result<()>,
) -> Result<()> {
    let mut reader = ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(root.join(name))?;
    let headers = reader.headers()?;
    let mut indices = [0; COUNT];
    for (index, column) in columns.into_iter().enumerate() {
        let mut matches = headers
            .iter()
            .enumerate()
            .filter(|(_, header)| *header == column);
        indices[index] = matches
            .next()
            .with_context(|| format!("{name} missing column {column}"))?
            .0;
        ensure!(matches.next().is_none(), "{name} repeats column {column}");
    }
    let mut record = StringRecord::new();
    while reader.read_record(&mut record)? {
        consume(indices.map(|index| &record[index]))
            .with_context(|| format!("{name} line {}", record.position().unwrap().line()))?;
    }
    Ok(())
}

impl Bundle {
    pub(super) fn load(root: &Path) -> Result<Self> {
        let bytes = fs::read(root.join("provenance.json"))?;
        let provenance_sha256 = files::digest(&bytes);
        let provenance: Provenance = serde_json::from_slice(&bytes)?;
        ensure!(
            provenance.schema_version == 1,
            "unsupported bundle schema {}",
            provenance.schema_version
        );
        ensure!(!provenance.batch_digest.is_empty(), "empty batch digest");
        let scientific = provenance.scientific_settings;
        let settings = Settings {
            positive: match scientific.polarity.as_str() {
                "positive" => true,
                "negative" => false,
                value => anyhow::bail!("unsupported polarity {value}"),
            },
            max_ms2_rt_offset: scientific.detector.max_ms2_rt_offset,
            max_scan_gap_seconds: scientific.coverage.max_scan_gap_seconds,
            min_ms2_peaks: scientific.detector.min_ms2_peaks.max(3),
        };
        ensure!(
            settings.max_ms2_rt_offset > 0.0 && settings.max_scan_gap_seconds > 0.0,
            "nonpositive time limit"
        );
        let mut members = BTreeMap::new();
        for name in MEMBERS {
            let expected = provenance
                .members_sha256
                .get(name)
                .with_context(|| format!("missing digest for {name}"))?;
            let path = root.join(name);
            let actual =
                files::file_digest(&path).with_context(|| format!("hashing {}", path.display()))?;
            ensure!(&actual == expected, "SHA-256 mismatch for {name}");
            members.insert(name.to_owned(), actual);
        }
        let sources = provenance.sources;
        let mut source_indices = HashMap::new();
        for (index, source) in sources.iter().enumerate() {
            ensure!(
                !source.acquisition_id.is_empty()
                    && source_indices
                        .insert(source.acquisition_id.clone(), index)
                        .is_none(),
                "empty or duplicate acquisition ID"
            );
        }
        let mut detected = vec![HashMap::new(); sources.len()];
        let mut features = vec![HashSet::new(); sources.len()];
        rows(
            root,
            "observations.tsv",
            ["batch_feature_id", "acquisition_id", "state", "trace_index"],
            |[feature, acquisition, state, trace]| {
                let index = *source_indices
                    .get(acquisition)
                    .context("unknown observation acquisition")?;
                if state == "detected" {
                    ensure!(
                        !feature.is_empty() && features[index].insert(feature.to_owned()),
                        "empty or duplicate detected feature {feature} in {acquisition}"
                    );
                    ensure!(
                        detected[index]
                            .insert(trace.parse()?, feature.to_owned())
                            .is_none(),
                        "duplicate detected trace {trace} in {acquisition}"
                    );
                }
                Ok(())
            },
        )?;
        let mut covered = HashSet::new();
        let mut reserved: HashMap<String, HashSet<String>> = HashMap::new();
        rows(
            root,
            "spectra.tsv",
            ["batch_feature_id", "acquisition_id", "native_scan_id"],
            |[feature, acquisition, scan]| {
                ensure!(
                    source_indices.contains_key(acquisition)
                        && !feature.is_empty()
                        && !scan.is_empty(),
                    "invalid spectrum reservation"
                );
                covered.insert(feature.to_owned());
                reserved
                    .entry(acquisition.to_owned())
                    .or_default()
                    .insert(scan.to_owned());
                Ok(())
            },
        )?;
        rows(
            root,
            "unplaced_ms2.tsv",
            ["acquisition_id", "native_scan_ids"],
            |[acquisition, scans]| {
                ensure!(
                    source_indices.contains_key(acquisition),
                    "unknown unplaced acquisition"
                );
                let scans: Vec<String> = serde_json::from_str(scans)?;
                ensure!(
                    scans.iter().all(|scan| !scan.is_empty()),
                    "empty native scan ID"
                );
                reserved
                    .entry(acquisition.to_owned())
                    .or_default()
                    .extend(scans);
                Ok(())
            },
        )?;
        Ok(Self {
            settings,
            sources,
            members,
            batch_digest: provenance.batch_digest,
            provenance_sha256,
            covered,
            reserved,
            detected,
            source_indices,
        })
    }

    pub(super) fn for_each_run(
        &self,
        root: &Path,
        mut callback: impl FnMut(&Source, &[Trace]) -> Result<()>,
    ) -> Result<()> {
        let mut current = 0;
        let mut last_index = None;
        let mut matched = 0;
        let mut traces = Vec::new();
        let mut finish = |current: usize, matched: usize, traces: &mut Vec<Trace>| -> Result<()> {
            ensure!(
                matched == self.detected[current].len(),
                "missing detected traces in {}",
                self.sources[current].acquisition_id
            );
            callback(&self.sources[current], traces)?;
            traces.clear();
            Ok(())
        };
        rows(
            root,
            "traces.tsv",
            [
                "acquisition_id",
                "trace_index",
                "scan_lapse",
                "contested",
                "mz",
                "first_scan_id",
                "apex_scan_id",
                "last_scan_id",
                "first_rt_seconds",
                "raw_rt_seconds",
                "last_rt_seconds",
                "contributors",
            ],
            |[
                acquisition,
                index,
                lapse,
                contested,
                mass,
                first,
                apex,
                last,
                first_time,
                apex_time,
                last_time,
                points,
            ]| {
                let run = *self
                    .source_indices
                    .get(acquisition)
                    .context("unknown trace acquisition")?;
                ensure!(
                    run >= current,
                    "out-of-order trace acquisition {acquisition}"
                );
                while current < run {
                    finish(current, matched, &mut traces)?;
                    current += 1;
                    matched = 0;
                    last_index = None;
                }
                let trace_index: usize = index.parse()?;
                ensure!(
                    last_index.is_none_or(|previous| previous < trace_index),
                    "duplicate or out-of-order trace {index} in {acquisition}"
                );
                last_index = Some(trace_index);
                if let Some(feature) = self.detected[current].get(&trace_index) {
                    matched += 1;
                    let (lapse, contested) = (lapse.parse::<bool>()?, contested.parse::<bool>()?);
                    if !lapse && !contested {
                        let contributors: Vec<(String, usize)> = serde_json::from_str(points)?;
                        let mut surveys = HashSet::new();
                        ensure!(
                            contributors
                                .iter()
                                .all(|(scan, _)| !scan.is_empty() && surveys.insert(scan.as_str())),
                            "repeated or empty contributor survey"
                        );
                        let (mz, first_rt_seconds, raw_rt_seconds, last_rt_seconds) = (
                            mass.parse::<f64>()?,
                            first_time.parse::<f64>()?,
                            apex_time.parse::<f64>()?,
                            last_time.parse::<f64>()?,
                        );
                        ensure!(
                            mz.is_finite()
                                && mz > 0.0
                                && first_rt_seconds.is_finite()
                                && last_rt_seconds.is_finite()
                                && first_rt_seconds <= raw_rt_seconds
                                && raw_rt_seconds <= last_rt_seconds,
                            "invalid trace mass or retention times"
                        );
                        traces.push(Trace {
                            feature: feature.clone(),
                            trace_index,
                            mz,
                            first_scan_id: first.to_owned(),
                            apex_scan_id: apex.to_owned(),
                            last_scan_id: last.to_owned(),
                            first_rt_seconds,
                            raw_rt_seconds,
                            last_rt_seconds,
                            contributors,
                        });
                    }
                }
                Ok(())
            },
        )?;
        while current < self.sources.len() {
            finish(current, matched, &mut traces)?;
            current += 1;
            matched = 0;
        }
        Ok(())
    }
}
