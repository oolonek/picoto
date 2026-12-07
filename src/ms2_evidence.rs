#[path = "ms2_evidence_input.rs"]
mod input;
#[path = "ms2_evidence_raw.rs"]
mod raw;

use anyhow::{Context, Result, ensure};
use clap::Parser;
use serde::{Deserialize, Serialize};
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, HashSet},
    fs::File,
    io::{self, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Component, Path, PathBuf},
};

use crate::files;

#[derive(Parser)]
#[command(
    name = "picoto ms2-evidence",
    about = "Supplement detected rows in a frozen Picoto batch with verified original centroided mzML DDA scans"
)]
pub(crate) struct Command {
    /// Frozen schema-1 batch directory containing provenance.json.
    bundle: PathBuf,
    /// New directory outside the bundle, with an existing parent directory.
    new_output: PathBuf,
    /// Directory containing the provenance-relative mzML paths.
    #[arg(long)]
    raw_root: PathBuf,
}

#[derive(Serialize)]
struct Settings {
    positive: bool,
    max_ms2_rt_offset: f64,
    max_scan_gap_seconds: f64,
    min_ms2_peaks: usize,
}

#[derive(Deserialize, Serialize)]
struct Source {
    acquisition_id: String,
    raw_path: PathBuf,
    raw_sha256: String,
}

struct Trace {
    feature: String,
    trace_index: usize,
    mz: f64,
    first_scan_id: String,
    apex_scan_id: String,
    last_scan_id: String,
    first_rt_seconds: f64,
    raw_rt_seconds: f64,
    last_rt_seconds: f64,
    contributors: Vec<(String, usize)>,
}

struct Representative {
    purity: f64,
    apex_offset: f64,
    product_count: usize,
    spectrum_id: String,
    offset: u64,
    bytes: u64,
}

impl Representative {
    fn preference(&self, other: &Self) -> Ordering {
        self.purity
            .total_cmp(&other.purity)
            .then_with(|| other.apex_offset.total_cmp(&self.apex_offset))
            .then_with(|| self.product_count.cmp(&other.product_count))
            .then_with(|| other.spectrum_id.cmp(&self.spectrum_id))
    }
}

const LINKS: [&str; 26] = [
    "spectrum_id",
    "batch_feature_id",
    "acquisition_id",
    "trace_index",
    "native_scan_id",
    "parent_scan_id",
    "parent_centroid_ordinal",
    "parent_mz",
    "parent_intensity",
    "isolation_lower",
    "isolation_upper",
    "purity",
    "trace_mz",
    "selected_mz",
    "ms2_rt_seconds",
    "parent_rt_seconds",
    "first_scan_id",
    "apex_scan_id",
    "last_scan_id",
    "first_rt_seconds",
    "raw_apex_rt_seconds",
    "last_rt_seconds",
    "half_height_floor",
    "product_count",
    "apex_offset_seconds",
    "previously_supported",
];

struct Output {
    scans: BufWriter<File>,
    ledger: csv::Writer<File>,
    buffer: Vec<u8>,
    offset: u64,
    representatives: BTreeMap<String, Representative>,
    count: usize,
}

impl Output {
    fn create(staging: &Path) -> Result<Self> {
        let scans = BufWriter::new(File::create(staging.join("additional-scans.mgf"))?);
        let ledger = files::table(&staging.join("links.tsv"), &LINKS)?;
        Ok(Self {
            scans,
            ledger,
            buffer: Vec::new(),
            offset: 0,
            representatives: BTreeMap::new(),
            count: 0,
        })
    }

    fn add(
        &mut self,
        source: &Source,
        trace: &Trace,
        scan: &raw::Accepted<'_>,
        peaks: (&[f64], &[f64]),
        previously_supported: bool,
        positive: bool,
    ) -> Result<()> {
        let mut hash = Sha256::new();
        for value in [
            &source.raw_sha256,
            &source.acquisition_id,
            scan.native_scan_id,
        ] {
            hash.update(value.as_bytes());
            hash.update([0]);
        }
        let spectrum_id = format!("NS1-{:x}", hash.finalize());
        ensure!(
            [
                source.acquisition_id.as_str(),
                scan.native_scan_id,
                trace.feature.as_str()
            ]
            .iter()
            .all(|text| !text.chars().any(char::is_control)),
            "control character in MGF identifier"
        );
        let buffer = &mut self.buffer;
        buffer.clear();
        writeln!(buffer, "BEGIN IONS\nFEATURE_ID={spectrum_id}")?;
        let header_bytes = u64::try_from(buffer.len())?;
        writeln!(
            buffer,
            "SPECTRUMID={spectrum_id}\nPARENT_FEATURE_ID={}\nACQUISITION_ID={}\nNATIVE_SCAN_ID={}\nPEPMASS={}\nRTINSECONDS={}\nMSLEVEL=2",
            trace.feature,
            source.acquisition_id,
            scan.native_scan_id,
            scan.selected_mz,
            scan.ms2_seconds
        )?;
        if let Some(charge) = scan.charge.filter(|value| *value != 0) {
            writeln!(
                buffer,
                "CHARGE={}{}",
                charge.unsigned_abs(),
                if positive { '+' } else { '-' }
            )?;
        }
        if let Some(energy) = scan.collision_energy {
            writeln!(buffer, "COLLISIONENERGY={energy}")?;
        }
        for (mass, intensity) in peaks.0.iter().zip(peaks.1) {
            writeln!(buffer, "{mass} {intensity}")?;
        }
        writeln!(buffer, "END IONS\n")?;
        self.scans.write_all(buffer)?;
        let bytes = u64::try_from(buffer.len())?;
        let apex_offset = (scan.ms2_seconds - trace.raw_rt_seconds).abs();
        self.ledger.write_record([
            &spectrum_id,
            trace.feature.as_str(),
            &source.acquisition_id,
            &trace.trace_index.to_string(),
            scan.native_scan_id,
            scan.parent_scan_id,
            &scan.parent_centroid_ordinal.to_string(),
            &scan.parent_mz.to_string(),
            &scan.parent_intensity.to_string(),
            &scan.isolation_lower.to_string(),
            &scan.isolation_upper.to_string(),
            &scan.purity.to_string(),
            &trace.mz.to_string(),
            &scan.selected_mz.to_string(),
            &scan.ms2_seconds.to_string(),
            &scan.parent_seconds.to_string(),
            &trace.first_scan_id,
            &trace.apex_scan_id,
            &trace.last_scan_id,
            &trace.first_rt_seconds.to_string(),
            &trace.raw_rt_seconds.to_string(),
            &trace.last_rt_seconds.to_string(),
            &scan.half_height_floor.to_string(),
            &scan.product_count.to_string(),
            &apex_offset.to_string(),
            &previously_supported.to_string(),
        ])?;
        if !previously_supported {
            let candidate = Representative {
                purity: scan.purity,
                apex_offset,
                product_count: scan.product_count,
                spectrum_id,
                offset: self.offset + header_bytes,
                bytes: bytes - header_bytes,
            };
            if let Some(current) = self.representatives.get_mut(&trace.feature) {
                if candidate.preference(current).is_gt() {
                    *current = candidate;
                }
            } else {
                self.representatives
                    .insert(trace.feature.to_owned(), candidate);
            }
        }
        self.offset += bytes;
        self.count += 1;
        Ok(())
    }

    fn extend(&mut self, staging: &Path, bundle: &Path, baseline_hash: &str) -> Result<()> {
        self.scans.flush()?;
        self.ledger.flush()?;
        let extended_path = staging.join("extended-batch-ms2.mgf");
        let mut extended_file = File::create(&extended_path)?;
        io::copy(
            &mut File::open(bundle.join("batch_ms2.mgf"))?,
            &mut extended_file,
        )?;
        ensure!(
            files::file_digest(&extended_path)
                .with_context(|| format!("hashing {}", extended_path.display()))?
                == baseline_hash,
            "baseline MGF copy failed provenance check"
        );
        let mut extended = BufWriter::new(extended_file);
        let mut additional = File::open(staging.join("additional-scans.mgf"))?;
        for (feature, block) in &self.representatives {
            writeln!(extended, "BEGIN IONS\nFEATURE_ID={feature}")?;
            additional.seek(SeekFrom::Start(block.offset))?;
            ensure!(
                io::copy(&mut (&mut additional).take(block.bytes), &mut extended)? == block.bytes,
                "incomplete representative scan"
            );
        }
        extended.flush()?;
        Ok(())
    }
}

/// Opens only a provenance-relative, uncompressed mzML file under the supplied raw root.
fn raw_path(root: &Path, source: &Source) -> Result<PathBuf> {
    let relative = &source.raw_path;
    ensure!(
        relative
            .components()
            .all(|component| matches!(component, Component::Normal(_)))
            && relative
                .extension()
                .and_then(|part| part.to_str())
                .is_some_and(|part| part.eq_ignore_ascii_case("mzml")),
        "{}: only relative, uncompressed .mzML raw paths are supported",
        source.acquisition_id
    );
    let path = root
        .join(relative)
        .canonicalize()
        .with_context(|| format!("resolving raw {}", relative.display()))?;
    ensure!(
        path.starts_with(root) && path.is_file(),
        "invalid raw path for {}",
        source.acquisition_id
    );
    Ok(path)
}

pub(crate) fn run(command: Command) -> Result<()> {
    let root = command
        .bundle
        .canonicalize()
        .context("resolving bundle directory")?;
    let raw_root = command
        .raw_root
        .canonicalize()
        .context("resolving raw root")?;
    ensure!(
        root.is_dir() && raw_root.is_dir(),
        "bundle and raw root must be directories"
    );
    let output_parent = command
        .new_output
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
        .canonicalize()
        .context("resolving output parent")?;
    ensure!(
        !output_parent.starts_with(&root),
        "supplement must be outside the frozen bundle"
    );
    let destination = output_parent.join(
        command
            .new_output
            .file_name()
            .context("expected a new output directory name")?,
    );
    match destination.symlink_metadata() {
        Ok(_) => anyhow::bail!("output already exists: {}", destination.display()),
        Err(error) if error.kind() == io::ErrorKind::NotFound => {}
        Err(error) => return Err(error.into()),
    }
    eprintln!("Verifying frozen bundle inputs");
    let bundle = input::Bundle::load(&root)?;
    let unique_sources: HashSet<_> = bundle
        .sources
        .iter()
        .map(|source| &source.raw_sha256)
        .collect();
    ensure!(
        unique_sources.len() == bundle.sources.len() && !unique_sources.is_empty(),
        "empty or duplicated raw acquisitions"
    );
    let staging = tempfile::tempdir_in(output_parent)?;
    let mut output = Output::create(staging.path())?;
    let mut run_counts = BTreeMap::new();
    let empty = HashSet::new();
    let mut raw_ms2 = 0;
    bundle.for_each_run(&root, |source, traces| {
        let path = raw_path(&raw_root, source)?;
        eprintln!(
            "[{}/{}] {} | {} eligible traces",
            run_counts.len() + 1,
            bundle.sources.len(),
            source.acquisition_id,
            traces.len()
        );
        ensure!(
            files::file_digest(&path).with_context(|| format!("hashing {}", path.display()))?
                == source.raw_sha256,
            "{}: raw SHA256 mismatch",
            source.acquisition_id
        );
        let before = output.count;
        let reserved = bundle
            .reserved
            .get(&source.acquisition_id)
            .unwrap_or(&empty);
        let seen = raw::scan(
            &path,
            &bundle.settings,
            traces,
            reserved,
            |trace, scan, masses, intensities| {
                output.add(
                    source,
                    trace,
                    scan,
                    (masses, intensities),
                    bundle.covered.contains(&trace.feature),
                    bundle.settings.positive,
                )
            },
        )
        .with_context(|| format!("acquisition {}", source.acquisition_id))?;
        ensure!(
            files::file_digest(&path).with_context(|| format!("hashing {}", path.display()))?
                == source.raw_sha256,
            "{}: raw changed during evidence replay",
            source.acquisition_id
        );
        raw_ms2 += seen;
        run_counts.insert(
            source.acquisition_id.to_owned(),
            json!({
                "raw_ms2_scans": seen, "eligible_traces": traces.len(),
                "reserved_scan_ids": reserved.len(), "accepted_scans": output.count - before
            }),
        );
        Ok(())
    })?;
    output.extend(staging.path(), &root, &bundle.members["batch_ms2.mgf"])?;
    for (name, expected) in &bundle.members {
        let path = root.join(name);
        ensure!(
            files::file_digest(&path).with_context(|| format!("hashing {}", path.display()))?
                == *expected,
            "bundle member changed: {name}"
        );
    }
    let provenance_path = root.join("provenance.json");
    ensure!(
        files::file_digest(&provenance_path)
            .with_context(|| format!("hashing {}", provenance_path.display()))?
            == bundle.provenance_sha256,
        "bundle provenance changed"
    );
    let summary = json!({
        "schema_version": 1, "method": "picoto-native-ms2-evidence-v1",
        "batch_digest": bundle.batch_digest, "provenance_sha256": bundle.provenance_sha256,
        "members_sha256": bundle.members, "sources": bundle.sources, "settings": bundle.settings,
        "gates": {
            "mass_floor_da": 0.001, "mass_ppm": 5, "min_isolation_purity": 0.9,
            "lobe_fraction_above_baseline": 0.5, "product_separation_da": 1.5, "min_product_base_peak_fraction": 0.01
        },
        "counts_by_acquisition": run_counts,
        "counts": {
            "raw_ms2_scans": raw_ms2, "accepted_scans": output.count,
            "previously_supported_rows": bundle.covered.len(), "newly_supported_rows": output.representatives.len(),
            "extended_supported_rows": bundle.covered.len() + output.representatives.len()
        }
    });
    let mut writer = BufWriter::new(File::create(staging.path().join("summary.json"))?);
    serde_json::to_writer_pretty(&mut writer, &summary)?;
    writeln!(writer)?;
    writer.flush()?;
    drop(writer);
    let (accepted, new_rows) = (output.count, output.representatives.len());
    drop(output);
    files::install(staging.path(), &destination)
        .context("publishing supplement without overwriting destination")?;
    eprintln!("Accepted {accepted} original MS2 scans. Newly supported aligned rows: {new_rows}.");
    Ok(())
}
