use std::{
    collections::{BTreeMap, HashSet},
    fs::{self, File},
    path::{Component, Path, PathBuf},
};

use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};

use crate::{
    feature::Settings,
    files::{digest, file_digest},
};

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Acquisition {
    pub acquisition_id: String,
    pub filename: String,
    pub raw_path: PathBuf,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
pub(super) enum Role {
    #[serde(rename = "sample")]
    Sample,
    #[serde(rename = "QC")]
    QualityControl,
    #[serde(rename = "blank")]
    Blank,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Coverage {
    pub mass_range: Option<[f64; 2]>,
    pub max_scan_gap_seconds: f64,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Manifest {
    pub schema_version: u32,
    pub method: String,
    pub polarity: String,
    pub metadata_path: PathBuf,
    pub acquisitions: Vec<Acquisition>,
    pub detector: Settings,
    pub match_ppm: f64,
    pub match_floor_da: f64,
    pub match_rt_seconds: f64,
    pub max_anchor_shift_seconds: f64,
    pub max_interpolation_span_seconds: f64,
    pub max_check_residual_seconds: f64,
    pub recovery_min_height: f64,
    pub coverage: Coverage,
}

pub(super) struct Source {
    pub path: PathBuf,
    pub role: Role,
    pub digest: String,
}

pub(super) struct Inputs {
    pub manifest: Manifest,
    pub sources: Vec<Source>,
    pub metadata_digest: String,
}

impl Manifest {
    fn validate(&self) -> Result<()> {
        ensure!(self.schema_version == 1, "unsupported schema_version");
        ensure!(!self.method.trim().is_empty(), "empty LC method");
        ensure!(
            matches!(self.polarity.as_str(), "positive" | "negative"),
            "unknown polarity"
        );
        ensure!(!self.acquisitions.is_empty(), "empty acquisition list");
        let detector = &self.detector;
        ensure!(
            detector.min_scans >= 3 && detector.min_ms2_peaks > 0 && detector.max_ms2_scans > 0,
            "invalid detector scan counts"
        );
        for (name, value) in [
            ("min_height", detector.min_height),
            ("min_contrast", detector.min_contrast),
            ("ppm", detector.ppm),
            ("absolute_mz", detector.absolute_mz),
            ("max_ms2_rt_offset", detector.max_ms2_rt_offset),
            ("match_rt_seconds", self.match_rt_seconds),
            ("max_anchor_shift_seconds", self.max_anchor_shift_seconds),
            (
                "max_interpolation_span_seconds",
                self.max_interpolation_span_seconds,
            ),
            (
                "max_check_residual_seconds",
                self.max_check_residual_seconds,
            ),
            ("recovery_min_height", self.recovery_min_height),
            ("max_scan_gap_seconds", self.coverage.max_scan_gap_seconds),
        ] {
            ensure!(
                value.is_finite() && value > 0.0,
                "{name} must be finite and positive"
            );
        }
        ensure!(
            self.match_ppm.is_finite()
                && self.match_ppm >= 0.0
                && self.match_ppm < 1_000_000.0
                && self.match_floor_da.is_finite()
                && self.match_floor_da >= 0.0
                && self.match_floor_da.max(self.match_ppm) > 0.0,
            "invalid mass tolerance"
        );
        ensure!(
            self.recovery_min_height <= detector.min_height,
            "recovery_min_height exceeds primary height"
        );
        if let Some([lower, upper]) = self.coverage.mass_range {
            ensure!(
                lower.is_finite() && upper.is_finite() && lower >= 0.0 && lower < upper,
                "invalid coverage mass_range"
            );
        }
        Ok(())
    }
    pub fn mass_tolerance(&self, first: f64, second: f64) -> f64 {
        self.match_floor_da
            .max((first * 0.5 + second * 0.5) * (self.match_ppm * 1e-6))
    }
    pub fn same_mass(&self, first: f64, second: f64) -> bool {
        (first - second).abs() <= self.mass_tolerance(first, second)
    }
}

fn metadata_roles(bytes: &[u8], selected: &HashSet<&str>) -> Result<BTreeMap<String, Role>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(bytes);
    let headers = reader.headers()?;
    let column = |name: &str| -> Result<usize> {
        let mut columns = headers
            .iter()
            .enumerate()
            .filter(|(_, field)| *field == name);
        let index = columns
            .next()
            .with_context(|| format!("missing metadata column {name}"))?
            .0;
        ensure!(columns.next().is_none(), "duplicate metadata column {name}");
        Ok(index)
    };
    let filename = column("filename")?;
    let role = column("sample_type")?;
    let mut roles = BTreeMap::new();
    for record in reader.records() {
        let record = record?;
        let name = &record[filename];
        if !selected.contains(name) {
            continue;
        }
        let value = match &record[role] {
            "sample" => Role::Sample,
            "QC" => Role::QualityControl,
            "blank" => Role::Blank,
            other => bail!("{name}: unknown sample_type {other:?}"),
        };
        ensure!(
            roles.insert(name.to_owned(), value).is_none(),
            "duplicate metadata filename {name}"
        );
    }
    Ok(roles)
}

impl Inputs {
    pub fn load(path: &Path, raw_root: &Path) -> Result<Self> {
        let mut manifest: Manifest = serde_json::from_reader(
            File::open(path).with_context(|| format!("opening manifest {}", path.display()))?,
        )
        .context("invalid batch manifest")?;
        manifest.validate()?;
        manifest
            .acquisitions
            .sort_by(|first, second| first.acquisition_id.cmp(&second.acquisition_id));
        let root = fs::canonicalize(raw_root).context("resolving raw root")?;
        ensure!(root.is_dir(), "raw root must be a directory");
        let metadata = fs::read(
            path.parent()
                .unwrap_or(Path::new("."))
                .join(&manifest.metadata_path),
        )
        .context("reading sample metadata")?;
        let selected: HashSet<_> = manifest
            .acquisitions
            .iter()
            .map(|entry| entry.filename.as_str())
            .collect();
        ensure!(
            selected.len() == manifest.acquisitions.len(),
            "duplicate acquisition filename"
        );
        let mut roles = metadata_roles(&metadata, &selected)?;
        let mut sources = Vec::with_capacity(manifest.acquisitions.len());
        let mut digests = HashSet::new();
        for (index, entry) in manifest.acquisitions.iter().enumerate() {
            let name = &entry.acquisition_id;
            ensure!(
                !name.is_empty()
                    && name
                        .bytes()
                        .all(|byte| byte.is_ascii_alphanumeric() || b"._-".contains(&byte))
                    && name != "."
                    && name != "..",
                "invalid acquisition_id {name:?}"
            );
            ensure!(
                index == 0 || manifest.acquisitions[index - 1].acquisition_id != *name,
                "duplicate acquisition_id {name}"
            );
            let role = roles
                .remove(&entry.filename)
                .with_context(|| format!("{name}: missing metadata for {}", entry.filename))?;
            ensure!(
                entry
                    .raw_path
                    .components()
                    .all(|part| matches!(part, Component::Normal(_)))
                    && crate::is_ms(&entry.raw_path),
                "{name}: invalid relative raw_path"
            );
            ensure!(
                entry.raw_path.file_name().and_then(|part| part.to_str())
                    == Some(entry.filename.as_str()),
                "{name}: filename does not match raw_path"
            );
            let resolved = fs::canonicalize(root.join(&entry.raw_path))
                .with_context(|| format!("{name}: resolving raw_path"))?;
            ensure!(
                resolved.starts_with(&root) && resolved.is_file(),
                "{name}: raw_path outside root or not a file"
            );
            let digest = file_digest(&resolved)?;
            ensure!(
                digests.insert(digest.clone()),
                "{name}: duplicate raw acquisition content"
            );
            sources.push(Source {
                path: resolved,
                role,
                digest,
            });
        }
        Ok(Self {
            manifest,
            sources,
            metadata_digest: digest(&metadata),
        })
    }
}
