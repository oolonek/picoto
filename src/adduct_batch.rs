use anyhow::{Context, Result, ensure};
use serde::{Deserialize, de::DeserializeOwned};
use sha2::{Digest, Sha256};
use std::{
    collections::HashMap,
    fs::File,
    io::{self, Read},
    path::{Component, Path, PathBuf},
};

#[derive(Deserialize)]
pub(super) struct Source {
    pub acquisition_id: String,
    pub raw_path: PathBuf,
    pub raw_sha256: String,
    pub sample_type: String,
}

impl Source {
    pub fn resolve(&self, root: &Path) -> Result<PathBuf> {
        ensure!(
            self.raw_path
                .components()
                .all(|part| matches!(part, Component::Normal(_))),
            "invalid raw_path {}",
            self.raw_path.display()
        );
        let path = root.join(&self.raw_path).canonicalize()?;
        ensure!(
            path.starts_with(root) && path.is_file(),
            "raw input outside root or not a file"
        );
        Ok(path)
    }
}

#[derive(Deserialize)]
pub(super) struct Settings {
    pub polarity: String,
    pub match_rt_seconds: f64,
}

#[derive(Deserialize)]
pub(super) struct Bundle {
    pub schema_version: u32,
    pub batch_digest: String,
    pub clock_id: String,
    pub scientific_settings: Settings,
    pub sources: Vec<Source>,
    pub members_sha256: HashMap<String, String>,
}

#[derive(Deserialize)]
pub(super) struct Row {
    pub batch_feature_id: String,
    pub mz: f64,
    pub aligned_rt_seconds: f64,
}

#[derive(Deserialize)]
pub(super) struct Observation {
    pub batch_feature_id: String,
    pub acquisition_id: String,
    pub clock_id: String,
    pub state: String,
    pub reason: String,
    pub mz: Option<f64>,
    pub raw_rt_seconds: Option<f64>,
    pub trace_index: Option<usize>,
    pub apex_scan_id: String,
    pub height: Option<f64>,
    pub ms1_data_points: Option<usize>,
}

#[derive(Deserialize)]
pub(super) struct SpectrumLink {
    pub acquisition_id: String,
    pub trace_index: usize,
    pub native_scan_id: String,
}

#[derive(Deserialize)]
pub(super) struct TraceLine {
    pub acquisition_id: String,
    pub run_index: usize,
    pub trace_index: usize,
    pub mz: f64,
    pub raw_rt_seconds: f64,
    pub height: f64,
    pub apex_scan_id: String,
    pub contributors: String,
    pub scan_lapse: bool,
    pub contested: bool,
}

struct HashingReader {
    file: File,
    hash: Sha256,
}

impl Read for HashingReader {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let count = self.file.read(bytes)?;
        self.hash.update(&bytes[..count]);
        Ok(count)
    }
}

impl Bundle {
    /// Visits rows while hashing the same byte stream that the TSV reader consumes.
    pub fn table<Record: DeserializeOwned>(
        &self,
        root: &Path,
        member: &str,
        mut visit: impl FnMut(Record) -> Result<()>,
    ) -> Result<()> {
        let expected = self
            .members_sha256
            .get(member)
            .with_context(|| format!("missing digest for {member}"))?;
        let input = HashingReader {
            file: File::open(root.join(member)).with_context(|| format!("opening {member}"))?,
            hash: Sha256::new(),
        };
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(input);
        for record in reader.deserialize() {
            visit(record.with_context(|| format!("reading {member}"))?)
                .with_context(|| format!("in {member}"))?;
        }
        ensure!(
            format!("{:x}", reader.into_inner().hash.finalize()) == *expected,
            "SHA-256 mismatch for {member}"
        );
        Ok(())
    }
}
