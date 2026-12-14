use super::input::{Inputs, Role};
use crate::{
    feature, feature_table,
    files::{digest, file_digest},
    ion_forms, output,
    spectrum::Spectrum,
};
use anyhow::{Context, Result, ensure};
use serde::Serialize;
use std::{
    collections::HashSet,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Debug, Serialize)]
pub(crate) struct Scan {
    pub id: String,
    pub seconds: f64,
    pub windows: Vec<[f64; 2]>,
}

#[derive(Debug)]
pub(crate) struct Trace {
    pub mass: f64,
    pub apex: f64,
    pub area: f64,
    pub charge: Option<i32>,
    pub primary: bool,
    pub shaped: bool,
    pub contested: bool,
    pub lapse: bool,
    pub points: Vec<(usize, usize)>,
    pub apex_index: usize,
    pub local_id: Option<usize>,
    pub audit_record: usize,
}

pub(crate) struct Capture {
    pub scans: Vec<Scan>,
    pub traces: Vec<Trace>,
    pub ordinals: Vec<usize>,
    pub lapse_start: usize,
    pub min_height: f64,
    pub audit_records: usize,
    max_gap: f64,
    polarity: i8,
    seen: HashSet<String>,
}

impl Capture {
    pub fn register(&mut self, scan: &Spectrum) -> Result<()> {
        ensure!(
            self.seen.insert(scan.id.clone()),
            "duplicate native scan ID {}",
            scan.id
        );
        ensure!(
            scan.polarity == self.polarity,
            "scan {} conflicts with declared polarity",
            scan.id
        );
        ensure!(
            scan.rt_seconds.is_finite() && scan.rt_seconds >= 0.0,
            "invalid scan time {}",
            scan.id
        );
        ensure!(
            scan.peaks.iter().all(|peak| peak.mz.is_finite()
                && peak.mz > 0.0
                && peak.intensity.is_finite()
                && peak.intensity >= 0.0),
            "invalid centroid in scan {}",
            scan.id
        );
        if scan.ms_level != 1 {
            return Ok(());
        }
        if let Some(previous) = self.scans.last() {
            ensure!(
                scan.rt_seconds > previous.seconds,
                "non-increasing MS1 time in {}",
                scan.id
            );
            if scan.rt_seconds - previous.seconds > self.max_gap {
                self.lapse_start = self.scans.len() + 1;
            }
        }
        ensure!(
            scan.mass_windows
                .iter()
                .all(|[lower, upper]| lower.is_finite()
                    && upper.is_finite()
                    && *lower >= 0.0
                    && upper > lower),
            "invalid acquisition mass window in scan {}",
            scan.id
        );
        self.scans.push(Scan {
            id: scan.id.clone(),
            seconds: scan.rt_seconds,
            windows: scan.mass_windows.clone(),
        });
        self.ordinals.clear();
        if scan.peaks.iter().any(|peak| peak.intensity == 0.0)
            || !scan.peaks.windows(2).all(|pair| pair[0].mz <= pair[1].mz)
        {
            self.ordinals
                .extend((0..scan.peaks.len()).filter(|&index| scan.peaks[index].intensity > 0.0));
            self.ordinals
                .sort_by(|&first, &second| scan.peaks[first].mz.total_cmp(&scan.peaks[second].mz));
        }
        Ok(())
    }
}

pub(super) struct SourceBlock {
    pub offset: u64,
    pub bytes: usize,
    pub digest: String,
    pub scans: Vec<String>,
    /// MS1 isotope block of the same local feature, with the local `FEATURE_ID`.
    pub isotope_block: Vec<u8>,
}
pub(super) struct Run {
    pub id: String,
    pub role: Role,
    pub scans: Vec<Scan>,
    pub traces: Vec<Trace>,
    pub blocks: Vec<SourceBlock>,
    pub block_path: String,
}

impl Run {
    pub fn times(&self, trace: &Trace) -> [f64; 3] {
        [
            trace.points[0].0,
            trace.points[trace.apex_index].0,
            trace.points.last().unwrap().0,
        ]
        .map(|index| self.scans[index].seconds)
    }
    pub fn key(&self, trace: &Trace) -> (&str, usize) {
        let (scan, ordinal) = trace.points[0];
        (&self.scans[scan].id, ordinal)
    }
    pub fn load(inputs: &Inputs, index: usize, staging: &Path) -> Result<Self> {
        let entry = &inputs.manifest.acquisitions[index];
        let source = &inputs.sources[index];
        let settings = &inputs.manifest.detector;
        let mut capture = Capture {
            scans: Vec::new(),
            traces: Vec::new(),
            ordinals: Vec::new(),
            lapse_start: 0,
            min_height: inputs.manifest.recovery_min_height,
            audit_records: 0,
            max_gap: inputs.manifest.coverage.max_scan_gap_seconds,
            polarity: if inputs.manifest.polarity == "positive" {
                1
            } else {
                -1
            },
            seen: HashSet::new(),
        };
        let folder = staging.join("runs").join(&entry.acquisition_id);
        fs::create_dir_all(&folder)?;
        let stem = entry
            .raw_path
            .file_stem()
            .and_then(|value| value.to_str())
            .context("invalid raw file stem")?;
        let mut audit = BufWriter::new(File::create(folder.join(format!("{stem}_features.tsv")))?);
        let detection =
            feature::detect_with_capture(&source.path, settings, &mut audit, Some(&mut capture))?;
        audit.flush()?;
        let features = detection.features;
        let mut list = BufWriter::new(File::create(
            folder.join(format!("{stem}_feature_list.tsv")),
        )?);
        feature_table::write(&mut list, &features, true, false)?;
        list.flush()?;
        let mut ion_evidence =
            BufWriter::new(File::create(folder.join(format!("{stem}_ion_forms.tsv")))?);
        ion_forms::write(&mut ion_evidence, &detection.ion_evidence)?;
        ion_evidence.flush()?;
        let block_path = format!("runs/{}/{stem}_ms2.mgf", entry.acquisition_id);
        let mut writer = BufWriter::new(File::create(staging.join(&block_path))?);
        let mut offset = 0;
        let mut blocks = Vec::with_capacity(features.len());
        let mut buffer = Vec::new();
        for feature in features {
            let mut isotope_block = Vec::new();
            output::write_ms1(&mut isotope_block, &feature, &source.path)?;
            buffer.clear();
            output::write_mgf(
                &mut buffer,
                std::slice::from_ref(&feature),
                &source.path,
                false,
            )?;
            writer.write_all(&buffer)?;
            blocks.push(SourceBlock {
                offset,
                bytes: buffer.len(),
                digest: digest(&buffer),
                scans: feature.scan_ids,
                isotope_block,
            });
            offset += u64::try_from(buffer.len())?;
        }
        writer.flush()?;
        ensure!(
            file_digest(&source.path)? == source.digest,
            "raw input changed during detection"
        );
        Ok(Self {
            id: entry.acquisition_id.clone(),
            role: source.role,
            scans: capture.scans,
            traces: capture.traces,
            blocks,
            block_path,
        })
    }
}
