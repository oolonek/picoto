mod bundle;
mod clock;
pub(crate) mod evidence;
mod group;
mod input;
mod join;
mod matrix;
mod progress;

use crate::files::install;
use anyhow::{Context, Result, ensure};
use clap::{Parser, ValueEnum};
use input::{Inputs, Role};
use std::{
    fs,
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Aligner {
    /// Match on a landmark-validated retention-time axis.
    Calibrated,
    /// Join primary peaks by measured mass and native apex time.
    Join,
}

#[derive(Parser)]
#[command(about = "Quantify a batch of centroided analytical-standard acquisitions")]
pub struct Command {
    /// Read batch settings and the acquisition list from this JSON manifest.
    manifest: PathBuf,
    /// Write the batch bundle to this new directory.
    output: PathBuf,
    /// Resolve acquisition file paths relative to this directory.
    #[arg(long)]
    raw_root: PathBuf,
    /// Choose how peaks are matched across acquisitions.
    #[arg(long, value_enum, default_value = "calibrated")]
    aligner: Aligner,
    /// Recover supported MS1 peaks in empty cells and retain a detections-only matrix.
    #[arg(long)]
    gap_fill: bool,
}

pub fn run(command: Command) -> Result<()> {
    let progress = progress::Progress::new()?;
    progress.stage("Checking inputs");
    let inputs = Inputs::load(&command.manifest, &command.raw_root)?;
    ensure!(
        fs::symlink_metadata(&command.output)
            .is_err_and(|error| error.kind() == std::io::ErrorKind::NotFound),
        "output already exists or is inaccessible"
    );
    ensure!(
        command.aligner == Aligner::Join
            || inputs
                .sources
                .iter()
                .filter(|source| source.role != Role::Blank)
                .count()
                >= 2,
        "no_valid_reference: fewer than two nonblank acquisitions"
    );
    let parent = command
        .output
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let staging = tempfile::tempdir_in(parent).context("creating batch staging directory")?;
    progress.files("Detecting peaks", inputs.sources.len());
    let runs = inputs
        .manifest
        .acquisitions
        .iter()
        .enumerate()
        .map(|(index, entry)| {
            let acquisition = evidence::Run::load(&inputs, index, staging.path())
                .with_context(|| format!("acquisition {}", entry.acquisition_id))?;
            progress.file_completed();
            Ok(acquisition)
        })
        .collect::<Result<Vec<_>>>()?;
    progress.stage("Aligning");
    let calibration = match command.aligner {
        Aligner::Calibrated => Some(clock::select(&runs, &inputs.manifest)?),
        Aligner::Join => None,
    };
    let axis = clock::TimeAxis::from(calibration.as_ref());
    let mut matrix = matrix::detections(&runs, axis, &inputs.manifest);
    if command.gap_fill {
        progress.files("Filling gaps", runs.len());
        matrix::fill_gaps(&inputs, &runs, axis, &mut matrix, || {
            progress.file_completed()
        })?;
    }
    progress.stage("Writing");
    bundle::write(
        staging.path(),
        &inputs,
        &runs,
        calibration.as_ref(),
        &matrix,
        command.gap_fill,
    )?;
    install(staging.path(), &command.output)?;
    progress.finish();
    Ok(())
}
