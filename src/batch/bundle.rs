use super::{
    clock::{Calibration, TimeAxis},
    evidence::{Run, SourceBlock},
    group::Member,
    input::Inputs,
    matrix::Matrix,
};
use crate::files::{digest, file_digest, table};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{BufWriter, Read, Seek, SeekFrom, Write},
    path::Path,
};

fn algorithm_digest() -> String {
    let mut hash = Sha256::new();
    for source in [
        include_str!("../batch.rs"),
        include_str!("input.rs"),
        include_str!("evidence.rs"),
        include_str!("clock.rs"),
        include_str!("group.rs"),
        include_str!("join.rs"),
        include_str!("matrix.rs"),
        include_str!("bundle.rs"),
        include_str!("../files.rs"),
        include_str!("../feature.rs"),
        include_str!("../ion_forms.rs"),
        include_str!("../adduct_shape.rs"),
        include_str!("../output.rs"),
        include_str!("../spectrum.rs"),
        include_str!("../mzml.rs"),
        include_str!("../mzxml.rs"),
    ] {
        hash.update(source.as_bytes());
        hash.update([0]);
    }
    format!("{:x}", hash.finalize())
}
fn reference(member: Member, runs: &[Run]) -> Value {
    let run = &runs[member.run];
    let trace = member.get(runs);
    let (first, ordinal) = run.key(trace);
    json!({"acquisition_id":run.id,"trace_index":member.trace,"first_scan_id":first,"first_centroid_ordinal":ordinal,"audit_record":trace.audit_record})
}
fn hashes(root: &Path, current: &Path, entries: &mut BTreeMap<String, String>) -> Result<()> {
    for entry in fs::read_dir(current)? {
        let entry = entry?;
        let path = entry.path();
        if entry.file_type()?.is_dir() {
            hashes(root, &path, entries)?;
        } else {
            entries.insert(
                path.strip_prefix(root)?
                    .to_str()
                    .context("invalid output member path")?
                    .to_owned(),
                file_digest(&path)?,
            );
        }
    }
    Ok(())
}
fn trace_table(staging: &Path, runs: &[Run]) -> Result<()> {
    let mut writer = table(
        &staging.join("traces.tsv"),
        &[
            "acquisition_id",
            "run_index",
            "trace_index",
            "audit_record",
            "local_feature_id",
            "mz",
            "raw_rt_seconds",
            "first_scan_id",
            "apex_scan_id",
            "last_scan_id",
            "first_rt_seconds",
            "last_rt_seconds",
            "height",
            "area",
            "scan_lapse",
            "contested",
            "contributors",
        ],
    )?;
    for (run_index, run) in runs.iter().enumerate() {
        for (trace_index, trace) in run.traces.iter().enumerate() {
            let [first, apex, last] = run.times(trace);
            let points: Vec<_> = trace
                .points
                .iter()
                .map(|&(scan, ordinal)| (&run.scans[scan].id, ordinal))
                .collect();
            writer.write_record([
                run.id.clone(),
                run_index.to_string(),
                trace_index.to_string(),
                trace.audit_record.to_string(),
                number(trace.local_id),
                trace.mass.to_string(),
                apex.to_string(),
                points[0].0.to_owned(),
                points[trace.apex_index].0.to_owned(),
                points.last().unwrap().0.to_owned(),
                first.to_string(),
                last.to_string(),
                trace.apex.to_string(),
                number((!trace.lapse && !trace.contested).then_some(trace.area)),
                trace.lapse.to_string(),
                trace.contested.to_string(),
                serde_json::to_string(&points)?,
            ])?;
        }
    }
    writer.flush()?;
    Ok(())
}
fn number(value: Option<impl ToString>) -> String {
    value.map(|value| value.to_string()).unwrap_or_default()
}

/// Writes a local block to every output under a batch-level `FEATURE_ID` and returns the SHA-256 of the rewritten block.
fn relabel(
    outputs: &mut [&mut dyn Write],
    block: &[u8],
    local: usize,
    identifier: &str,
) -> Result<String> {
    let prefix = format!("BEGIN IONS\nFEATURE_ID={local}\n");
    let rest = block
        .strip_prefix(prefix.as_bytes())
        .context("source block local FEATURE_ID mismatch")?;
    let header = format!("BEGIN IONS\nFEATURE_ID={identifier}\n");
    for output in outputs {
        output.write_all(header.as_bytes())?;
        output.write_all(rest)?;
    }
    let mut hash = Sha256::new();
    hash.update(header);
    hash.update(rest);
    Ok(format!("{:x}", hash.finalize()))
}

fn copy_spectrum(
    source: &mut File,
    outputs: &mut [&mut dyn Write],
    buffer: &mut Vec<u8>,
    block: &SourceBlock,
    local: usize,
    identifier: &str,
) -> Result<String> {
    source.seek(SeekFrom::Start(block.offset))?;
    buffer.resize(block.bytes, 0);
    source.read_exact(buffer)?;
    ensure!(digest(buffer) == block.digest, "source MS2 block changed");
    relabel(outputs, buffer, local, identifier)
}

/// Keeps native annotation spectra outside the quantitative matrix when their placement is unsupported.
fn unplaced_spectra(staging: &Path, runs: &[Run], matrix: &Matrix, batch_id: &str) -> Result<()> {
    let mut placements: Vec<_> = runs
        .iter()
        .map(|run| vec![None; run.blocks.len()])
        .collect();
    let mut mark = |member: Member, reason: &'static str| -> Result<()> {
        if let Some(local) = member.get(runs).local_id {
            let slot = placements[member.run]
                .get_mut(local - 1)
                .context("missing native spectrum")?;
            ensure!(
                slot.replace(reason).is_none(),
                "native spectrum assigned twice"
            );
        }
        Ok(())
    };
    for row in &matrix.rows {
        for &member in &row.members {
            mark(member, "aligned")?;
        }
    }
    for conflict in &matrix.conflicts {
        if conflict.reason != "competing_recovery" {
            for &member in &conflict.members {
                mark(member, conflict.reason)?;
            }
        }
    }
    let mut table = table(
        &staging.join("unplaced_ms2.tsv"),
        &[
            "unplaced_feature_id",
            "acquisition_id",
            "local_feature_id",
            "audit_record",
            "trace_index",
            "reason",
            "mz",
            "raw_rt_seconds",
            "height",
            "area",
            "source_mgf",
            "source_offset",
            "source_bytes",
            "source_sha256",
            "native_scan_ids",
            "unplaced_block_sha256",
        ],
    )?;
    let mut output = BufWriter::new(File::create(staging.join("unplaced_ms2.mgf"))?);
    let mut buffer = Vec::new();
    for (run_index, (run, reasons)) in runs.iter().zip(placements).enumerate() {
        ensure!(
            reasons.iter().all(Option::is_some),
            "unaccounted native spectrum in {}",
            run.id
        );
        if reasons.iter().all(|reason| *reason == Some("aligned")) {
            continue;
        }
        let mut source = File::open(staging.join(&run.block_path))?;
        for (trace_index, trace) in run.traces.iter().enumerate() {
            let Some(local) = trace.local_id else {
                continue;
            };
            let reason = reasons[local - 1].unwrap();
            if reason == "aligned" {
                continue;
            }
            let identifier = format!("UF1-{batch_id}-{}-{local}", run_index + 1);
            let block = &run.blocks[local - 1];
            let checksum = copy_spectrum(
                &mut source,
                &mut [&mut output],
                &mut buffer,
                block,
                local,
                &identifier,
            )?;
            table.write_record([
                &identifier,
                &run.id,
                &local.to_string(),
                &trace.audit_record.to_string(),
                &trace_index.to_string(),
                reason,
                &trace.mass.to_string(),
                &run.times(trace)[1].to_string(),
                &trace.apex.to_string(),
                &trace.area.to_string(),
                &run.block_path,
                &block.offset.to_string(),
                &block.bytes.to_string(),
                &block.digest,
                &serde_json::to_string(&block.scans)?,
                &checksum,
            ])?;
        }
    }
    output.flush()?;
    table.flush()?;
    Ok(())
}

/// Writes the representative MS2 block of each row, the same block paired with its MS1 isotope block, and their ledgers.
fn spectra(staging: &Path, runs: &[Run], matrix: &Matrix, identifiers: &[String]) -> Result<()> {
    let mut output = BufWriter::new(File::create(staging.join("batch_ms2.mgf"))?);
    let mut paired = BufWriter::new(File::create(staging.join("batch_sirius.mgf"))?);
    let mut isotopes = table(
        &staging.join("batch_sirius.tsv"),
        &[
            "batch_feature_id",
            "acquisition_id",
            "trace_index",
            "audit_record",
            "local_feature_id",
            "apex_scan_id",
            "ms1_block_sha256",
        ],
    )?;
    let mut links = table(
        &staging.join("spectra.tsv"),
        &[
            "batch_feature_id",
            "acquisition_id",
            "trace_index",
            "audit_record",
            "local_feature_id",
            "source_mgf",
            "source_block_ordinal",
            "source_offset",
            "source_bytes",
            "source_sha256",
            "contributor_ordinal",
            "native_scan_id",
            "selected_for_batch",
            "batch_block_sha256",
        ],
    )?;
    let mut cached: Option<(usize, File)> = None;
    let mut buffer = Vec::new();
    for (row, identifier) in matrix.rows.iter().zip(identifiers) {
        let mut selected = false;
        for &member in &row.members {
            let trace = member.get(runs);
            let Some(local) = trace.local_id else {
                continue;
            };
            let run = &runs[member.run];
            let block = run
                .blocks
                .get(local - 1)
                .context("missing source MS2 block")?;
            ensure!(!block.scans.is_empty(), "missing native MS2 contributors");
            let representative = !selected;
            let mut rewritten_digest = String::new();
            if representative {
                if cached
                    .as_ref()
                    .is_none_or(|(index, _)| *index != member.run)
                {
                    cached = Some((member.run, File::open(staging.join(&run.block_path))?));
                }
                let source = &mut cached.as_mut().unwrap().1;
                let isotope_digest =
                    relabel(&mut [&mut paired], &block.isotope_block, local, identifier)?;
                rewritten_digest = copy_spectrum(
                    source,
                    &mut [&mut output, &mut paired],
                    &mut buffer,
                    block,
                    local,
                    identifier,
                )?;
                isotopes.write_record([
                    identifier,
                    &run.id,
                    &member.trace.to_string(),
                    &trace.audit_record.to_string(),
                    &local.to_string(),
                    &run.scans[trace.points[trace.apex_index].0].id,
                    &isotope_digest,
                ])?;
                selected = true;
            }
            for (index, native) in block.scans.iter().enumerate() {
                links.write_record([
                    identifier.clone(),
                    run.id.clone(),
                    member.trace.to_string(),
                    trace.audit_record.to_string(),
                    local.to_string(),
                    run.block_path.clone(),
                    local.to_string(),
                    block.offset.to_string(),
                    block.bytes.to_string(),
                    block.digest.clone(),
                    (index + 1).to_string(),
                    native.clone(),
                    representative.to_string(),
                    rewritten_digest.clone(),
                ])?;
            }
        }
    }
    output.flush()?;
    paired.flush()?;
    links.flush()?;
    isotopes.flush()?;
    Ok(())
}

pub(super) fn write(
    staging: &Path,
    inputs: &Inputs,
    runs: &[Run],
    calibration: Option<&Calibration>,
    matrix: &Matrix,
    gap_filling: bool,
) -> Result<()> {
    let axis = TimeAxis::from(calibration);
    let algorithm = algorithm_digest();
    let lock = digest(include_bytes!("../../Cargo.lock"));
    let mut method = serde_json::to_value(&inputs.manifest)?;
    let object = method.as_object_mut().unwrap();
    object.remove("metadata_path");
    object.remove("acquisitions");
    let identities:Vec<_>=inputs.sources.iter().zip(runs).map(|(source,run)|json!({"acquisition_id":run.id,"role":source.role,"raw_sha256":source.digest})).collect();
    let clock_description = match calibration {
        Some(value) => {
            json!({"reference":runs[value.clock().reference].id,"markers":value.markers,"maps":value.clock().maps,"acquisitions":identities})
        }
        None => json!({"axis":"native_seconds","acquisitions":identities}),
    };
    let clock_id = digest(&serde_json_canonicalizer::to_vec(&clock_description)?);
    let batch_id = digest(&serde_json_canonicalizer::to_vec(
        &json!({"engine":algorithm,"lock":lock,"method":method,"acquisitions":identities,"clock_id":clock_id}),
    )?);
    let identifiers: Vec<_> = (1..=matrix.rows.len())
        .map(|ordinal| format!("BF1-{batch_id}-{ordinal}"))
        .collect();
    trace_table(staging, runs)?;
    let matrix_writer = |filename: &str| {
        csv::WriterBuilder::new()
            .delimiter(b'\t')
            .terminator(csv::Terminator::Any(b'\n'))
            .from_path(staging.join(filename))
    };
    let mut writer = matrix_writer("matrix.tsv")?;
    let mut primary = gap_filling
        .then(|| matrix_writer("matrix.detected.tsv"))
        .transpose()?;
    let mut header = csv::StringRecord::new();
    header.extend(["batch_feature_id", "mz", "aligned_rt_seconds"]);
    header.extend(runs.iter().map(|run| format!("area.{}", run.id)));
    writer.write_record(&header)?;
    if let Some(primary) = &mut primary {
        primary.write_record(&header)?;
    }
    let mut observations = table(
        &staging.join("observations.tsv"),
        &[
            "batch_feature_id",
            "acquisition_id",
            "clock_id",
            "state",
            "reason",
            "mz",
            "raw_rt_seconds",
            "aligned_rt_seconds",
            "height",
            "area",
            "trace_index",
            "audit_record",
            "local_feature_id",
            "first_scan_id",
            "apex_scan_id",
            "last_scan_id",
            "first_rt_seconds",
            "last_rt_seconds",
            "ms1_data_points",
            "search_mz_min",
            "search_mz_max",
            "search_rt_min",
            "search_rt_max",
            "alternatives",
        ],
    )?;
    let mut counts = vec![BTreeMap::<&str, usize>::new(); runs.len()];
    let mut record = csv::StringRecord::new();
    for (index, row) in matrix.rows.iter().enumerate() {
        let identifier = &identifiers[index];
        record.clear();
        record.push_field(identifier);
        record.push_field(&row.mass.to_string());
        record.push_field(&row.time.to_string());
        for (run_index, cell) in matrix.cells[index].iter().enumerate() {
            let run = &runs[run_index];
            let trace = cell.member.map(|member| member.get(runs));
            let times = trace.map(|trace| run.times(trace));
            let area = number(trace.map(|trace| trace.area));
            record.push_field(&area);
            *counts[run_index].entry(cell.state).or_default() += 1;
            let scan = |position: Option<usize>| {
                position
                    .map(|index| run.scans[index].id.clone())
                    .unwrap_or_default()
            };
            observations.write_record([
                identifier.clone(),
                run.id.clone(),
                clock_id.clone(),
                cell.state.into(),
                cell.reason.into(),
                number(trace.map(|trace| trace.mass)),
                number(times.map(|times| times[1])),
                number(times.and_then(|times| axis.forward(run_index, times[1]))),
                number(trace.map(|trace| trace.apex)),
                area,
                number(cell.member.map(|member| member.trace)),
                number(trace.map(|trace| trace.audit_record)),
                number(trace.and_then(|trace| trace.local_id)),
                scan(trace.map(|trace| trace.points[0].0)),
                scan(trace.map(|trace| trace.points[trace.apex_index].0)),
                scan(trace.map(|trace| trace.points.last().unwrap().0)),
                number(times.map(|times| times[0])),
                number(times.map(|times| times[2])),
                number(trace.map(|trace| trace.points.len())),
                row.masses[0].to_string(),
                row.masses[1].to_string(),
                number(cell.bounds.map(|bounds| bounds[0])),
                number(cell.bounds.map(|bounds| bounds[1])),
                serde_json::to_string(&cell.alternatives)?,
            ])?;
        }
        writer.write_record(&record)?;
        if let Some(primary) = &mut primary {
            let areas = record
                .iter()
                .skip(3)
                .zip(&matrix.cells[index])
                .map(
                    |(area, cell)| {
                        if cell.state == "detected" { area } else { "" }
                    },
                );
            primary.write_record(record.iter().take(3).chain(areas))?;
        }
    }
    writer.flush()?;
    if let Some(primary) = &mut primary {
        primary.flush()?;
    }
    observations.flush()?;
    let mut conflicts = table(
        &staging.join("conflicts.tsv"),
        &["reason", "members", "edges"],
    )?;
    for conflict in &matrix.conflicts {
        let members: Vec<_> = conflict
            .members
            .iter()
            .map(|&member| reference(member, runs))
            .collect();
        conflicts.write_record([
            conflict.reason.to_string(),
            serde_json::to_string(&members)?,
            serde_json::to_string(&conflict.edges)?,
        ])?;
    }
    conflicts.flush()?;
    if calibration.is_none() {
        let mut audit = table(
            &staging.join("join-competition.tsv"),
            &[
                "round",
                "seed_acquisition_id",
                "seed_trace_index",
                "candidate_acquisition_id",
                "candidate_trace_index",
                "score",
                "selected",
            ],
        )?;
        for edge in &matrix.competition {
            audit.write_record([
                edge.round.to_string(),
                runs[edge.seed.run].id.clone(),
                edge.seed.trace.to_string(),
                runs[edge.candidate.run].id.clone(),
                edge.candidate.trace.to_string(),
                edge.score.to_string(),
                edge.selected.to_string(),
            ])?;
        }
        audit.flush()?;
    }
    spectra(staging, runs, matrix, &identifiers)?;
    unplaced_spectra(staging, runs, matrix, &batch_id)?;
    let mut members = BTreeMap::new();
    hashes(staging, staging, &mut members)?;
    let sources:Vec<_>=inputs.sources.iter().zip(&inputs.manifest.acquisitions).map(|(source,entry)|json!({"acquisition_id":entry.acquisition_id,"filename":entry.filename,"raw_path":entry.raw_path,"raw_sha256":source.digest,"sample_type":source.role})).collect();
    for (source, run) in inputs.sources.iter().zip(runs) {
        ensure!(
            file_digest(&source.path)? == source.digest,
            "{}: input changed during batch processing",
            run.id
        );
    }
    let reference = calibration.map(|value| &runs[value.clock().reference]);
    let weights = calibration
        .is_none()
        .then(|| json!({"mz":super::join::MASS_WEIGHT,"retention_time":super::join::TIME_WEIGHT}));
    let provenance = json!({"schema_version":1,"picoto_version":env!("CARGO_PKG_VERSION"),"algorithm_sha256":algorithm,"cargo_lock_sha256":lock,"batch_digest":batch_id,"clock_id":clock_id,"aligner":if calibration.is_some() {"calibrated"} else {"join"},"join_weights":weights,"reference_acquisition":reference.map(|run| &run.id),"reference_type":reference.map(|run| run.role),"metadata_sha256":inputs.metadata_digest,"scientific_settings":method,"gap_filling":gap_filling,"sources":sources,"calibration":calibration,"counts_by_run":counts,"indexing":"run_index and trace_index are zero-based in traces.tsv. audit_record and local_feature_id are one-based. Raw centroid ordinals are zero-based in original scan order.","members_sha256":members});
    let mut output = BufWriter::new(File::create(staging.join("provenance.json"))?);
    serde_json::to_writer_pretty(&mut output, &provenance)?;
    std::io::Write::flush(&mut output)?;
    Ok(())
}
