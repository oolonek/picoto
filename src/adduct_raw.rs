use crate::files::file_digest;
use crate::spectrum::read_spectra;
use anyhow::{Context, Result, ensure};
use std::{
    collections::{HashMap, HashSet},
    path::Path,
};

pub(super) struct TraceRequest {
    pub trace_index: usize,
    pub contributors: Vec<(String, usize)>,
    pub apex_scan_id: String,
    pub native_apex_seconds: f64,
    pub height: f64,
}

pub(super) struct Profile {
    pub points: Vec<(usize, f64)>,
    pub apex: usize,
}

fn verify_digest(path: &Path, expected: &str) -> Result<()> {
    ensure!(
        file_digest(path)? == expected,
        "raw SHA-256 mismatch for {}",
        path.display()
    );
    Ok(())
}

pub(super) fn profiles(
    path: &Path,
    expected_sha256: &str,
    polarity: i8,
    requests: Vec<TraceRequest>,
    charge_scans: &HashMap<String, Vec<usize>>,
) -> Result<(HashMap<usize, Profile>, HashSet<usize>)> {
    ensure!(matches!(polarity, -1 | 1), "invalid acquisition polarity");
    verify_digest(path, expected_sha256)?;
    if requests.is_empty() && charge_scans.is_empty() {
        return Ok((HashMap::new(), HashSet::new()));
    }
    let mut contributors = HashMap::<&str, Vec<(usize, usize, usize)>>::new();
    let mut traces = Vec::with_capacity(requests.len());
    for (request_index, request) in requests.iter().enumerate() {
        ensure!(
            !request.contributors.is_empty()
                && request.height.is_finite()
                && request.height > 0.0
                && request.native_apex_seconds.is_finite()
                && request.native_apex_seconds >= 0.0,
            "invalid evidence for trace {}",
            request.trace_index
        );
        traces.push((Vec::with_capacity(request.contributors.len()), None));
        for (position, (scan_id, ordinal)) in request.contributors.iter().enumerate() {
            contributors
                .entry(scan_id)
                .or_default()
                .push((request_index, position, *ordinal));
        }
    }

    let mut seen = HashSet::new();
    let mut used_ordinals = HashSet::new();
    let mut ms1_count = 0;
    let mut last_ms1_time = None;
    let mut assigned_scans = 0;
    let mut conflicts = HashSet::new();
    read_spectra(path, &mut |scan| {
        ensure!(
            !scan.id.trim().is_empty() && !seen.contains(&scan.id),
            "empty or duplicate native scan ID {}",
            scan.id
        );
        ensure!(
            scan.centroided
                && scan.polarity == polarity
                && scan.rt_seconds.is_finite()
                && scan.rt_seconds >= 0.0,
            "invalid scan metadata for {}",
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
        if let Some(assignments) = charge_scans.get(&scan.id) {
            ensure!(scan.ms_level == 2, "expected MS2 scan {}", scan.id);
            assigned_scans += 1;
            if scan
                .precursor
                .as_ref()
                .and_then(|precursor| precursor.charge)
                .is_some_and(|charge| charge.unsigned_abs() > 1)
            {
                conflicts.extend(assignments.iter().copied());
            }
        }
        if let Some(entries) = contributors.remove(scan.id.as_str()) {
            ensure!(scan.ms_level == 1, "expected MS1 scan {}", scan.id);
            used_ordinals.clear();
            for (request_index, position, ordinal) in entries {
                let request = &requests[request_index];
                let (points, apex) = &mut traces[request_index];
                ensure!(
                    position == points.len()
                        && points
                            .last()
                            .is_none_or(|&(previous, _)| previous < ms1_count),
                    "repeated or out-of-order contributor for trace {} in {}",
                    request.trace_index,
                    scan.id
                );
                ensure!(
                    used_ordinals.insert(ordinal),
                    "centroid {ordinal} reused in {}",
                    scan.id
                );
                let intensity = scan
                    .peaks
                    .get(ordinal)
                    .with_context(|| format!("missing centroid {ordinal} in {}", scan.id))?
                    .intensity;
                ensure!(intensity > 0.0, "zero contributor intensity in {}", scan.id);
                if scan.id == request.apex_scan_id {
                    ensure!(
                        scan.rt_seconds == request.native_apex_seconds
                            && intensity == request.height,
                        "apex time or height mismatch for trace {}",
                        request.trace_index
                    );
                    *apex = Some(ms1_count);
                } else {
                    ensure!(
                        intensity < request.height
                            || (apex.is_some() && intensity == request.height),
                        "inconsistent apex for trace {}",
                        request.trace_index
                    );
                }
                points.push((ms1_count, intensity));
            }
        }
        if scan.ms_level == 1 {
            ensure!(
                last_ms1_time.is_none_or(|previous| previous < scan.rt_seconds),
                "non-increasing MS1 time in {}",
                scan.id
            );
            last_ms1_time = Some(scan.rt_seconds);
            ms1_count += 1;
        }
        seen.insert(scan.id);
        Ok(())
    })?;
    verify_digest(path, expected_sha256)?;
    ensure!(contributors.is_empty(), "missing MS1 contributor scan");
    ensure!(
        assigned_scans == charge_scans.len(),
        "missing assigned MS2 scan"
    );
    let mut profiles = HashMap::with_capacity(requests.len());
    for (request, (points, apex)) in requests.iter().zip(traces) {
        let apex =
            apex.with_context(|| format!("missing apex for trace {}", request.trace_index))?;
        ensure!(
            profiles
                .insert(request.trace_index, Profile { points, apex })
                .is_none(),
            "duplicate trace index {}",
            request.trace_index
        );
    }
    Ok((profiles, conflicts))
}
