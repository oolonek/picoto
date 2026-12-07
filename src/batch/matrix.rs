use super::{
    clock::{Candidate, TimeAxis},
    evidence::Run,
    group::{self, Member},
    input::{Inputs, Manifest},
    join::{self, Competition},
};
use crate::spectrum;
use anyhow::{Context, Result};
use serde::Serialize;
use std::collections::{HashMap, HashSet};

type Bounds = [f64; 2];
#[derive(Debug, Serialize)]
pub(super) struct Conflict {
    pub reason: &'static str,
    pub members: Vec<Member>,
    pub edges: Vec<(Member, Member, f64, f64)>,
}
pub(super) struct Row {
    pub members: Vec<Member>,
    pub mass: f64,
    pub time: f64,
    pub masses: Bounds,
    pub apex: Bounds,
    pub envelope: Option<Bounds>,
}
#[derive(Debug)]
pub(super) struct Cell {
    pub state: &'static str,
    pub reason: &'static str,
    pub member: Option<Member>,
    pub bounds: Option<Bounds>,
    pub alternatives: Vec<Member>,
}
impl Cell {
    fn empty(state: &'static str, reason: &'static str) -> Self {
        Self {
            state,
            reason,
            member: None,
            bounds: None,
            alternatives: Vec::new(),
        }
    }
}
pub(super) struct Matrix {
    pub rows: Vec<Row>,
    pub cells: Vec<Vec<Cell>>,
    pub conflicts: Vec<Conflict>,
    pub competition: Vec<Competition>,
}

fn matches(
    first: Member,
    second: Member,
    runs: &[Run],
    axis: TimeAxis<'_>,
    settings: &Manifest,
) -> bool {
    let left = first.get(runs);
    let right = second.get(runs);
    first.run != second.run
        && settings.same_mass(left.mass, right.mass)
        && (matches!(axis, TimeAxis::Native) || group::same_charge(left, right))
        && axis
            .forward(first.run, first.times(runs)[1])
            .zip(axis.forward(second.run, second.times(runs)[1]))
            .is_some_and(|(first, second)| (first - second).abs() <= settings.match_rt_seconds)
}
fn rejection(
    members: &[Member],
    runs: &[Run],
    clock: &Candidate,
    settings: &Manifest,
) -> Option<&'static str> {
    if members.len() > 1 {
        let mut occupied = HashSet::with_capacity(members.len().min(runs.len()));
        if members.iter().any(|member| !occupied.insert(member.run)) {
            return Some("duplicate_run");
        }
        if members.iter().enumerate().any(|(index, &first)| {
            members[index + 1..]
                .iter()
                .any(|&second| !matches(first, second, runs, TimeAxis::Calibrated(clock), settings))
        }) {
            return Some("bridge");
        }
    }
    members
        .iter()
        .any(|member| member.get(runs).contested)
        .then_some("contested")
}

/// Separates measured elution envelopes only across a gap wider than the clock uncertainty on both sides.
fn separated_groups(
    members: &[Member],
    runs: &[Run],
    clock: &Candidate,
    settings: &Manifest,
) -> Option<Vec<Vec<Member>>> {
    let mut intervals = Vec::with_capacity(members.len());
    for &member in members {
        let [start, _, end] = member.times(runs);
        let map = &clock.maps[member.run];
        if !map.supports_raw([start, end]) {
            return None;
        }
        intervals.push((
            map.forward(start)? - settings.max_check_residual_seconds,
            map.forward(end)? + settings.max_check_residual_seconds,
            member,
        ));
    }
    intervals.sort_unstable_by(|first, second| {
        first.0.total_cmp(&second.0).then(first.2.cmp(&second.2))
    });
    let mut groups = Vec::new();
    let mut group = Vec::new();
    let mut through = f64::NEG_INFINITY;
    for (start, end, member) in intervals {
        if start > through && !group.is_empty() {
            groups.push(std::mem::take(&mut group));
        }
        through = through.max(end);
        group.push(member);
    }
    if groups.is_empty() {
        return None;
    }
    groups.push(group);
    Some(groups)
}

fn excluded(
    reason: &'static str,
    members: Vec<Member>,
    runs: &[Run],
    clock: &Candidate,
    settings: &Manifest,
) -> Conflict {
    let mut edges = Vec::new();
    for (index, &first) in members.iter().enumerate() {
        for &second in &members[index + 1..] {
            if matches(first, second, runs, TimeAxis::Calibrated(clock), settings) {
                let position = |member: Member| {
                    clock.maps[member.run]
                        .forward(member.times(runs)[1])
                        .unwrap()
                };
                edges.push((
                    first,
                    second,
                    second.get(runs).mass - first.get(runs).mass,
                    position(second) - position(first),
                ));
            }
        }
    }
    Conflict {
        reason,
        members,
        edges,
    }
}

fn calibrated_groups(
    runs: &[Run],
    clock: &Candidate,
    settings: &Manifest,
) -> (Vec<Vec<Member>>, Vec<Conflict>) {
    let mut conflicts = Vec::new();
    let mut eligible = Vec::new();
    for member in group::primary(runs) {
        let trace = member.get(runs);
        if trace.lapse
            || clock.maps[member.run]
                .forward(member.times(runs)[1])
                .is_none()
        {
            conflicts.push(Conflict {
                reason: if trace.lapse {
                    "scan_lapse"
                } else {
                    "calibration"
                },
                members: vec![member],
                edges: Vec::new(),
            });
        } else {
            eligible.push(member);
        }
    }
    let groups = group::components(eligible, runs, settings, |first, second| {
        matches(first, second, runs, TimeAxis::Calibrated(clock), settings)
    });
    let mut accepted = Vec::with_capacity(groups.len());
    for members in groups {
        let Some(reason) = rejection(&members, runs, clock, settings) else {
            accepted.push(members);
            continue;
        };
        if reason == "duplicate_run"
            && let Some(separated) = separated_groups(&members, runs, clock, settings)
        {
            let decisions: Vec<_> = separated
                .into_iter()
                .map(|part| {
                    let reason = if part.len() == 1 {
                        Some("no_supported_partner")
                    } else {
                        rejection(&part, runs, clock, settings)
                    };
                    (part, reason)
                })
                .collect();
            if decisions.iter().any(|(_, reason)| reason.is_none()) {
                for (part, reason) in decisions {
                    if let Some(reason) = reason {
                        conflicts.push(excluded(reason, part, runs, clock, settings));
                    } else {
                        accepted.push(part);
                    }
                }
                continue;
            }
        }
        conflicts.push(excluded(reason, members, runs, clock, settings));
    }
    (accepted, conflicts)
}

fn summarize_groups(
    accepted: Vec<Vec<Member>>,
    runs: &[Run],
    axis: TimeAxis<'_>,
    settings: &Manifest,
) -> Vec<Row> {
    let mut rows = Vec::with_capacity(accepted.len());
    for mut members in accepted {
        members.sort_by_key(|member| (member.run, runs[member.run].key(member.get(runs))));
        let mut masses = Vec::new();
        let mut times = Vec::new();
        let mut mass_sum = 0.0;
        let mut time_sum = 0.0;
        let mut bounds = [0.0_f64, f64::INFINITY];
        let mut apex = [0.0_f64, f64::INFINITY];
        let mut envelope = Some([f64::INFINITY, 0.0_f64]);
        for &member in &members {
            let mass = member.get(runs).mass;
            let [start, time, end] = member.times(runs);
            let aligned = axis.forward(member.run, time).unwrap();
            match axis {
                TimeAxis::Native => {
                    mass_sum += mass;
                    time_sum += time;
                }
                TimeAxis::Calibrated(_) => {
                    masses.push(mass);
                    times.push(aligned);
                }
            }
            let ratio = settings.match_ppm * 0.5e-6;
            bounds[0] = bounds[0]
                .max((mass - settings.match_floor_da).min(mass * (1.0 - ratio) / (1.0 + ratio)));
            bounds[1] = bounds[1]
                .min((mass + settings.match_floor_da).max(mass * (1.0 + ratio) / (1.0 - ratio)));
            apex[0] = apex[0].max(aligned - settings.match_rt_seconds);
            apex[1] = apex[1].min(aligned + settings.match_rt_seconds);
            envelope = envelope.and_then(|previous| {
                Some([
                    previous[0].min(axis.forward(member.run, start)? - settings.match_rt_seconds),
                    previous[1].max(axis.forward(member.run, end)? + settings.match_rt_seconds),
                ])
            });
        }
        let (mass, time) = match axis {
            TimeAxis::Native => (
                mass_sum / members.len() as f64,
                time_sum / members.len() as f64,
            ),
            TimeAxis::Calibrated(_) => (group::median(&mut masses), group::median(&mut times)),
        };
        rows.push(Row {
            members,
            mass,
            time,
            masses: bounds,
            apex,
            envelope,
        });
    }
    rows.sort_by_key(|row| {
        let first = row.members[0];
        (first.run, runs[first.run].key(first.get(runs)))
    });
    rows
}

fn coverage(run: &Run, range: Bounds, masses: Bounds, settings: &Manifest) -> bool {
    let scans = &run.scans;
    if scans.is_empty() {
        return false;
    }
    let after_start = scans.partition_point(|scan| scan.seconds <= range[0]);
    let end = scans.partition_point(|scan| scan.seconds < range[1]);
    if after_start == 0 || end >= scans.len() {
        return false;
    }
    let section = &scans[after_start - 1..=end];
    let contains = |bounds: Bounds| bounds[0] <= masses[0] && bounds[1] >= masses[1];
    section
        .iter()
        .filter(|scan| scan.seconds >= range[0] && scan.seconds <= range[1])
        .count()
        >= settings.detector.min_scans
        && section
            .windows(2)
            .all(|pair| pair[1].seconds - pair[0].seconds <= settings.coverage.max_scan_gap_seconds)
        && section.iter().all(|scan| {
            if scan.windows.is_empty() {
                settings.coverage.mass_range.is_some_and(contains)
            } else {
                scan.windows.iter().copied().any(contains)
            }
        })
}

/// Measures raw centroids in the outstanding target searches in one pass per acquisition.
fn raw_maxima(
    inputs: &Inputs,
    run_index: usize,
    rows: &[Row],
    cells: &mut [Vec<Cell>],
) -> Result<()> {
    let mut windows: Vec<_> = cells
        .iter()
        .enumerate()
        .filter(|(_, row)| row[run_index].state == "missing")
        .map(|(index, row)| (index, row[run_index].bounds.unwrap(), None::<f64>))
        .collect();
    if windows.is_empty() {
        return Ok(());
    }
    windows.sort_by(|first, second| first.1[0].total_cmp(&second.1[0]));
    let mut next = 0;
    let mut active = Vec::<usize>::new();
    spectrum::read_spectra(&inputs.sources[run_index].path, &mut |mut scan| {
        if scan.ms_level != 1 {
            return Ok(());
        }
        while next < windows.len() && windows[next].1[0] <= scan.rt_seconds {
            active.push(next);
            next += 1;
        }
        active.retain(|&index| windows[index].1[1] >= scan.rt_seconds);
        if active.is_empty() {
            return Ok(());
        }
        if !scan.peaks.windows(2).all(|pair| pair[0].mz <= pair[1].mz) {
            scan.peaks
                .sort_unstable_by(|first, second| first.mz.total_cmp(&second.mz));
        }
        for &index in &active {
            let (row, _, maximum) = &mut windows[index];
            let [lower, upper] = rows[*row].masses;
            let start = scan.peaks.partition_point(|peak| peak.mz < lower);
            for peak in scan.peaks[start..]
                .iter()
                .take_while(|peak| peak.mz <= upper)
            {
                *maximum = Some(maximum.map_or(peak.intensity, |old| old.max(peak.intensity)));
            }
        }
        Ok(())
    })?;
    for (row, _, maximum) in windows {
        cells[row][run_index].reason = match maximum {
            None => "no_signal",
            Some(height) if height < inputs.manifest.recovery_min_height => "below_recovery_floor",
            Some(_) => "failed_shape",
        };
    }
    Ok(())
}

pub(super) fn detections(runs: &[Run], axis: TimeAxis<'_>, settings: &Manifest) -> Matrix {
    let (groups, conflicts, competition) = match axis {
        TimeAxis::Calibrated(clock) => {
            let (groups, conflicts) = calibrated_groups(runs, clock, settings);
            (groups, conflicts, Vec::new())
        }
        TimeAxis::Native => {
            let mut conflicts = Vec::new();
            let eligible = group::primary(runs).filter(|member| {
                let trace = member.get(runs);
                if trace.lapse || trace.contested {
                    conflicts.push(Conflict {
                        reason: if trace.lapse {
                            "scan_lapse"
                        } else {
                            "contested"
                        },
                        members: vec![*member],
                        edges: Vec::new(),
                    });
                    false
                } else {
                    true
                }
            });
            let (groups, competition) = join::groups(runs, settings, eligible);
            (groups, conflicts, competition)
        }
    };
    let rows = summarize_groups(groups, runs, axis, settings);
    let cells = rows
        .iter()
        .map(|row| {
            let mut cells: Vec<_> = (0..runs.len())
                .map(|_| Cell::empty("not_searched", "gap_filling_disabled"))
                .collect();
            for &member in &row.members {
                let cell = &mut cells[member.run];
                cell.state = "detected";
                cell.reason = "primary_ms1";
                cell.member = Some(member);
            }
            cells
        })
        .collect();
    Matrix {
        rows,
        cells,
        conflicts,
        competition,
    }
}

pub(super) fn fill_gaps(
    inputs: &Inputs,
    runs: &[Run],
    axis: TimeAxis<'_>,
    matrix: &mut Matrix,
    file_completed: impl Fn(),
) -> Result<()> {
    let settings = &inputs.manifest;
    let Matrix {
        rows,
        cells,
        conflicts,
        ..
    } = matrix;
    for (run_index, run) in runs.iter().enumerate() {
        if cells.iter().all(|row| row[run_index].member.is_some()) {
            file_completed();
            continue;
        }
        let mut trace_order: Vec<_> = (0..run.traces.len()).collect();
        trace_order
            .sort_by(|&first, &second| run.traces[first].mass.total_cmp(&run.traces[second].mass));
        let mut claim_counts = HashMap::<usize, usize>::new();
        for (row_index, row) in rows.iter().enumerate() {
            let cell = &mut cells[row_index][run_index];
            if cell.member.is_some() {
                continue;
            }
            cell.state = "unassessable";
            cell.reason = if matches!(axis, TimeAxis::Native) {
                "coverage"
            } else {
                "calibration"
            };
            let Some(raw_apex) = axis.inverse_interval(run_index, row.apex) else {
                continue;
            };
            cell.bounds = row
                .envelope
                .and_then(|range| axis.inverse_interval(run_index, range));
            if let Some(bounds) = cell.bounds {
                if coverage(run, bounds, row.masses, settings) {
                    cell.state = "missing";
                    cell.reason = "no_signal";
                } else {
                    cell.reason = "coverage";
                }
            }
            let mut unsuitable = None;
            let start =
                trace_order.partition_point(|&index| run.traces[index].mass < row.masses[0]);
            for &trace_index in trace_order[start..]
                .iter()
                .take_while(|&&index| run.traces[index].mass <= row.masses[1])
            {
                let member = Member {
                    run: run_index,
                    trace: trace_index,
                };
                let trace = member.get(runs);
                let [first, apex, last] = member.times(runs);
                if apex < raw_apex[0]
                    || apex > raw_apex[1]
                    || !row
                        .members
                        .iter()
                        .all(|&seed| matches(member, seed, runs, axis, settings))
                {
                    continue;
                }
                if !trace.shaped && !trace.contested && !trace.lapse {
                    continue;
                }
                *claim_counts.entry(trace_index).or_default() += 1;
                cell.alternatives.push(member);
                if !axis.supports_raw(run_index, [first, last]) {
                    unsuitable = Some("calibration");
                } else if trace.lapse || !coverage(run, [first, last], row.masses, settings) {
                    unsuitable = Some("coverage");
                }
            }
            if let Some(reason) = unsuitable {
                cell.state = "unassessable";
                cell.reason = reason;
            } else if !cell.alternatives.is_empty() {
                cell.state = "candidate";
            }
        }
        for (row_index, by_run) in cells.iter_mut().enumerate() {
            let cell = &mut by_run[run_index];
            if cell.state != "candidate" {
                continue;
            }
            let member = cell.alternatives[0];
            let trace = member.get(runs);
            if cell.alternatives.len() == 1
                && claim_counts[&member.trace] == 1
                && !trace.primary
                && !trace.contested
            {
                cell.state = "recovered";
                cell.reason = "targeted_ms1";
                cell.member = Some(member);
            } else {
                cell.state = "ambiguous";
                cell.reason = "competing_traces";
                conflicts.push(Conflict {
                    reason: "competing_recovery",
                    members: rows[row_index]
                        .members
                        .iter()
                        .chain(&cell.alternatives)
                        .copied()
                        .collect(),
                    edges: Vec::new(),
                });
            }
        }
        raw_maxima(inputs, run_index, rows, cells)
            .with_context(|| format!("searching native MS1 in {}", run.id))?;
        file_completed();
    }
    for by_run in cells {
        let recovered: Vec<_> = by_run
            .iter()
            .filter(|cell| cell.state == "recovered")
            .filter_map(|cell| cell.member)
            .collect();
        for &member in &recovered {
            if recovered
                .iter()
                .any(|&other| other != member && !matches(member, other, runs, axis, settings))
            {
                let cell = &mut by_run[member.run];
                cell.state = "ambiguous";
                cell.reason = "incompatible_recoveries";
                cell.member = None;
                cell.alternatives.clone_from(&recovered);
            }
        }
    }
    Ok(())
}
