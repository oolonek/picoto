use super::{
    evidence::Run,
    group::{self, Member},
    input::{Manifest, Role},
};
use anyhow::Result;
use serde::Serialize;
use std::{cmp::Ordering, collections::HashSet};

type Bounds = [f64; 2];
#[derive(Debug, Serialize)]
pub(super) struct Marker {
    pub mass: f64,
    pub fit: bool,
    pub members: Vec<Option<Member>>,
}
#[derive(Debug, Serialize)]
pub(super) struct Exclusion {
    pub reason: &'static str,
    pub members: Vec<Member>,
}

struct Family {
    mass: f64,
    members: Vec<Member>,
    widest_duration: f64,
    cross_role_tier: usize,
}

impl Family {
    fn mass_order(&self, other: &Self) -> Ordering {
        self.mass
            .total_cmp(&other.mass)
            .then_with(|| self.members.cmp(&other.members))
    }
}

/// Selects disjoint native events, then assigns fit and check roles before any clock is tested.
fn freeze_markers(
    mut families: Vec<Family>,
    runs: &[Run],
    excluded: &mut Vec<Exclusion>,
) -> Vec<Marker> {
    families.sort_unstable_by(|first, second| {
        second
            .cross_role_tier
            .cmp(&first.cross_role_tier)
            .then_with(|| first.widest_duration.total_cmp(&second.widest_duration))
            .then_with(|| second.members.len().cmp(&first.members.len()))
            .then_with(|| first.mass_order(second))
    });
    let mut occupied = vec![Vec::<Bounds>::new(); runs.len()];
    let mut placements = Vec::new();
    families.retain_mut(|family| {
        placements.clear();
        for member in &family.members {
            let [start, _, end] = member.times(runs);
            let intervals = &occupied[member.run];
            let position = intervals.partition_point(|interval| interval[1] < start);
            if intervals.get(position).is_some_and(|next| next[0] <= end) {
                excluded.push(Exclusion {
                    reason: "shared_elution_event",
                    members: std::mem::take(&mut family.members),
                });
                return false;
            }
            placements.push((member.run, position, [start, end]));
        }
        for &(run, position, bounds) in &placements {
            occupied[run].insert(position, bounds);
        }
        true
    });
    families.sort_unstable_by(Family::mass_order);
    families
        .into_iter()
        .enumerate()
        .map(|(index, family)| {
            let mut members = vec![None; runs.len()];
            for member in family.members {
                members[member.run] = Some(member);
            }
            Marker {
                mass: family.mass,
                fit: index.is_multiple_of(2),
                members,
            }
        })
        .collect()
}

/// Brackets independent checks in a complete common order only when no mass-ordered check is internal.
fn bracket_unchecked_panel(markers: &mut [Marker], runs: &[Run]) {
    if markers.len() < 3 {
        return;
    }
    let nonblank = || {
        runs.iter()
            .enumerate()
            .filter_map(|(index, run)| (run.role != Role::Blank).then_some(index))
    };
    let Some(first_run) = nonblank().next() else {
        return;
    };
    let apex =
        |marker: &Marker, run: usize| marker.members[run].map(|member| member.times(runs)[1]);
    let mut lower = f64::INFINITY;
    let mut upper = f64::NEG_INFINITY;
    for marker in markers.iter().filter(|marker| marker.fit) {
        let Some(time) = apex(marker, first_run) else {
            return;
        };
        lower = lower.min(time);
        upper = upper.max(time);
    }
    if markers
        .iter()
        .filter(|marker| !marker.fit)
        .any(|marker| apex(marker, first_run).is_none_or(|time| lower < time && time < upper))
    {
        return;
    }
    let mut order: Vec<_> = markers
        .iter()
        .enumerate()
        .map(|(index, marker)| {
            (
                apex(marker, first_run).expect("complete marker panel"),
                index,
            )
        })
        .collect();
    order.sort_unstable_by(|first, second| first.0.total_cmp(&second.0));
    for run in nonblank() {
        let mut previous = f64::NEG_INFINITY;
        for &(_, index) in &order {
            let Some(time) = apex(&markers[index], run) else {
                return;
            };
            if time <= previous {
                return;
            }
            previous = time;
        }
    }
    let last = order.len() - 1;
    for (position, (_, index)) in order.into_iter().enumerate() {
        markers[index].fit =
            position == last || (position.is_multiple_of(2) && last - position >= 2);
    }
}

fn markers(runs: &[Run], settings: &Manifest) -> (Vec<Marker>, Vec<Exclusion>) {
    let seeds = group::primary(runs)
        .filter(|member| runs[member.run].role != Role::Blank)
        .collect();
    let groups = group::components(seeds, runs, settings, |first, second| {
        group::same_charge(first.get(runs), second.get(runs))
    });
    let mut excluded = Vec::new();
    let mut candidates = Vec::new();
    for members in groups {
        let mut occupied = HashSet::new();
        let reason = if members.len() < 2 {
            Some("not_shared")
        } else if members.iter().any(|member| {
            !occupied.insert(member.run) || member.get(runs).contested || member.get(runs).lapse
        }) {
            Some("nonunique_or_interrupted")
        } else if members.iter().enumerate().any(|(index, first)| {
            members[index + 1..].iter().any(|second| {
                !settings.same_mass(first.get(runs).mass, second.get(runs).mass)
                    || !group::same_charge(first.get(runs), second.get(runs))
            })
        }) {
            Some("mass_chain_or_charge")
        } else {
            None
        };
        if let Some(reason) = reason {
            excluded.push(Exclusion { reason, members });
            continue;
        }
        let mass = group::median(
            &mut members
                .iter()
                .map(|member| member.get(runs).mass)
                .collect::<Vec<_>>(),
        );
        let widest_duration = members
            .iter()
            .map(|member| {
                let [start, _, end] = member.times(runs);
                end - start
            })
            .fold(0.0_f64, f64::max);
        let repeated = |role| {
            members
                .iter()
                .filter(|member| runs[member.run].role == role)
                .take(2)
                .count()
        };
        let cross_role_tier = repeated(Role::Sample).min(repeated(Role::QualityControl));
        candidates.push(Family {
            mass,
            members,
            widest_duration,
            cross_role_tier,
        });
    }
    let mut markers = freeze_markers(candidates, runs, &mut excluded);
    bracket_unchecked_panel(&mut markers, runs);
    for (index, run) in runs
        .iter()
        .enumerate()
        .filter(|(_, run)| run.role == Role::Blank)
    {
        let mut matches = vec![Vec::new(); markers.len()];
        for (trace_index, trace) in run
            .traces
            .iter()
            .enumerate()
            .filter(|(_, trace)| trace.primary && !trace.contested && !trace.lapse)
        {
            let mut eligible = markers.iter().enumerate().filter(|(_, marker)| {
                marker.members.iter().flatten().all(|member| {
                    settings.same_mass(trace.mass, member.get(runs).mass)
                        && group::same_charge(trace, member.get(runs))
                })
            });
            if let Some((marker_index, _)) = eligible.next()
                && eligible.next().is_none()
            {
                matches[marker_index].push(Member {
                    run: index,
                    trace: trace_index,
                });
            }
        }
        for (marker, entries) in markers.iter_mut().zip(matches) {
            if entries.len() == 1 {
                marker.members[index] = Some(entries[0]);
            }
        }
    }
    (markers, excluded)
}

#[derive(Clone, Copy, Debug, Serialize)]
pub(super) struct Segment {
    pub raw: Bounds,
    pub reference: Bounds,
}
#[derive(Debug, Default, Serialize)]
pub(super) struct Map {
    pub segments: Vec<Segment>,
    pub checks: Vec<Check>,
    pub rejected: Vec<(Bounds, &'static str)>,
}
#[derive(Debug, Serialize)]
pub(super) struct Check {
    marker: usize,
    raw: f64,
    reference: f64,
    prediction: f64,
    residual: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    role: Option<&'static str>,
}
fn interpolate(time: f64, from: Bounds, to: Bounds) -> f64 {
    if time == from[0] {
        return to[0];
    }
    if time == from[1] {
        return to[1];
    }
    to[0] + (time - from[0]) / (from[1] - from[0]) * (to[1] - to[0])
}
impl Map {
    fn restrict_reference(&mut self, support: &[Bounds]) {
        let mut kept = Vec::new();
        for segment in self.segments.drain(..) {
            let native = |time| interpolate(time, segment.reference, segment.raw);
            let mut through = segment.reference[0];
            for bounds in support
                .iter()
                .skip_while(|bounds| bounds[1] <= segment.reference[0])
                .take_while(|bounds| bounds[0] < segment.reference[1])
            {
                let lower = segment.reference[0].max(bounds[0]);
                let upper = segment.reference[1].min(bounds[1]);
                if through < lower {
                    self.rejected.push((
                        [native(through), native(lower)],
                        "reference_without_peer_support",
                    ));
                }
                kept.push(Segment {
                    raw: [native(lower), native(upper)],
                    reference: [lower, upper],
                });
                through = upper;
            }
            if through < segment.reference[1] {
                self.rejected.push((
                    [native(through), segment.raw[1]],
                    "reference_without_peer_support",
                ));
            }
        }
        self.segments = kept;
    }
    pub fn forward(&self, seconds: f64) -> Option<f64> {
        let start = self
            .segments
            .partition_point(|segment| segment.raw[1] < seconds);
        self.segments
            .get(start)
            .filter(|segment| segment.raw[0] <= seconds)
            .map(|segment| interpolate(seconds, segment.raw, segment.reference))
    }
    pub fn supports_raw(&self, range: Bounds) -> bool {
        let mut through = range[0];
        let start = self
            .segments
            .partition_point(|segment| segment.raw[1] < through);
        for segment in &self.segments[start..] {
            if segment.raw[0] > through {
                return false;
            }
            through = segment.raw[1];
            if through >= range[1] {
                return true;
            }
        }
        false
    }
    pub fn inverse_interval(&self, bounds: Bounds) -> Option<Bounds> {
        let start = self
            .segments
            .partition_point(|segment| segment.reference[1] < bounds[0]);
        let first = self.segments.get(start)?;
        if first.reference[0] > bounds[0] {
            return None;
        }
        let lower = interpolate(bounds[0], first.reference, first.raw);
        let mut end = first.reference[0];
        for segment in &self.segments[start..] {
            if segment.reference[0] > end {
                return None;
            }
            if segment.reference[1] >= bounds[1] {
                return Some([
                    lower,
                    interpolate(bounds[1], segment.reference, segment.raw),
                ]);
            }
            end = segment.reference[1];
        }
        None
    }
}
fn union(mut ranges: Vec<Bounds>) -> Vec<Bounds> {
    ranges.sort_by(|first, second| first[0].total_cmp(&second[0]));
    let mut result = Vec::<Bounds>::new();
    for range in ranges {
        if let Some(last) = result.last_mut()
            && range[0] <= last[1]
        {
            last[1] = last[1].max(range[1]);
        } else {
            result.push(range);
        }
    }
    result
}
fn touches(points: &[f64], bounds: Bounds) -> bool {
    points
        .get(points.partition_point(|time| *time < bounds[0]))
        .is_some_and(|time| *time <= bounds[1])
}

/// Reserves disjoint middle knots using only geometry, before computing a single validation residual.
fn reserve_sparse_knots(
    fits: &mut Vec<(f64, f64, usize)>,
    checks: &mut Vec<(usize, f64, f64)>,
    settings: &Manifest,
    disputed_raw: &[f64],
    disputed_reference: &[f64],
) {
    let mut reserved = Vec::new();
    let mut start = 0;
    while let Some(triple) = fits.get(start..start + 3) {
        let raw = [triple[0].0, triple[2].0];
        let reference = [triple[0].1, triple[2].1];
        let eligible = triple
            .windows(2)
            .all(|pair| pair[0].0 < pair[1].0 && pair[0].1 < pair[1].1)
            && triple.iter().all(|&(source, target, _)| {
                (source - target).abs() <= settings.max_anchor_shift_seconds
            })
            && (raw[1] - raw[0]).max(reference[1] - reference[0])
                <= settings.max_interpolation_span_seconds
            && !touches(disputed_raw, raw)
            && !touches(disputed_reference, reference)
            && !checks.iter().any(|&(_, source, target)| {
                (raw[0]..=raw[1]).contains(&source)
                    || (reference[0]..=reference[1]).contains(&target)
            });
        if eligible {
            reserved.push(start + 1);
            start += 2;
        } else {
            start += 1;
        }
    }
    if reserved.is_empty() {
        return;
    }
    let mut reserved = reserved.into_iter().peekable();
    let mut position = 0;
    fits.retain(|&(source, target, marker)| {
        let reserve = reserved.next_if_eq(&position).is_some();
        position += 1;
        if reserve {
            checks.push((marker, source, target));
        }
        !reserve
    });
}

fn direct(
    runs: &[Run],
    markers: &[Marker],
    reference: usize,
    run: usize,
    settings: &Manifest,
) -> Map {
    let mut fits = Vec::new();
    let mut checks = Vec::new();
    let mut map = Map::default();
    for (index, marker) in markers.iter().enumerate() {
        if let Some((source, target)) = marker.members[run].zip(marker.members[reference]) {
            let raw = source.times(runs)[1];
            let aligned = target.times(runs)[1];
            if marker.fit {
                fits.push((raw, aligned, index));
            } else {
                checks.push((index, raw, aligned));
            }
        }
    }
    fits.sort_by(|first, second| first.0.total_cmp(&second.0));
    if fits.len() < 2 {
        map.rejected.push(([0.0, 0.0], "insufficient_fit_pairs"));
        return map;
    }
    let displaced = |&(source, target, _): &(f64, f64, usize)| {
        (source - target).abs() > settings.max_anchor_shift_seconds
    };
    let ordered =
        |left: &(f64, f64, usize), right: &(f64, f64, usize)| left.0 < right.0 && left.1 < right.1;
    let mut disputed_raw = Vec::new();
    let mut disputed_reference = Vec::new();
    if fits.windows(2).any(|pair| !ordered(&pair[0], &pair[1])) {
        let bounds = [fits[0].0, fits.last().unwrap().0];
        let mut previous = None;
        let mut retained = 0;
        for fit in &fits {
            if displaced(fit) {
                disputed_raw.push(fit.0);
                disputed_reference.push(fit.1);
            } else {
                if previous.is_some_and(|last| !ordered(last, fit)) {
                    map.rejected.push((bounds, "nonmonotone"));
                    return map;
                }
                previous = Some(fit);
                retained += 1;
            }
        }
        if retained < 2 {
            map.rejected.push((bounds, "insufficient_undisplaced_fits"));
            return map;
        }
        disputed_reference.sort_unstable_by(f64::total_cmp);
    }
    reserve_sparse_knots(
        &mut fits,
        &mut checks,
        settings,
        &disputed_raw,
        &disputed_reference,
    );
    for pair in fits.windows(2) {
        let raw = [pair[0].0, pair[1].0];
        let reference = [pair[0].1, pair[1].1];
        if pair.iter().any(displaced) {
            map.rejected.push((raw, "anchor_shift"));
            continue;
        }
        if touches(&disputed_raw, raw) || touches(&disputed_reference, reference) {
            map.rejected.push((raw, "displaced_anchor_region"));
            continue;
        }
        if (raw[1] - raw[0]).max(reference[1] - reference[0])
            > settings.max_interpolation_span_seconds
        {
            map.rejected.push((raw, "interpolation_span"));
            continue;
        }
        let mut count = 0;
        let mut passed = true;
        for &(marker, time, target) in &checks {
            let inside = raw[0] < time && time < raw[1];
            let reference_inside = reference[0] < target && target < reference[1];
            if inside || reference_inside {
                count += 1;
                let prediction = interpolate(time, raw, reference);
                let residual = prediction - target;
                passed &= inside
                    && reference_inside
                    && (time - target).abs() <= settings.max_anchor_shift_seconds
                    && residual.abs() <= settings.max_check_residual_seconds;
                map.checks.push(Check {
                    marker,
                    raw: time,
                    reference: target,
                    prediction,
                    residual,
                    role: markers[marker].fit.then_some("reserved_for_this_map"),
                });
            }
        }
        if count > 0 && passed {
            map.segments.push(Segment { raw, reference });
        } else {
            map.rejected.push((
                raw,
                if count == 0 {
                    "no_internal_check"
                } else {
                    "failed_check"
                },
            ));
        }
    }
    map
}
#[derive(Debug, Serialize)]
pub(super) struct Candidate {
    pub reference: usize,
    pub maps: Vec<Map>,
    pub windows: Vec<Vec<Bounds>>,
    pub supported_runs: usize,
    pub duration: f64,
}
#[derive(Debug, Serialize)]
pub(super) struct Calibration {
    pub selection_rule: &'static str,
    pub selected: usize,
    pub candidates: Vec<Candidate>,
    pub markers: Vec<Marker>,
    pub excluded: Vec<Exclusion>,
}
impl Calibration {
    pub fn clock(&self) -> &Candidate {
        &self.candidates[self.selected]
    }
}

#[derive(Clone, Copy)]
pub(super) enum TimeAxis<'a> {
    Native,
    Calibrated(&'a Candidate),
}

impl<'a> From<Option<&'a Calibration>> for TimeAxis<'a> {
    fn from(calibration: Option<&'a Calibration>) -> Self {
        calibration.map_or(Self::Native, |value| Self::Calibrated(value.clock()))
    }
}

impl TimeAxis<'_> {
    pub fn forward(self, run: usize, seconds: f64) -> Option<f64> {
        match self {
            Self::Native => Some(seconds),
            Self::Calibrated(clock) => clock.maps[run].forward(seconds),
        }
    }

    pub fn inverse_interval(self, run: usize, interval: Bounds) -> Option<Bounds> {
        match self {
            Self::Native => (interval[0] <= interval[1]).then_some(interval),
            Self::Calibrated(clock) => clock.maps[run].inverse_interval(interval),
        }
    }

    pub fn supports_raw(self, run: usize, interval: Bounds) -> bool {
        match self {
            Self::Native => true,
            Self::Calibrated(clock) => clock.maps[run].supports_raw(interval),
        }
    }
}
fn dominates(first: &Candidate, other: &Candidate, comparison: &[usize]) -> bool {
    comparison.iter().all(|&run| {
        other.windows[run].iter().all(|previous| {
            first.windows[run]
                .iter()
                .any(|next| next[0] <= previous[0] && next[1] >= previous[1])
        })
    }) && comparison
        .iter()
        .any(|&run| first.windows[run] != other.windows[run])
}
pub(super) fn select(runs: &[Run], settings: &Manifest) -> Result<Calibration> {
    let (markers, excluded) = markers(runs, settings);
    let tier = if runs.iter().any(|run| run.role == Role::Sample) {
        Role::Sample
    } else {
        Role::QualityControl
    };
    let comparison: Vec<_> = (0..runs.len())
        .filter(|&index| runs[index].role == tier)
        .collect();
    let mut candidates = Vec::new();
    for reference in (0..runs.len()).filter(|&index| runs[index].role != Role::Blank) {
        let mut maps: Vec<_> = (0..runs.len())
            .map(|run| {
                if run == reference {
                    Map::default()
                } else {
                    direct(runs, &markers, reference, run, settings)
                }
            })
            .collect();
        let own = union(
            maps.iter()
                .enumerate()
                .filter(|(index, _)| *index != reference && runs[*index].role != Role::Blank)
                .flat_map(|(_, map)| map.segments.iter().map(|segment| segment.reference))
                .collect(),
        );
        for (index, map) in maps.iter_mut().enumerate() {
            if runs[index].role == Role::Blank {
                map.restrict_reference(&own);
            }
        }
        maps[reference].segments = own
            .into_iter()
            .map(|bounds| Segment {
                raw: bounds,
                reference: bounds,
            })
            .collect();
        let windows: Vec<_> = maps
            .iter()
            .map(|map| union(map.segments.iter().map(|segment| segment.raw).collect()))
            .collect();
        let supported_runs = comparison
            .iter()
            .filter(|&&index| !windows[index].is_empty())
            .count();
        let duration = comparison
            .iter()
            .flat_map(|&index| &windows[index])
            .map(|range| range[1] - range[0])
            .sum();
        candidates.push(Candidate {
            reference,
            maps,
            windows,
            supported_runs,
            duration,
        });
    }
    let rank = |first: &usize, second: &usize| {
        let first = &candidates[*first];
        let second = &candidates[*second];
        first
            .supported_runs
            .cmp(&second.supported_runs)
            .then_with(|| first.duration.total_cmp(&second.duration))
            .then_with(|| second.reference.cmp(&first.reference))
    };
    let viable = |index: &usize| {
        candidates[*index].supported_runs > 0
            && !candidates[*index].windows[candidates[*index].reference].is_empty()
    };
    let sample = (0..candidates.len())
        .filter(viable)
        .filter(|&index| runs[candidates[index].reference].role == Role::Sample)
        .max_by(rank);
    let quality = (0..candidates.len())
        .filter(viable)
        .filter(|&index| {
            runs[candidates[index].reference].role == Role::QualityControl
                && sample.is_none_or(|primary| {
                    dominates(&candidates[index], &candidates[primary], &comparison)
                })
        })
        .max_by(rank);
    let selected = quality.or(sample).ok_or_else(|| {
        let attempts: Vec<_> = candidates
            .iter()
            .map(|candidate| {
                let reasons: std::collections::BTreeSet<_> = candidate
                    .maps
                    .iter()
                    .flat_map(|map| map.rejected.iter().map(|(_, reason)| *reason))
                    .collect();
                format!("{} {:?}", runs[candidate.reference].id, reasons)
            })
            .collect();
        anyhow::anyhow!("no_valid_reference: {}", attempts.join(", "))
    })?;
    Ok(Calibration {
        selection_rule: "shared_role_priority_then_shortest_max_native_duration_v1",
        selected,
        candidates,
        markers,
        excluded,
    })
}
