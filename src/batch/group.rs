use super::{
    evidence::{Run, Trace},
    input::Manifest,
};
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash, Serialize)]
pub(super) struct Member {
    pub run: usize,
    pub trace: usize,
}
impl Member {
    pub fn get(self, runs: &[Run]) -> &Trace {
        &runs[self.run].traces[self.trace]
    }
    pub fn times(self, runs: &[Run]) -> [f64; 3] {
        runs[self.run].times(self.get(runs))
    }
}
pub(super) fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    if values.len() % 2 == 1 {
        values[middle]
    } else {
        values[middle - 1] * 0.5 + values[middle] * 0.5
    }
}
pub(super) fn same_charge(first: &Trace, second: &Trace) -> bool {
    first
        .charge
        .zip(second.charge)
        .is_none_or(|(left, right)| left == right)
}
fn root(parents: &mut [usize], mut index: usize) -> usize {
    while parents[index] != index {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    index
}
/// Partitions candidate links without equating graph connectivity with correspondence.
pub(super) fn components(
    mut members: Vec<Member>,
    runs: &[Run],
    settings: &Manifest,
    compatible: impl Fn(Member, Member) -> bool,
) -> Vec<Vec<Member>> {
    members.sort_by(|first, second| {
        first
            .get(runs)
            .mass
            .total_cmp(&second.get(runs).mass)
            .then(first.cmp(second))
    });
    let mut parents: Vec<_> = (0..members.len()).collect();
    for (index, &first) in members.iter().enumerate() {
        for (next, &second) in members.iter().enumerate().skip(index + 1) {
            if !settings.same_mass(first.get(runs).mass, second.get(runs).mass) {
                break;
            }
            if compatible(first, second) {
                let left = root(&mut parents, index);
                let right = root(&mut parents, next);
                parents[right] = left;
            }
        }
    }
    let mut groups = BTreeMap::<usize, Vec<Member>>::new();
    for (index, member) in members.into_iter().enumerate() {
        groups
            .entry(root(&mut parents, index))
            .or_default()
            .push(member);
    }
    groups.into_values().collect()
}
pub(super) fn primary(runs: &[Run]) -> impl Iterator<Item = Member> + '_ {
    runs.iter().enumerate().flat_map(|(run, data)| {
        data.traces
            .iter()
            .enumerate()
            .filter(|(_, trace)| trace.primary)
            .map(move |(trace, _)| Member { run, trace })
    })
}
