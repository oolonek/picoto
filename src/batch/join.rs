use super::{evidence::Run, group::Member, input::Manifest};
use serde::Serialize;
use std::cmp::Reverse;

pub(super) const MASS_WEIGHT: f64 = 3.0;
pub(super) const TIME_WEIGHT: f64 = 1.0;

#[derive(Debug, Serialize)]
pub(super) struct Competition {
    pub round: usize,
    pub seed: Member,
    pub candidate: Member,
    pub score: f64,
    pub selected: bool,
}

struct Peak {
    member: Member,
    mass: f64,
    seconds: f64,
}

#[derive(Clone, Copy)]
struct Window {
    lower: f64,
    upper: f64,
}

impl Window {
    fn new(center: f64, radius: f64) -> Self {
        Self {
            lower: center - radius,
            upper: center + radius,
        }
    }

    fn score(self, value: f64) -> f64 {
        let radius = (self.upper - self.lower) * 0.5;
        if radius == 0.0 {
            return 1.0;
        }
        let center = self.lower + radius;
        (1.0 - (center - value).abs() / radius).max(0.0)
    }
}

#[derive(Clone, Copy, Default)]
struct Slot {
    options: usize,
    taken: bool,
}

struct Pair {
    seed: usize,
    candidate: usize,
    score: f64,
}

/// Assigns one injection to immutable seeds. Other injections have independent slots on those seeds.
fn join_injection(
    seeds: &[Peak],
    candidates: &mut Vec<Peak>,
    settings: &Manifest,
    rows: &mut [Vec<Member>],
    round: usize,
    competition: &mut Vec<Competition>,
) {
    let mut seed_slots = vec![Slot::default(); seeds.len()];
    let mut candidate_slots = vec![Slot::default(); candidates.len()];
    let mut pairs = Vec::new();
    for (candidate_index, candidate) in candidates.iter().enumerate() {
        let tolerance = settings
            .match_floor_da
            .max(candidate.mass / 1_000_000.0 * settings.match_ppm);
        let mass = Window::new(candidate.mass, tolerance);
        let time = Window::new(candidate.seconds, settings.match_rt_seconds);
        let first = seeds.partition_point(|seed| seed.mass < mass.lower);
        for (offset, seed) in seeds[first..]
            .iter()
            .take_while(|seed| seed.mass <= mass.upper)
            .enumerate()
        {
            if seed.seconds < time.lower || seed.seconds > time.upper {
                continue;
            }
            let seed_index = first + offset;
            let score = (MASS_WEIGHT * mass.score(seed.mass)
                + TIME_WEIGHT * time.score(seed.seconds))
                / (MASS_WEIGHT + TIME_WEIGHT);
            seed_slots[seed_index].options += 1;
            candidate_slots[candidate_index].options += 1;
            pairs.push(Pair {
                seed: seed_index,
                candidate: candidate_index,
                score,
            });
        }
    }
    pairs.sort_unstable_by(|first, second| {
        second
            .score
            .total_cmp(&first.score)
            .then_with(|| seeds[first.seed].member.cmp(&seeds[second.seed].member))
            .then_with(|| {
                candidates[first.candidate]
                    .member
                    .cmp(&candidates[second.candidate].member)
            })
    });
    for pair in pairs {
        let seed = &mut seed_slots[pair.seed];
        let candidate = &mut candidate_slots[pair.candidate];
        let member = candidates[pair.candidate].member;
        let selected = !seed.taken && !candidate.taken;
        if selected {
            seed.taken = true;
            candidate.taken = true;
            rows[pair.seed].push(member);
        }
        if seed.options > 1 || candidate.options > 1 {
            competition.push(Competition {
                round,
                seed: seeds[pair.seed].member,
                candidate: member,
                score: pair.score,
                selected,
            });
        }
    }
    let mut slots = candidate_slots.into_iter();
    candidates.retain(|_| !slots.next().expect("one slot per candidate").taken);
}

/// Groups eligible native peaks using the largest remaining acquisition and a fixed seed per row.
/// Runs are in acquisition-ID order. Each row begins with its seed, followed by matches in run order.
/// Competing pairs are returned by round, descending score, seed membership and candidate membership.
pub(super) fn groups(
    runs: &[Run],
    settings: &Manifest,
    eligible: impl IntoIterator<Item = Member>,
) -> (Vec<Vec<Member>>, Vec<Competition>) {
    let mut remaining: Vec<Vec<Peak>> = (0..runs.len()).map(|_| Vec::new()).collect();
    for member in eligible {
        remaining[member.run].push(Peak {
            member,
            mass: member.get(runs).mass,
            seconds: member.times(runs)[1],
        });
    }
    for peaks in &mut remaining {
        peaks.sort_unstable_by(|first, second| {
            first
                .mass
                .total_cmp(&second.mass)
                .then(first.member.cmp(&second.member))
        });
    }

    let mut groups = Vec::new();
    let mut competition = Vec::<Competition>::new();
    let mut round = 0;
    while let Some((seed_run, _)) = remaining
        .iter()
        .enumerate()
        .filter(|(_, peaks)| !peaks.is_empty())
        .max_by_key(|(index, peaks)| (peaks.len(), Reverse(*index)))
    {
        round += 1;
        let seeds = std::mem::take(&mut remaining[seed_run]);
        let first_row = groups.len();
        groups.extend(seeds.iter().map(|seed| vec![seed.member]));
        let first_competition = competition.len();
        for candidates in remaining.iter_mut().filter(|peaks| !peaks.is_empty()) {
            join_injection(
                &seeds,
                candidates,
                settings,
                &mut groups[first_row..],
                round,
                &mut competition,
            );
        }
        competition[first_competition..].sort_unstable_by(|first, second| {
            second
                .score
                .total_cmp(&first.score)
                .then(first.seed.cmp(&second.seed))
                .then(first.candidate.cmp(&second.candidate))
        });
    }
    (groups, competition)
}
