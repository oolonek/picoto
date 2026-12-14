use crate::adduct_shape::{self, Coverage, Profile};
use anyhow::Result;
use std::{collections::HashMap, io::Write};

pub(crate) type Forms = [(&'static str, f64); 4];
pub(crate) const POSITIVE: Forms = [
    ("[M+H]+", 1.007276467),
    ("[M+NH4]+", 18.033825553),
    ("[M+Na]+", 22.989220702),
    ("[M+K]+", 38.963157906),
];
pub(crate) const NEGATIVE: Forms = [
    ("[M-H]-", -1.007276467),
    ("[M+Cl]-", 34.969401262),
    ("[M+HCOO]-", 44.998202851),
    ("[M+CH3COO]-", 59.013852915),
];

const MASS_PPM: f64 = 5.0;
const MASS_FLOOR_DA: f64 = 0.002;
const MAX_APEX_SECONDS: f64 = 2.0;
const MIN_SHAPE_R: f64 = 0.85;

/// One MS1 trace of an injection that may be one ion of a pair.
pub(crate) struct Ion {
    pub mz: f64,
    pub apex_seconds: f64,
    pub height: f64,
    pub profile: Profile,
    /// Zero-based index of the accepted feature built from this trace.
    pub feature: Option<usize>,
    pub multiply_charged: bool,
}

#[derive(Clone, Copy, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Verdict {
    Supports,
    Ambiguous,
    ShapeConflict,
    InsufficientProfile,
}

/// A pair seen from one of its accepted features.
pub(crate) struct Evidence {
    feature: usize,
    form: &'static str,
    partner_feature: Option<usize>,
    partner_mz: f64,
    partner_apex_seconds: f64,
    partner_height: f64,
    partner_form: &'static str,
    neutral_mass: f64,
    neutral_delta: f64,
    apex_delta: f64,
    shared_scans: usize,
    pearson: Option<f64>,
    verdict: Verdict,
}

struct Pair {
    ions: [usize; 2],
    forms: [usize; 2],
    shared_scans: usize,
    pearson: Option<f64>,
    verdict: Verdict,
}

fn tolerance(neutral: f64) -> f64 {
    MASS_FLOOR_DA.max(neutral * MASS_PPM * 1e-6)
}

/// Pairs every two ions whose masses fit two different forms of one neutral and whose apices
/// fall within `MAX_APEX_SECONDS`, then compares their shared-scan shapes.
fn pairs(ions: &[Ion], forms: &Forms) -> Vec<Pair> {
    let mut ordered: Vec<_> = (0..ions.len()).collect();
    ordered.sort_by(|&first, &second| ions[first].mz.total_cmp(&ions[second].mz));
    let mut pairs = Vec::new();
    for &first in &ordered {
        if ions[first].multiply_charged {
            continue;
        }
        for (lower, &(_, lower_shift)) in forms.iter().enumerate() {
            let neutral = ions[first].mz - lower_shift;
            if neutral <= 0.0 {
                continue;
            }
            let tolerance = tolerance(neutral);
            for (upper, &(_, upper_shift)) in forms.iter().enumerate().skip(lower + 1) {
                let target = neutral + upper_shift;
                let start = ordered.partition_point(|&index| ions[index].mz < target - tolerance);
                for &second in &ordered[start..] {
                    if ions[second].mz > target + tolerance {
                        break;
                    }
                    if ions[second].mz <= ions[first].mz
                        || ions[second].multiply_charged
                        || (ions[first].apex_seconds - ions[second].apex_seconds).abs()
                            > MAX_APEX_SECONDS
                    {
                        continue;
                    }
                    let shape = adduct_shape::compare(
                        &ions[first].profile,
                        &ions[second].profile,
                        [ions[first].height, ions[second].height],
                        Coverage::SharedCore,
                    );
                    pairs.push(Pair {
                        ions: [first, second],
                        forms: [lower, upper],
                        shared_scans: shape.shared,
                        pearson: shape.pearson,
                        verdict: match shape.pearson {
                            Some(pearson) if pearson >= MIN_SHAPE_R => Verdict::Supports,
                            Some(_) => Verdict::ShapeConflict,
                            None => Verdict::InsufficientProfile,
                        },
                    });
                }
            }
        }
    }
    pairs
}

/// Labels each accepted feature that has a supporting partner and no competing claim at either
/// end of that pair. Returns one evidence record per tested pair and accepted endpoint.
pub(crate) fn assign(
    ions: &[Ion],
    forms: &Forms,
    labels: &mut [Option<&'static str>],
) -> Vec<Evidence> {
    let mut pairs = pairs(ions, forms);
    let mut claims = HashMap::<usize, (usize, HashMap<usize, usize>)>::new();
    let mut competing = vec![false; ions.len()];
    for pair in pairs
        .iter()
        .filter(|pair| pair.verdict == Verdict::Supports)
    {
        for side in 0..2 {
            let (form, partners) = claims
                .entry(pair.ions[side])
                .or_insert_with(|| (pair.forms[side], HashMap::new()));
            if *form != pair.forms[side]
                || partners
                    .insert(pair.forms[1 - side], pair.ions[1 - side])
                    .is_some_and(|other| other != pair.ions[1 - side])
            {
                competing[pair.ions[side]] = true;
            }
        }
    }
    let mut evidence = Vec::new();
    for pair in &mut pairs {
        if pair.verdict == Verdict::Supports && pair.ions.iter().any(|&ion| competing[ion]) {
            pair.verdict = Verdict::Ambiguous;
        }
        for side in 0..2 {
            let [own, other] = [pair.ions[side], pair.ions[1 - side]];
            let Some(feature) = ions[own].feature else {
                continue;
            };
            let form = forms[pair.forms[side]];
            let partner_form = forms[pair.forms[1 - side]];
            if pair.verdict == Verdict::Supports {
                labels[feature] = Some(form.0);
            }
            let neutral_mass = ions[own].mz - form.1;
            evidence.push(Evidence {
                feature,
                form: form.0,
                partner_feature: ions[other].feature,
                partner_mz: ions[other].mz,
                partner_apex_seconds: ions[other].apex_seconds,
                partner_height: ions[other].height,
                partner_form: partner_form.0,
                neutral_mass,
                neutral_delta: ions[other].mz - partner_form.1 - neutral_mass,
                apex_delta: (ions[own].apex_seconds - ions[other].apex_seconds).abs(),
                shared_scans: pair.shared_scans,
                pearson: pair.pearson,
                verdict: pair.verdict,
            });
        }
    }
    evidence.sort_by(|first, second| {
        first
            .feature
            .cmp(&second.feature)
            .then(first.partner_mz.total_cmp(&second.partner_mz))
            .then(first.form.cmp(second.form))
    });
    evidence
}

/// Writes the pair evidence as a tab-separated table with one-based feature IDs.
pub(crate) fn write(out: &mut dyn Write, evidence: &[Evidence]) -> Result<()> {
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .terminator(csv::Terminator::Any(b'\n'))
        .has_headers(false)
        .from_writer(out);
    writer.write_record([
        "feature_id",
        "form",
        "partner_feature_id",
        "partner_mz",
        "partner_rt_seconds",
        "partner_height",
        "partner_form",
        "neutral_mass_da",
        "neutral_delta_da",
        "apex_delta_seconds",
        "shared_scans",
        "pearson_r",
        "evidence",
    ])?;
    for record in evidence {
        writer.serialize((
            record.feature + 1,
            record.form,
            record.partner_feature.map(|index| index + 1),
            record.partner_mz,
            record.partner_apex_seconds,
            record.partner_height,
            record.partner_form,
            record.neutral_mass,
            record.neutral_delta,
            record.apex_delta,
            record.shared_scans,
            record.pearson,
            record.verdict,
        ))?;
    }
    writer.flush()?;
    Ok(())
}
