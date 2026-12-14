pub(crate) const MIN_SHARED: usize = 5;
pub(crate) const MIN_FLANK: usize = 2;
pub(crate) const MIN_FRACTION: f64 = 0.8;

/// Measured intensities of one trace keyed by zero-based native MS1 scan index, in scan order.
pub(crate) struct Profile {
    pub points: Vec<(usize, f64)>,
    /// Scan index of the apex.
    pub apex: usize,
}

#[derive(Clone, Copy, Eq, PartialEq, clap::ValueEnum, serde::Serialize)]
#[serde(rename_all = "kebab-case")]
pub(crate) enum Coverage {
    WholeTrace,
    SharedCore,
}

#[derive(Clone, Copy)]
pub(crate) struct CoreCounts {
    pub shared: usize,
    pub first: usize,
    pub second: usize,
}

/// Borrows the measured scans between the nearest half-height samples around the native apex.
fn core(profile: &Profile, height: f64) -> Option<&[(usize, f64)]> {
    let apex = profile
        .points
        .binary_search_by_key(&profile.apex, |point| point.0)
        .ok()?;
    let half = height * 0.5;
    let left = profile.points[..apex]
        .iter()
        .rposition(|point| point.1 <= half)?;
    let right = profile.points[apex + 1..]
        .iter()
        .position(|point| point.1 <= half)?;
    Some(&profile.points[left..=apex + 1 + right])
}

fn coverage_counts(first: &Profile, second: &Profile, heights: [f64; 2]) -> Option<CoreCounts> {
    let first = core(first, heights[0])?;
    let second = core(second, heights[1])?;
    let mut left = first.iter().map(|point| point.0).peekable();
    let mut right = second.iter().map(|point| point.0).peekable();
    let mut shared = 0;
    while let (Some(lower), Some(upper)) = (left.peek(), right.peek()) {
        match lower.cmp(upper) {
            std::cmp::Ordering::Less => {
                left.next();
            }
            std::cmp::Ordering::Greater => {
                right.next();
            }
            std::cmp::Ordering::Equal => {
                shared += 1;
                left.next();
                right.next();
            }
        }
    }
    Some(CoreCounts {
        shared,
        first: first.len(),
        second: second.len(),
    })
}

pub(crate) struct Shape {
    pub shared: usize,
    pub fraction: f64,
    pub pearson: Option<f64>,
    pub core: Option<CoreCounts>,
}

/// Compares only observed centroids on the same native MS1 scans, including both peak flanks.
pub(crate) fn compare(
    first: &Profile,
    second: &Profile,
    heights: [f64; 2],
    mode: Coverage,
) -> Shape {
    let mut first_points = first.points.iter().peekable();
    let mut second_points = second.points.iter().peekable();
    let mut shared = 0;
    let mut flanks = [0, 0];
    let mut half_height = [[false; 2]; 2];
    let mut apices = [false; 2];
    let mut means = [0.0; 2];
    let mut variances = [0.0; 2];
    let mut covariance = 0.0;
    while let (Some(&&(left_scan, left)), Some(&&(right_scan, right))) =
        (first_points.peek(), second_points.peek())
    {
        if left_scan < right_scan {
            first_points.next();
            continue;
        }
        if right_scan < left_scan {
            second_points.next();
            continue;
        }
        first_points.next();
        second_points.next();
        shared += 1;
        let values = [left / heights[0], right / heights[1]];
        let residuals = [values[0] - means[0], values[1] - means[1]];
        for index in 0..2 {
            means[index] += residuals[index] / shared as f64;
            variances[index] += residuals[index] * (values[index] - means[index]);
        }
        covariance += residuals[0] * (values[1] - means[1]);
        apices[0] |= left_scan == first.apex;
        apices[1] |= left_scan == second.apex;
        let flank = if left_scan < first.apex.min(second.apex) {
            Some(0)
        } else if left_scan > first.apex.max(second.apex) {
            Some(1)
        } else {
            None
        };
        if let Some(side) = flank {
            flanks[side] += 1;
            for index in 0..2 {
                half_height[side][index] |= values[index] <= 0.5;
            }
        }
    }
    let fraction = shared as f64 / first.points.len().max(second.points.len()) as f64;
    let core = if mode == Coverage::SharedCore && fraction < MIN_FRACTION {
        coverage_counts(first, second, heights)
    } else {
        None
    };
    let usable = shared >= MIN_SHARED
        && (fraction >= MIN_FRACTION
            || core.is_some_and(|counts| {
                counts.shared as f64 / counts.first.max(counts.second) as f64 >= MIN_FRACTION
            }))
        && flanks.iter().all(|&count| count >= MIN_FLANK)
        && apices == [true; 2]
        && half_height == [[true; 2]; 2]
        && variances.iter().all(|&value| value > 0.0);
    Shape {
        shared,
        fraction,
        core,
        pearson: usable
            .then(|| (covariance / (variances[0] * variances[1]).sqrt()).clamp(-1.0, 1.0)),
    }
}
