use std::{
    borrow::Cow,
    collections::{HashMap, HashSet},
    fs::File,
    path::Path,
};

use anyhow::{Context, Result, ensure};
use mzdata::{
    io::{
        DetailLevel,
        mzml::{MzMLParserError, MzMLParserState, MzMLReader},
    },
    meta::{MSDataFileMetadata, SpectrumType},
    prelude::ByteArrayView,
    spectrum::{ArrayType, MultiLayerSpectrum, ScanPolarity, SignalContinuity},
};

use super::{Settings, Trace};

#[path = "ms2_evidence_window.rs"]
mod isolation;

pub(super) struct Accepted<'a> {
    pub(super) native_scan_id: &'a str,
    pub(super) parent_scan_id: &'a str,
    pub(super) parent_centroid_ordinal: usize,
    pub(super) parent_mz: f64,
    pub(super) parent_intensity: f64,
    pub(super) isolation_lower: f64,
    pub(super) isolation_upper: f64,
    pub(super) purity: f64,
    pub(super) selected_mz: f64,
    pub(super) ms2_seconds: f64,
    pub(super) parent_seconds: f64,
    pub(super) product_count: usize,
    pub(super) charge: Option<i32>,
    pub(super) collision_energy: Option<f64>,
    pub(super) half_height_floor: f64,
}

fn optical(scan: &MultiLayerSpectrum) -> bool {
    let arrays = scan.arrays.as_ref();
    if scan.description.ms_level != 0
        || arrays.is_some_and(|arrays| arrays.has_array(&ArrayType::MZArray))
    {
        return false;
    }
    let mut wavelength = arrays.is_some_and(|arrays| arrays.has_array(&ArrayType::WavelengthArray));
    for kind in scan
        .description
        .params
        .iter()
        .filter_map(|param| SpectrumType::from_curie(&param.curie()?))
    {
        if kind.default_main_axis() != ArrayType::WavelengthArray {
            return false;
        }
        wavelength = true;
    }
    wavelength
}

fn stream(path: &Path, mut visit: impl FnMut(MultiLayerSpectrum, f64) -> Result<()>) -> Result<()> {
    let mut reader: MzMLReader<File> = MzMLReader::with_buffer_capacity_and_detail_level(
        File::open(path)?,
        64 * 1024,
        DetailLevel::Lazy,
    );
    ensure!(
        matches!(
            reader.state,
            MzMLParserState::Spectrum | MzMLParserState::SpectrumList
        ),
        "invalid mzML spectrum list"
    );
    let expected = reader.spectrum_count_hint();
    let mut count = 0;
    loop {
        let mut scan = MultiLayerSpectrum::default();
        match reader.read_into(&mut scan) {
            Err(MzMLParserError::EOF) if reader.state == MzMLParserState::EOF => break,
            Err(error) => return Err(error.into()),
            Ok(_) => count += 1,
        }
        let description = &scan.description;
        ensure!(!description.id.is_empty(), "missing native scan ID");
        if optical(&scan) {
            visit(scan, 0.0)?;
            continue;
        }
        ensure!(
            matches!(description.ms_level, 1 | 2)
                && description.signal_continuity == SignalContinuity::Centroid,
            "scan {} requires centroided MS1 or MS2",
            description.id
        );
        let [event] = description.acquisition.scans.as_slice() else {
            anyhow::bail!("scan {} requires one scan event", description.id);
        };
        let seconds = event.start_time * 60.0;
        ensure!(
            seconds.is_finite() && seconds >= 0.0,
            "invalid scan time in {}",
            description.id
        );
        visit(scan, seconds)?;
    }
    ensure!(
        expected.is_none_or(|expected| count == expected),
        "mzML spectrum count mismatch"
    );
    Ok(())
}

struct PeakArrays<'scan> {
    masses: Cow<'scan, [f64]>,
    heights: Cow<'scan, [f64]>,
}

fn peaks(scan: &MultiLayerSpectrum) -> Result<PeakArrays<'_>> {
    let arrays = scan.arrays.as_ref().context("missing peak arrays")?;
    let masses = arrays.mzs()?;
    let heights = arrays
        .get(&ArrayType::IntensityArray)
        .context("missing intensity array")?
        .to_f64()?;
    ensure!(
        masses.len() == heights.len()
            && masses.iter().all(|mass| mass.is_finite() && *mass > 0.0)
            && heights.iter().all(|height| height.is_finite()),
        "invalid peak arrays in {}",
        scan.description.id
    );
    Ok(PeakArrays { masses, heights })
}

#[derive(Clone, Copy)]
struct Point {
    survey: usize,
    seconds: f64,
    height: f64,
}

struct Link {
    trace: usize,
    ordinal: usize,
    floor: f64,
    first: f64,
    apex: f64,
    last: f64,
}

fn lobe(
    trace: &Trace,
    points: &[Point],
    gap: f64,
) -> Option<(std::ops::RangeInclusive<usize>, f64, usize)> {
    if points.is_empty()
        || points.len() != trace.contributors.len()
        || points
            .windows(2)
            .any(|pair| pair[1].survey <= pair[0].survey || pair[1].seconds <= pair[0].seconds)
    {
        return None;
    }
    let apex = trace
        .contributors
        .iter()
        .position(|(name, _)| name == &trace.apex_scan_id)?;
    let last = points.len() - 1;
    if trace.contributors[0].0 != trace.first_scan_id
        || trace.contributors[last].0 != trace.last_scan_id
        || points
            .iter()
            .any(|point| point.height > points[apex].height)
        || [
            (points[0].seconds, trace.first_rt_seconds),
            (points[apex].seconds, trace.raw_rt_seconds),
            (points[last].seconds, trace.last_rt_seconds),
        ]
        .iter()
        .any(|(observed, recorded)| (observed - recorded).abs() > 1e-8)
    {
        return None;
    }
    let baseline = points
        .iter()
        .map(|point| point.height)
        .fold(f64::INFINITY, f64::min);
    let floor = baseline + (points[apex].height - baseline) * 0.5;
    let adjacent = |left: usize| {
        points[left + 1].survey == points[left].survey + 1
            && points[left + 1].seconds - points[left].seconds <= gap
    };
    let mut start = apex;
    while start > 0 && adjacent(start - 1) && points[start - 1].height >= floor {
        start -= 1;
    }
    let mut end = apex;
    while end < last && adjacent(end) && points[end + 1].height >= floor {
        end += 1;
    }
    Some((start..=end, floor, apex))
}

pub(super) fn scan(
    path: &Path,
    settings: &Settings,
    traces: &[Trace],
    reserved: &HashSet<String>,
    mut emit: impl FnMut(&Trace, &Accepted<'_>, &[f64], &[f64]) -> Result<()>,
) -> Result<usize> {
    let polarity = if settings.positive {
        ScanPolarity::Positive
    } else {
        ScanPolarity::Negative
    };
    let mut requested: HashMap<&str, Vec<(usize, usize, usize)>> = HashMap::new();
    for (index, trace) in traces.iter().enumerate() {
        for (position, (name, ordinal)) in trace.contributors.iter().enumerate() {
            requested
                .entry(name)
                .or_default()
                .push((index, position, *ordinal));
        }
    }
    let mut points = vec![Vec::new(); traces.len()];
    let mut ids = HashSet::new();
    let mut survey = 0;
    let mut count = 0;
    stream(path, |scan, seconds| {
        let description = &scan.description;
        ensure!(
            ids.insert(description.id.clone()),
            "duplicate native scan ID {}",
            description.id
        );
        if description.ms_level == 2 {
            count += 1;
        }
        if description.ms_level == 1 {
            survey += 1;
            if description.polarity == polarity
                && seconds > 0.0
                && let Some(uses) = requested.get(description.id.as_str())
            {
                let PeakArrays { heights, .. } = peaks(&scan)?;
                for &(trace, position, ordinal) in uses {
                    if position == points[trace].len()
                        && let Some(&height) = heights.get(ordinal)
                        && height > 0.0
                    {
                        points[trace].push(Point {
                            survey,
                            seconds,
                            height,
                        });
                    }
                }
            }
        }
        Ok(())
    })?;
    drop(ids);
    drop(requested);
    let mut links: HashMap<&str, Vec<Link>> = HashMap::new();
    for (index, (trace, points)) in traces.iter().zip(points).enumerate() {
        if let Some((range, floor, apex)) = lobe(trace, &points, settings.max_scan_gap_seconds) {
            for position in range {
                let (name, ordinal) = &trace.contributors[position];
                links.entry(name).or_default().push(Link {
                    trace: index,
                    ordinal: *ordinal,
                    floor,
                    first: points[0].seconds,
                    apex: points[apex].seconds,
                    last: points[points.len() - 1].seconds,
                });
            }
        }
    }
    if links.is_empty() {
        return Ok(count);
    }
    let windows = isolation::read(path)?;
    let mut parent = None;
    stream(path, |scan, seconds| {
        let description = &scan.description;
        if description.ms_level == 1 {
            parent = if let Some(candidates) = links.get(description.id.as_str()) {
                let PeakArrays { masses, heights } = peaks(&scan)?;
                Some((
                    description.id.clone(),
                    seconds,
                    masses.into_owned(),
                    heights.into_owned(),
                    candidates,
                ))
            } else {
                None
            };
            return Ok(());
        }
        let Some((parent_id, parent_seconds, masses, heights, candidates)) = &parent else {
            return Ok(());
        };
        if description.ms_level != 2
            || description.polarity != polarity
            || seconds == 0.0
            || reserved.contains(&description.id)
            || !(0.0..=settings.max_scan_gap_seconds).contains(&(seconds - parent_seconds))
        {
            return Ok(());
        }
        let [precursor] = description.precursor.as_slice() else {
            return Ok(());
        };
        let [ion] = precursor.ions.as_slice() else {
            return Ok(());
        };
        if precursor.precursor_id.as_deref() != Some(parent_id.as_str()) {
            return Ok(());
        }
        let Some(&(lower, upper, selected)) = windows.get(&description.id) else {
            return Ok(());
        };
        if selected != ion.mz {
            return Ok(());
        }
        let tolerance = (selected * 5e-6).max(0.001);
        let mut total = 0.0;
        let mut matched = None;
        for (ordinal, (&mass, &height)) in masses.iter().zip(heights).enumerate() {
            if height <= 0.0 {
                continue;
            }
            if (lower..=upper).contains(&mass) {
                total += height;
            }
            if (mass - selected).abs() <= tolerance && matched.replace(ordinal).is_some() {
                return Ok(());
            }
        }
        let Some(ordinal) = matched else {
            return Ok(());
        };
        let purity = heights[ordinal] / total;
        if !(lower..=upper).contains(&masses[ordinal]) || purity < 0.9 {
            return Ok(());
        }
        let mut qualifies = candidates.iter().filter(|link| {
            link.ordinal == ordinal
                && (traces[link.trace].mz - selected).abs() <= tolerance
                && (link.first..=link.last).contains(&seconds)
                && (seconds - link.apex).abs() <= settings.max_ms2_rt_offset
        });
        let Some(link) = qualifies.next() else {
            return Ok(());
        };
        if qualifies.next().is_some() {
            return Ok(());
        }
        let PeakArrays {
            masses: products,
            heights: abundances,
        } = peaks(&scan)?;
        let base = abundances.iter().copied().fold(0.0, f64::max);
        let product_count = products
            .iter()
            .zip(abundances.iter())
            .filter(|(mass, height)| {
                **mass <= selected - 1.5 && **height > 0.0 && **height >= base * 0.01
            })
            .count();
        if product_count < settings.min_ms2_peaks.max(3) {
            return Ok(());
        }
        let energy = f64::from(precursor.activation.energy);
        let accepted = Accepted {
            native_scan_id: &description.id,
            parent_scan_id: parent_id,
            parent_centroid_ordinal: ordinal,
            parent_mz: masses[ordinal],
            parent_intensity: heights[ordinal],
            isolation_lower: lower,
            isolation_upper: upper,
            purity,
            selected_mz: selected,
            ms2_seconds: seconds,
            parent_seconds: *parent_seconds,
            product_count,
            charge: ion.charge.filter(|value| *value != 0),
            collision_energy: (energy.is_finite() && energy > 0.0).then_some(energy),
            half_height_floor: link.floor,
        };
        emit(&traces[link.trace], &accepted, &products, &abundances)
    })?;
    Ok(count)
}
