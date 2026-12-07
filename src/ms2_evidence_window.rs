use std::{
    borrow::Cow,
    collections::{HashMap, HashSet},
    fs::File,
    io::BufReader,
    path::Path,
};

use anyhow::{Context, Result, ensure};
use quick_xml::{
    Reader,
    encoding::Decoder,
    events::{BytesStart, Event},
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Element {
    Spectrum,
    Precursors,
    Precursor,
    Window,
    Ions,
    Ion,
    Group,
    Other,
}

impl Element {
    fn named(name: &[u8]) -> Self {
        match name {
            b"spectrum" => Self::Spectrum,
            b"precursorList" => Self::Precursors,
            b"precursor" => Self::Precursor,
            b"isolationWindow" => Self::Window,
            b"selectedIonList" => Self::Ions,
            b"selectedIon" => Self::Ion,
            b"referenceableParamGroup" => Self::Group,
            _ => Self::Other,
        }
    }
}

fn attribute<'a>(
    element: &'a BytesStart<'_>,
    decoder: Decoder,
    key: &[u8],
) -> Result<Option<Cow<'a, str>>> {
    let Some(attribute) = element.try_get_attribute(key)? else {
        return Ok(None);
    };
    if let Cow::Borrowed(bytes) = attribute.value {
        match decoder.decode(bytes)? {
            Cow::Borrowed(text) => return Ok(Some(quick_xml::escape::unescape(text)?)),
            Cow::Owned(text) => {
                return Ok(Some(Cow::Owned(
                    quick_xml::escape::unescape(&text)?.into_owned(),
                )));
            }
        }
    }
    Ok(Some(Cow::Owned(
        attribute.decode_and_unescape_value(decoder)?.into_owned(),
    )))
}

#[derive(Default)]
struct Candidate {
    id: String,
    precursor: bool,
    window: bool,
    ion: bool,
    reject: bool,
    target: Option<f64>,
    lower: Option<f64>,
    upper: Option<f64>,
    selected: Option<f64>,
}

impl Candidate {
    fn bounds(&self) -> Option<(f64, f64, f64)> {
        if self.reject || !self.precursor || !self.window || !self.ion {
            return None;
        }
        let target = self.target?;
        let lower = target - self.lower?;
        let upper = target + self.upper?;
        let selected = self.selected?;
        (lower > 0.0
            && lower < target
            && target < upper
            && upper.is_finite()
            && (lower..=upper).contains(&selected))
        .then_some((lower, upper, selected))
    }
}

fn non_dda(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    lower.contains("data-independent")
        || lower.contains("data independent")
        || lower.contains("all-ion fragmentation")
        || lower.contains("all ion fragmentation")
        || lower.contains("all ions fragmentation")
        || lower.contains("sequential window acquisition")
        || matches!(
            lower.trim(),
            "dia" | "aif" | "swath" | "mse" | "ms^e" | "broadband cid" | "bbcid"
        )
}

pub(super) fn read(path: &Path) -> Result<HashMap<String, (f64, f64, f64)>> {
    let mut reader = Reader::from_reader(BufReader::new(File::open(path)?));
    let mut buffer = Vec::new();
    let mut skipped = Vec::new();
    let mut stack = Vec::new();
    let mut candidate: Option<Candidate> = None;
    let mut group = None;
    let mut dia_groups = HashSet::new();
    let mut run_non_dda = false;
    let mut windows = HashMap::new();
    loop {
        buffer.clear();
        let event = reader.read_event_into(&mut buffer)?;
        let empty = matches!(event, Event::Empty(_));
        match event {
            Event::Start(element) | Event::Empty(element) => {
                let name = element.local_name();
                if name.as_ref() == b"binaryDataArrayList" {
                    if !empty {
                        skipped.clear();
                        reader.read_to_end_into(element.name(), &mut skipped)?;
                    }
                    continue;
                }
                let kind = Element::named(name.as_ref());
                let decoder = reader.decoder();
                if kind == Element::Spectrum {
                    ensure!(
                        candidate.is_none() && !empty,
                        "invalid nested or empty mzML spectrum"
                    );
                    candidate = Some(Candidate {
                        id: attribute(&element, decoder, b"id")?
                            .context("missing spectrum ID")?
                            .into_owned(),
                        ..Default::default()
                    });
                } else if kind == Element::Group && !empty {
                    group = Some(
                        attribute(&element, decoder, b"id")?
                            .context("missing parameter group ID")?
                            .into_owned(),
                    );
                }
                let parent = stack.last().copied();
                if let Some(scan) = candidate.as_mut() {
                    match (kind, parent) {
                        (Element::Precursor, Some(Element::Precursors)) => {
                            scan.reject |= std::mem::replace(&mut scan.precursor, true)
                                || element.try_get_attribute(b"sourceFileRef")?.is_some()
                                || element.try_get_attribute(b"externalSpectrumID")?.is_some();
                        }
                        (Element::Window, Some(Element::Precursor)) => {
                            scan.reject |= std::mem::replace(&mut scan.window, true)
                        }
                        (Element::Ion, Some(Element::Ions)) => {
                            scan.reject |= std::mem::replace(&mut scan.ion, true)
                        }
                        _ => {}
                    }
                }
                match name.as_ref() {
                    b"cvParam" | b"userParam" => {
                        let label = attribute(&element, decoder, b"name")?.unwrap_or_default();
                        let dia = non_dda(&label)
                            || (label.to_ascii_lowercase().contains("acquisition")
                                && attribute(&element, decoder, b"value")?
                                    .is_some_and(|value| non_dda(&value)));
                        if dia {
                            if let Some(scan) = candidate.as_mut() {
                                scan.reject = true;
                            } else if let Some(id) = group.as_ref() {
                                dia_groups.insert(id.clone());
                            } else {
                                run_non_dda = true;
                            }
                        }
                        if let Some(scan) = candidate.as_mut()
                            && matches!(parent, Some(Element::Window | Element::Ion))
                            && name.as_ref() == b"cvParam"
                        {
                            let accession =
                                attribute(&element, decoder, b"accession")?.unwrap_or_default();
                            let slot = match (parent, accession.as_ref()) {
                                (Some(Element::Window), "MS:1000827") => Some(&mut scan.target),
                                (Some(Element::Window), "MS:1000828") => Some(&mut scan.lower),
                                (Some(Element::Window), "MS:1000829") => Some(&mut scan.upper),
                                (Some(Element::Ion), "MS:1000744") => Some(&mut scan.selected),
                                // Absolute limits mixed with offsets would describe a second interval.
                                (Some(Element::Window), "MS:1000792" | "MS:1000793") => {
                                    scan.reject = true;
                                    None
                                }
                                _ => None,
                            };
                            if let Some(slot) = slot {
                                let value = attribute(&element, decoder, b"value")?
                                    .and_then(|value| value.parse::<f64>().ok())
                                    .filter(|value| value.is_finite() && *value > 0.0);
                                scan.reject |= slot.is_some() || value.is_none();
                                *slot = value;
                            }
                        }
                    }
                    b"referenceableParamGroupRef" => {
                        let referenced = attribute(&element, decoder, b"ref")?
                            .context("missing parameter group reference")?;
                        let dia = dia_groups.contains(referenced.as_ref());
                        if let Some(scan) = candidate.as_mut() {
                            scan.reject |=
                                dia || matches!(parent, Some(Element::Ion | Element::Window));
                        } else if dia {
                            run_non_dda = true;
                        }
                    }
                    _ => {}
                }
                if !empty {
                    stack.push(kind);
                }
            }
            Event::End(_) => match stack.pop().context("unexpected mzML end tag")? {
                Element::Spectrum => {
                    let scan = candidate.take().context("missing mzML spectrum")?;
                    if let Some(bounds) = scan.bounds() {
                        windows.insert(scan.id, bounds);
                    }
                }
                Element::Group => group = None,
                _ => {}
            },
            Event::Eof => break,
            _ => {}
        }
    }
    ensure!(stack.is_empty(), "truncated mzML metadata");
    if run_non_dda {
        windows.clear();
    }
    Ok(windows)
}
