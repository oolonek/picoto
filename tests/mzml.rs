use core::fmt::Write;
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

use base64::{Engine, engine::general_purpose::STANDARD};

const OPTICAL_TYPE: &str =
    r#"<cvParam cvRef="MS" accession="MS:1000804" name="electromagnetic radiation spectrum"/>"#;
const MASS_TYPE: &str = r#"<cvParam cvRef="MS" accession="MS:1000294" name="mass spectrum"/>"#;

fn array(accession: &str, name: &str, values: &[f64]) -> String {
    let bytes: Vec<_> = values
        .iter()
        .flat_map(|value| value.to_le_bytes())
        .collect();
    let data = STANDARD.encode(bytes);
    format!(
        r#"<binaryDataArray encodedLength="{}"><cvParam cvRef="MS" accession="{accession}" name="{name}"/>
        <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
        <binary>{data}</binary></binaryDataArray>"#,
        data.len()
    )
}

fn mass_spectra(first_index: usize) -> String {
    let mut spectra = String::new();
    for (position, (level, seconds, height)) in [
        (1, 1.0, 2.0),
        (1, 2.0, 30.0),
        (1, 3.0, 100.0),
        (2, 3.1, 100.0),
        (1, 4.0, 30.0),
        (1, 5.0, 2.0),
    ]
    .into_iter()
    .enumerate()
    {
        let (masses, intensities, precursor): (&[f64], &[f64], &str) = if level == 1 {
            (&[300.0], &[height], "")
        } else {
            (
                &[80.0, 96.0, 120.0, 150.0, 220.0],
                &[10.0, 15.0, 25.0, 50.0, 40.0],
                r#"<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
             <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="300"/>
             </selectedIon></selectedIonList><activation/></precursor></precursorList>"#,
            )
        };
        write!(spectra, r#"<spectrum index="{}" id="scan={}" defaultArrayLength="{}">{MASS_TYPE}
            <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{level}"/>
            <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/><cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
            <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{seconds}" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/></scan></scanList>
            {precursor}<binaryDataArrayList count="2">{}{}</binaryDataArrayList></spectrum>"#,
            first_index + position, position + 1, masses.len(),
            array("MS:1000514", "m/z array", masses), array("MS:1000515", "intensity array", intensities)).unwrap();
    }
    spectra
}

fn process(directory: &Path, spectra: &str, count: usize) -> Output {
    let input = directory.join("run.mzML");
    fs::write(&input, format!(r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="run"><spectrumList count="{count}">{spectra}</spectrumList></run></mzML>"#)).unwrap();
    Command::new(env!("CARGO_BIN_EXE_picoto"))
        .arg(input)
        .arg(directory)
        .args(["--mode", "ms2", "--jobs", "1", "--min-height", "10"])
        .output()
        .unwrap()
}

#[test]
fn optical_records_preserve_features_and_linked_fragments() {
    let outputs = |spectra: &str, count| {
        let directory = tempfile::tempdir().unwrap();
        let result = process(directory.path(), spectra, count);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        (
            fs::read_to_string(directory.path().join("run_feature_list.tsv")).unwrap(),
            fs::read_to_string(directory.path().join("run_ms2.mgf")).unwrap(),
        )
    };
    let control = outputs(&mass_spectra(0), 6);
    let mut rows = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(control.0.as_bytes())
        .into_records();
    let feature = rows.next().unwrap().unwrap();
    assert!(rows.next().is_none());
    let number = |column: usize| feature[column].parse::<f64>().unwrap();
    assert_eq!((number(1), number(2), number(4)), (300.0, 3.0, 162.0));
    assert_eq!(control.1.matches("BEGIN IONS").count(), 1);
    assert!(control.1.lines().any(|line| line == "SCANS=4"));

    let mixed = format!(
        r#"<spectrum index="0" id="optical-start" defaultArrayLength="0">{OPTICAL_TYPE}</spectrum>
        {}<spectrum index="7" id="optical-end" defaultArrayLength="1"><binaryDataArrayList count="2">{}{}</binaryDataArrayList></spectrum>"#,
        mass_spectra(1),
        array("MS:1000617", "wavelength array", &[250.0]),
        array("MS:1000515", "intensity array", &[1.0])
    );
    assert_eq!(outputs(&mixed, 8), control);
}

#[test]
fn optical_metadata_does_not_mask_mass_or_file_errors() {
    let directory = tempfile::tempdir().unwrap();
    let expect_error = |identifier: &str, metadata: &str, count, expected: &str| {
        let record = format!(
            r#"<spectrum index="0" id="{identifier}" defaultArrayLength="0">{metadata}</spectrum>"#
        );
        let result = process(directory.path(), &record, count);
        let error = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && error.contains(expected),
            "{expected}: {error}"
        );
    };
    expect_error("", OPTICAL_TYPE, 1, "mzML spectrum has no scan ID");
    let wavelength = array("MS:1000617", "wavelength array", &[]);
    let mass_axis = array("MS:1000514", "m/z array", &[]);
    let wavelength_only =
        format!(r#"<binaryDataArrayList count="1">{wavelength}</binaryDataArrayList>"#);
    let both_axes =
        format!(r#"<binaryDataArrayList count="2">{wavelength}{mass_axis}</binaryDataArrayList>"#);
    for (metadata, count, expected) in [
        (String::new(), 1, "unsupported MS level 0"),
        (
            format!("{MASS_TYPE}{wavelength_only}"),
            1,
            "unsupported MS level 0",
        ),
        (both_axes, 1, "unsupported MS level 0"),
        (
            format!(
                r#"<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="3"/>{wavelength_only}"#
            ),
            1,
            "unsupported MS level 3",
        ),
        (
            format!(
                r#"<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum"/>{wavelength_only}"#
            ),
            1,
            "unsupported Profile spectrum",
        ),
        (
            format!("{OPTICAL_TYPE}<scanList></scan>"),
            1,
            "parsing mzML",
        ),
        (OPTICAL_TYPE.to_owned(), 2, "expected 2 spectra but read 1"),
    ] {
        expect_error(
            "controllerType=4 controllerNumber=1 scan=1",
            &metadata,
            count,
            expected,
        );
    }
}
