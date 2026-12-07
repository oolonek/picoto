use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    process::Command,
};

use base64::{Engine, engine::general_purpose::STANDARD};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

const MEMBERS: [&str; 5] = [
    "observations.tsv",
    "traces.tsv",
    "spectra.tsv",
    "unplaced_ms2.tsv",
    "batch_ms2.mgf",
];
const BASELINE: &str = "BEGIN IONS\nFEATURE_ID=existing\nPEPMASS=300\n80 20\nEND IONS\n\n";

fn array(accession: &str, name: &str, values: &[f64]) -> String {
    let data = STANDARD.encode(
        values
            .iter()
            .flat_map(|value| value.to_le_bytes())
            .collect::<Vec<_>>(),
    );
    format!(
        r#"<binaryDataArray encodedLength="{}"><cvParam cvRef="MS" accession="{accession}" name="{name}"/><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><binary>{data}</binary></binaryDataArray>"#,
        data.len()
    )
}

#[derive(Default)]
struct Spectra {
    xml: String,
    count: usize,
}

impl Spectra {
    fn add(
        &mut self,
        name: &str,
        level: usize,
        seconds: f64,
        (masses, heights): (&[f64], &[f64]),
        precursor: &str,
        negative: bool,
    ) {
        let polarity = if negative {
            r#"accession="MS:1000129" name="negative scan""#
        } else {
            r#"accession="MS:1000130" name="positive scan""#
        };
        self.xml += &format!(
            r#"<spectrum index="{}" id="{name}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{level}"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/><cvParam cvRef="MS" {polarity}/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{seconds}" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/></scan></scanList>{precursor}<binaryDataArrayList count="2">{}{}</binaryDataArrayList></spectrum>"#,
            self.count,
            masses.len(),
            array("MS:1000514", "m/z array", masses),
            array("MS:1000515", "intensity array", heights)
        );
        self.count += 1;
    }
}

fn sha(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn fixture(root: &Path) {
    let bundle = root.join("bundle");
    fs::create_dir(&bundle).unwrap();
    let raw = root.join("raw");
    fs::create_dir(&raw).unwrap();
    fs::write(bundle.join("batch_ms2.mgf"), BASELINE).unwrap();
    fs::write(
        bundle.join("spectra.tsv"),
        "batch_feature_id\tacquisition_id\tnative_scan_id\nexisting\tA\treserved\n",
    )
    .unwrap();
    fs::write(
        bundle.join("unplaced_ms2.tsv"),
        "acquisition_id\tnative_scan_ids\nA\t[\"unplaced\"]\n",
    )
    .unwrap();
    let mut observations = String::from("batch_feature_id\tacquisition_id\tstate\ttrace_index\n");
    let mut traces = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(bundle.join("traces.tsv"))
        .unwrap();
    traces
        .write_record([
            "acquisition_id",
            "trace_index",
            "mz",
            "first_scan_id",
            "apex_scan_id",
            "last_scan_id",
            "first_rt_seconds",
            "raw_rt_seconds",
            "last_rt_seconds",
            "scan_lapse",
            "contested",
            "contributors",
        ])
        .unwrap();
    let mut spectra = Spectra::default();
    for (trace, case) in [
        "legitimate",
        "existing",
        "reserved",
        "unplaced",
        "no-parent",
        "wrong-parent",
        "impure",
        "wrong-mass",
        "wrong-ordinal",
        "too-few",
        "base-peak",
        "weak",
        "valley",
        "gap",
        "off-apex",
        "recovered",
        "contested",
        "lapse",
        "wrong-polarity",
        "ambiguous-mass",
        "no-lower",
        "outside-window",
        "trace-mass",
        "survey-delay",
        "past-end",
        "false-apex",
        "isolation-precision",
        "two-ions",
        "two-precursors",
    ]
    .into_iter()
    .enumerate()
    {
        let start = 20 * trace + 1;
        let names: Vec<_> = (0..6)
            .map(|index| format!("survey-{trace}-{index}"))
            .collect();
        let apex = if case == "false-apex" { 2 } else { 3 };
        observations += &format!(
            "{case}\tA\t{}\t{trace}\n",
            if case == "recovered" {
                "recovered"
            } else {
                "detected"
            }
        );
        let contributors: Vec<_> = names
            .iter()
            .enumerate()
            .filter(|(index, _)| case != "gap" || *index != 2)
            .map(|(_, name)| (name, if case == "wrong-ordinal" { 0 } else { 1 }))
            .collect();
        traces
            .write_record([
                "A",
                &trace.to_string(),
                if case == "trace-mass" {
                    "300.02"
                } else {
                    "300"
                },
                &names[0],
                &names[apex],
                &names[5],
                &start.to_string(),
                &(start + apex).to_string(),
                &(start + 5).to_string(),
                if case == "lapse" { "true" } else { "false" },
                if case == "contested" { "true" } else { "false" },
                &serde_json::to_string(&contributors).unwrap(),
            ])
            .unwrap();
        for (index, &height) in [
            if case == "off-apex" { 95.0 } else { 2.0 },
            85.0,
            if case == "valley" { 8.0 } else { 90.0 },
            100.0,
            49.0,
            if case == "past-end" { 80.0 } else { 2.0 },
        ]
        .iter()
        .enumerate()
        {
            let next_mass = match case {
                "ambiguous-mass" => 300.0008,
                "isolation-precision" => 301.000005,
                _ => 300.2,
            };
            spectra.add(
                &names[index],
                1,
                (start + index) as f64,
                (
                    &[450.0, 300.0, next_mass],
                    &[
                        1.0,
                        height,
                        if matches!(case, "impure" | "isolation-precision") {
                            35.0
                        } else {
                            0.5
                        },
                    ],
                ),
                "",
                false,
            );
            let parent_index = match case {
                "weak" => 4,
                "gap" | "valley" => 1,
                "off-apex" => 0,
                "past-end" => 5,
                _ => 3,
            };
            if index != parent_index {
                continue;
            }
            let parent = match case {
                "wrong-parent" => format!(r#" spectrumRef="{}""#, names[0]),
                "no-parent" => String::new(),
                _ => format!(r#" spectrumRef="{}""#, names[index]),
            };
            let target = match case {
                "outside-window" => 304.0,
                "isolation-precision" => 300.000010,
                _ => 300.0,
            };
            let selected = if case == "wrong-mass" {
                300.03
            } else {
                300.0002
            };
            let lower = if case == "no-lower" {
                ""
            } else {
                r#"<cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1"/>"#
            };
            let precursor = format!(
                r#"<precursorList count="1"><precursor{parent}><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{target}"/>{lower}<cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="1"/></isolationWindow><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{selected}"/></selectedIon></selectedIonList><activation/></precursor></precursorList>"#
            );
            let precursor = match case {
                "two-ions" => precursor.replace("selectedIonList count=\"1\"", "selectedIonList count=\"2\"").replace("</selectedIonList>", r#"<selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="300.5"/></selectedIon></selectedIonList>"#),
                "two-precursors" => precursor.replace("precursorList count=\"1\"", "precursorList count=\"2\"").replace("</precursorList>", &format!("<precursor{parent}><activation/></precursor></precursorList>")),
                _ => precursor,
            };
            let third_mass = if case == "too-few" { 299.0 } else { 120.0 };
            let products = [80., 100., third_mass, 300., 320.];
            let heights = [
                10.,
                20.,
                if case == "base-peak" { 0.9 } else { 2.0 },
                100.,
                0.25,
            ];
            let delay = if case == "survey-delay" { 1.75 } else { 0.1 };
            spectra.add(
                case,
                2,
                (start + index) as f64 + delay,
                (&products, &heights),
                &precursor,
                case == "wrong-polarity",
            );
            if case == "legitimate" {
                let target_param = r#"<cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="300"/>"#;
                let reversed = precursor.replace(target_param, "").replace(
                    "</isolationWindow>",
                    &format!("{target_param}</isolationWindow>"),
                );
                spectra.add(
                    "second-original",
                    2,
                    (start + index) as f64 + 0.2,
                    (&products, &heights),
                    &reversed,
                    false,
                );
            }
        }
    }
    traces.flush().unwrap();
    fs::write(bundle.join("observations.tsv"), observations).unwrap();
    let xml = format!(
        r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="A"><spectrumList count="{}">{}</spectrumList></run></mzML>"#,
        spectra.count, spectra.xml
    );
    fs::write(raw.join("a.mzML"), &xml).unwrap();
    let members: BTreeMap<_, _> = MEMBERS
        .iter()
        .map(|&name| (name, sha(&fs::read(bundle.join(name)).unwrap())))
        .collect();
    let provenance = json!({"schema_version":1,"batch_digest":"synthetic-batch","members_sha256":members,"sources":[{"acquisition_id":"A","raw_path":"a.mzML","filename":"a.mzML","raw_sha256":sha(xml.as_bytes())}],"scientific_settings":{"polarity":"positive","detector":{"max_ms2_rt_offset":2.1,"min_ms2_peaks":3},"coverage":{"max_scan_gap_seconds":1.5}}});
    fs::write(bundle.join("provenance.json"), provenance.to_string()).unwrap();
}

fn run(root: &Path, output: &Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_picoto"))
        .arg("ms2-evidence")
        .arg(root.join("bundle"))
        .arg(output)
        .arg("--raw-root")
        .arg(root.join("raw"))
        .output()
        .unwrap()
}

#[test]
fn only_verified_originals_extend_primary_coverage() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    fixture(root);
    let baseline = root.join("bundle/batch_ms2.mgf");
    let mut permissions = baseline.metadata().unwrap().permissions();
    permissions.set_readonly(true);
    fs::set_permissions(baseline, permissions).unwrap();
    let inputs: Vec<_> = MEMBERS
        .iter()
        .map(|name| root.join("bundle").join(name))
        .chain([root.join("bundle/provenance.json"), root.join("raw/a.mzML")])
        .map(|path| {
            let bytes = fs::read(&path).unwrap();
            (path, bytes)
        })
        .collect();
    let output = root.join("supplement");
    let result = run(root, &output);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut ledger = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(output.join("links.tsv"))
        .unwrap();
    let records = ledger
        .deserialize::<BTreeMap<String, String>>()
        .map(Result::unwrap)
        .collect::<Vec<_>>();
    let scans: BTreeSet<_> = records
        .iter()
        .map(|record| record["native_scan_id"].as_str())
        .collect();
    assert_eq!(
        scans,
        BTreeSet::from(["legitimate", "existing", "second-original"])
    );
    assert_eq!(records.len(), 3);
    for record in &records {
        assert_eq!(record["parent_centroid_ordinal"], "1");
        assert!((record["purity"].parse::<f64>().unwrap() - 100.0 / 100.5).abs() < 1e-8);
    }
    let additional = fs::read_to_string(output.join("additional-scans.mgf")).unwrap();
    assert_eq!(additional.matches("BEGIN IONS").count(), 3);
    assert_eq!(
        additional
            .lines()
            .filter(|line| line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()
                .ok()
                .as_deref()
                == Some(&[320., 0.25]))
            .count(),
        3
    );
    assert!(!additional.contains("CHARGE=") && !additional.contains("COLLISIONENERGY="));
    let extended = fs::read_to_string(output.join("extended-batch-ms2.mgf")).unwrap();
    let appended = extended.strip_prefix(BASELINE).unwrap();
    assert_eq!(appended.matches("BEGIN IONS").count(), 1);
    assert!(appended.lines().any(|line| line == "FEATURE_ID=legitimate"));
    let summary: Value =
        serde_json::from_slice(&fs::read(output.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["counts"]["accepted_scans"], 3);
    assert_eq!(summary["counts"]["newly_supported_rows"], 1);
    assert_eq!(summary["counts"]["previously_supported_rows"], 1);
    assert_eq!(summary["counts"]["extended_supported_rows"], 2);
    assert!(
        appended
            .lines()
            .any(|line| line == "NATIVE_SCAN_ID=legitimate")
    );
    for record in &records {
        assert_eq!(
            record["previously_supported"] == "true",
            record["batch_feature_id"] == "existing"
        );
        assert!(
            additional
                .lines()
                .any(|line| line.strip_prefix("FEATURE_ID=") == Some(&record["spectrum_id"]))
        );
    }
    assert!(!run(root, &output).status.success());
    assert_eq!(
        fs::read_to_string(output.join("extended-batch-ms2.mgf")).unwrap(),
        extended
    );
    assert!(!run(root, &root.join("bundle/inside")).status.success());
    assert!(!root.join("bundle/inside").exists());
    for (path, bytes) in &inputs {
        assert_eq!(fs::read(path).unwrap(), *bytes);
    }
}

#[test]
fn failed_provenance_check_publishes_nothing() {
    for member in [
        "raw/a.mzML",
        "bundle/traces.tsv",
        "bundle/spectra.tsv",
        "bundle/unplaced_ms2.tsv",
        "bundle/observations.tsv",
        "bundle/batch_ms2.mgf",
    ] {
        let directory = tempfile::tempdir().unwrap();
        fixture(directory.path());
        let path = directory.path().join(member);
        let bytes = [fs::read(&path).unwrap(), b"\n".to_vec()].concat();
        fs::write(&path, &bytes).unwrap();
        let output = directory.path().join("supplement");
        assert!(!run(directory.path(), &output).status.success(), "{member}");
        assert!(!output.exists());
        assert_eq!(fs::read(path).unwrap(), bytes);
    }
}

#[test]
fn stricter_configured_product_count_preserves_baseline_with_no_new_scans() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    fixture(root);
    let path = root.join("bundle/provenance.json");
    let mut provenance: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    provenance["scientific_settings"]["detector"]["min_ms2_peaks"] = 4.into();
    fs::write(path, provenance.to_string()).unwrap();
    let output = root.join("supplement");
    let result = run(root, &output);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(
        fs::read(output.join("additional-scans.mgf"))
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        fs::read(output.join("extended-batch-ms2.mgf")).unwrap(),
        BASELINE.as_bytes()
    );
}

#[test]
fn frozen_native_join_gains_one_original_without_redetecting_the_peak() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let raw_root = root.join("raw");
    fs::create_dir(&raw_root).unwrap();
    let mut spectra = Spectra::default();
    for (index, height) in [2., 35., 100., 35., 2.].into_iter().enumerate() {
        let seconds = f64::from(u32::try_from(index + 1).unwrap());
        let name = format!("scan={}", index * 2 + 1);
        spectra.add(&name, 1, seconds, (&[300.0], &[height]), "", false);
        if index == 2 {
            let precursor = r#"<precursorList count="1"><precursor spectrumRef="scan=5"><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="300.20"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.5"/><cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.5"/></isolationWindow><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="300"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList><activation><cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="25" unitCvRef="UO" unitAccession="UO:0000266" unitName="electronvolt"/></activation></precursor></precursorList>"#;
            spectra.add(
                "scan=6",
                2,
                seconds + 0.25,
                (&[82., 120., 190., 300.], &[10., 22., 33., 19.]),
                precursor,
                false,
            );
        }
    }
    fs::write(raw_root.join("example.mzML"), format!(r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="example"><spectrumList count="{}">{}</spectrumList></run></mzML>"#, spectra.count, spectra.xml)).unwrap();
    fs::write(
        root.join("metadata.tsv"),
        "filename\tsample_type\nexample.mzML\tsample\n",
    )
    .unwrap();
    let manifest = json!({
        "schema_version":1, "method":"analytical-standard", "polarity":"positive",
        "metadata_path":"metadata.tsv",
        "acquisitions":[{"acquisition_id":"example","filename":"example.mzML","raw_path":"example.mzML"}],
        "detector":{"min_height":40.0,"min_scans":3,"min_contrast":3.0,"ppm":10.0,"absolute_mz":0.003,"min_ms2_peaks":3,"max_ms2_rt_offset":2.0,"max_ms2_scans":8},
        "match_ppm":10.0,"match_floor_da":0.003,"match_rt_seconds":1.0,"max_anchor_shift_seconds":60.0,"max_interpolation_span_seconds":100.0,"max_check_residual_seconds":1.0,"recovery_min_height":10.0,
        "coverage":{"mass_range":[50.0,1000.0],"max_scan_gap_seconds":2.0}
    });
    let manifest_path = root.join("method.json");
    fs::write(&manifest_path, manifest.to_string()).unwrap();
    let bundle = root.join("bundle");
    let batch = Command::new(env!("CARGO_BIN_EXE_picoto"))
        .arg("batch")
        .arg(manifest_path)
        .arg(&bundle)
        .arg("--raw-root")
        .arg(raw_root)
        .args(["--aligner", "join"])
        .output()
        .unwrap();
    assert!(
        batch.status.success(),
        "{}",
        String::from_utf8_lossy(&batch.stderr)
    );
    let matrix = fs::read_to_string(bundle.join("matrix.tsv")).unwrap();
    let feature = matrix.lines().nth(1).unwrap().split('\t').next().unwrap();
    assert!(feature.starts_with("BF1-"));
    assert!(fs::read(bundle.join("batch_ms2.mgf")).unwrap().is_empty());
    let supplement = root.join("supplement");
    let replay = run(root, &supplement);
    assert!(
        replay.status.success(),
        "{}",
        String::from_utf8_lossy(&replay.stderr)
    );
    let mgf = fs::read_to_string(supplement.join("extended-batch-ms2.mgf")).unwrap();
    for expected in [
        format!("FEATURE_ID={feature}"),
        "PEPMASS=300".into(),
        "CHARGE=2+".into(),
        "COLLISIONENERGY=25".into(),
        "NATIVE_SCAN_ID=scan=6".into(),
    ] {
        assert!(
            mgf.lines().any(|line| line == expected),
            "{expected} missing in {mgf}"
        );
    }
    assert_eq!(
        matrix,
        fs::read_to_string(bundle.join("matrix.tsv")).unwrap()
    );
    assert!(fs::read(bundle.join("batch_ms2.mgf")).unwrap().is_empty());
}
