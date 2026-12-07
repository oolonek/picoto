use std::{
    collections::BTreeMap,
    fmt::Write as _,
    fs,
    path::Path,
    process::{Command, Output},
};

use base64::Engine as _;
use serde_json::json;
use sha2::{Digest, Sha256};

type Profile = [f64; 9];
type Ion = (f64, Profile);
type Row = BTreeMap<String, String>;

const PEAK: Profile = [2., 12., 36., 78., 130., 80., 38., 14., 2.];
const PROTONATED: f64 = 301.007276;
const SODIATED: f64 = 322.989218;
const DEPROTONATED: f64 = 298.992724;
const CHLORIDE: f64 = 334.969402;

fn encode(centroids: &[(f64, f64)]) -> String {
    let bytes: Vec<_> = centroids
        .iter()
        .flat_map(|(mass, intensity)| {
            mass.to_be_bytes()
                .into_iter()
                .chain(intensity.to_be_bytes())
        })
        .collect();
    base64::engine::general_purpose::STANDARD.encode(bytes)
}

fn raw(path: &Path, sign: &str, run_number: usize, ions: &[Ion], precursor: Option<(f64, i32)>) {
    let count = PEAK.len() + usize::from(precursor.is_some());
    let mut scans = format!("<mzXML><msRun scanCount=\"{count}\">");
    for point in 0..PEAK.len() {
        // A zero below the ions and an intermittent background centroid shift their native ordinals.
        let mut centroids = vec![(100., 0.), (900., 1.)];
        if (point + run_number).is_multiple_of(2) {
            centroids.push((310., 3.));
        }
        for (index, (mass, profile)) in ions.iter().enumerate() {
            let scale = 1. + (run_number + index) as f64 / 2.;
            if profile[point] > 0. {
                centroids.push((*mass, profile[point] * scale));
            }
        }
        centroids.sort_by(|first, second| first.0.total_cmp(&second.0));
        let encoded = encode(&centroids);
        let scan_number = 1000 * (1 + run_number) + 3 * point;
        let seconds = 40 + point;
        write!(scans, r#"<scan num="{scan_number}" msLevel="1" centroided="1" polarity="{sign}" retentionTime="PT{seconds}S"><peaks precision="64" byteOrder="network">{encoded}</peaks></scan>"#).unwrap();
        if point == 4
            && let Some((mass, charge)) = precursor
        {
            let fragments = encode(&[(80., 16.), (120., 30.), (150., 10.)]);
            let fragment_scan = scan_number + 1;
            write!(scans, r#"<scan num="{fragment_scan}" msLevel="2" centroided="1" polarity="{sign}" retentionTime="PT{seconds}.1S"><precursorMz precursorCharge="{charge}">{mass}</precursorMz><peaks precision="64" byteOrder="network">{fragments}</peaks></scan>"#).unwrap();
        }
    }
    scans.push_str("</msRun></mzXML>");
    fs::write(path, scans).unwrap();
}

fn assert_success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn batch(root: &Path, polarity: &str, runs: &[(&str, &str, &[Ion])]) {
    batch_with_precursor(root, polarity, runs, None);
}

fn batch_with_precursor(
    root: &Path,
    polarity: &str,
    runs: &[(&str, &str, &[Ion])],
    precursor: Option<(&str, f64, i32)>,
) {
    let volume = root.join("volume");
    fs::create_dir(&volume).unwrap();
    let mut acquisitions = Vec::new();
    let mut metadata = String::from("filename\tsample_type\n");
    for (run_number, &(name, role, ions)) in runs.iter().enumerate() {
        let filename = format!("{name}.mzXML");
        let sign = match polarity {
            "positive" => "+",
            "negative" => "-",
            _ => panic!("unknown fixture polarity"),
        };
        let linked = precursor
            .filter(|(source, _, _)| *source == name)
            .map(|(_, mass, charge)| (mass, charge));
        raw(&volume.join(&filename), sign, run_number, ions, linked);
        writeln!(metadata, "{filename}\t{role}").unwrap();
        acquisitions
            .push(json!({"acquisition_id": name, "filename": filename, "raw_path": filename}));
    }
    fs::write(root.join("metadata.tsv"), metadata).unwrap();
    let manifest = json!({
        "schema_version": 1, "method": "generated", "polarity": polarity,
        "metadata_path": "metadata.tsv", "acquisitions": acquisitions,
        "detector": {"min_height": 40., "min_scans": 7, "min_contrast": 3., "ppm": 10.,
            "absolute_mz": 0.003, "min_ms2_peaks": 3, "max_ms2_rt_offset": 2., "max_ms2_scans": 8},
        "match_ppm": 10., "match_floor_da": 0.003, "match_rt_seconds": 1.,
        "max_anchor_shift_seconds": 60., "max_interpolation_span_seconds": 100.,
        "max_check_residual_seconds": 1., "recovery_min_height": 10.,
        "coverage": {"mass_range": [50., 1000.], "max_scan_gap_seconds": 2.}
    });
    let method = root.join("manifest.json");
    fs::write(&method, serde_json::to_vec(&manifest).unwrap()).unwrap();
    assert_success(
        Command::new(env!("CARGO_BIN_EXE_picoto"))
            .arg("batch")
            .arg(method)
            .arg(root.join("bundle"))
            .arg("--raw-root")
            .arg(volume)
            .args(["--aligner", "join"])
            .output()
            .unwrap(),
    );
}

fn adduct_command(root: &Path, destination: &str) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_picoto"));
    command
        .arg("adducts")
        .arg(root.join("bundle"))
        .arg(root.join(destination))
        .arg("--raw-root")
        .arg(root.join("volume"));
    command
}

fn adducts(root: &Path, destination: &str) -> Output {
    adduct_command(root, destination).output().unwrap()
}

fn table(path: &Path) -> Vec<Row> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap();
    reader.deserialize().map(Result::unwrap).collect()
}

fn detected_feature<'a>(observations: &'a [Row], mass: f64, acquisitions: &[&str]) -> &'a str {
    let detected: Vec<_> = observations
        .iter()
        .filter(|row| {
            row["state"] == "detected" && (row["mz"].parse::<f64>().unwrap() - mass).abs() < 1e-6
        })
        .collect();
    let mut names: Vec<_> = detected
        .iter()
        .map(|row| row["acquisition_id"].as_str())
        .collect();
    names.sort_unstable();
    assert_eq!(names, acquisitions, "primary observations at {mass}");
    let identifier = detected[0]["batch_feature_id"].as_str();
    assert!(
        detected
            .iter()
            .all(|row| row["batch_feature_id"] == identifier)
    );
    identifier
}

fn relationship<'a>(rows: &'a [Row], lower: (&str, &str), higher: (&str, &str)) -> &'a Row {
    rows.iter()
        .find(|row| {
            let first = (row["feature_a"].as_str(), row["form_a"].as_str());
            let second = (row["feature_b"].as_str(), row["form_b"].as_str());
            (first == lower && second == higher) || (first == higher && second == lower)
        })
        .unwrap_or_else(|| panic!("missing relationship {lower:?} to {higher:?} in {rows:?}"))
}

#[test]
fn native_centroid_profiles_support_a_neutral_of_300_in_each_polarity() {
    for (polarity, lower, higher) in [
        ("positive", (PROTONATED, "[M+H]+"), (SODIATED, "[M+Na]+")),
        ("negative", (DEPROTONATED, "[M-H]-"), (CHLORIDE, "[M+Cl]-")),
        ("positive", (318.033823, "[M+NH4]+"), (338.963158, "[M+K]+")),
        (
            "negative",
            (344.998201, "[M+HCOO]-"),
            (359.013851, "[M+CH3COO]-"),
        ),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let ions = [(lower.0, PEAK), (higher.0, PEAK)];
        batch(
            root,
            polarity,
            &[("A", "sample", &ions), ("B", "sample", &ions)],
        );
        let observations = table(&root.join("bundle/observations.tsv"));
        let first = detected_feature(&observations, lower.0, &["A", "B"]);
        let second = detected_feature(&observations, higher.0, &["A", "B"]);
        assert_success(adducts(root, "report"));
        let rows = table(&root.join("report/relationships.tsv"));
        assert_eq!(rows.len(), 1, "{rows:?}");
        let row = relationship(&rows, (first, lower.1), (second, higher.1));
        assert_eq!(row["disposition"], "supported");
        assert_eq!(row["supporting_injections"], "2");
        assert!((row["neutral_mass_da"].parse::<f64>().unwrap() - 300.).abs() < 0.0001);
    }
}

#[test]
fn matching_apices_and_two_supporting_injections_cannot_overrule_a_shape_conflict() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let matching = [(PROTONATED, PEAK), (SODIATED, PEAK)];
    let discordant = [
        (PROTONATED, [2., 6., 120., 125., 130., 8., 4., 3., 2.]),
        (SODIATED, [2., 3., 4., 8., 130., 125., 120., 6., 2.]),
    ];
    batch(
        root,
        "positive",
        &[
            ("A", "sample", &matching),
            ("B", "sample", &matching),
            ("C", "sample", &discordant),
        ],
    );
    let observations = table(&root.join("bundle/observations.tsv"));
    let first = detected_feature(&observations, PROTONATED, &["A", "B", "C"]);
    let second = detected_feature(&observations, SODIATED, &["A", "B", "C"]);
    assert_success(adducts(root, "report"));
    let rows = table(&root.join("report/relationships.tsv"));
    let row = relationship(&rows, (first, "[M+H]+"), (second, "[M+Na]+"));
    assert_eq!(row["disposition"], "conflicting");
    assert_eq!(row["supporting_injections"], "2");
    let evidence = table(&root.join("report/injection-evidence.tsv"));
    assert_eq!(evidence.len(), 3);
    for (acquisition, expected) in [
        ("A", "supports"),
        ("B", "supports"),
        ("C", "shape_conflict"),
    ] {
        let entry = evidence
            .iter()
            .find(|entry| entry["acquisition_id"] == acquisition)
            .unwrap();
        assert_eq!(entry["relationship_id"], row["relationship_id"]);
        assert_eq!(entry["shared_scans"], "9");
        assert_eq!(entry["evidence"], expected);
        let correlation = entry["shape_pearson_r"].parse::<f64>().unwrap();
        if acquisition == "C" {
            assert!(correlation < 0.5);
        } else {
            assert!((correlation - 1.).abs() < 1e-9);
        }
    }
}

#[test]
fn incomplete_native_overlap_is_insufficient_despite_matching_measured_intensities() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut sparse = PEAK;
    sparse[2] = 0.;
    sparse[6] = 0.;
    let ions = [(PROTONATED, PEAK), (SODIATED, sparse)];
    batch(
        root,
        "positive",
        &[("A", "sample", &ions), ("B", "sample", &ions)],
    );
    let observations = table(&root.join("bundle/observations.tsv"));
    let first = detected_feature(&observations, PROTONATED, &["A", "B"]);
    let second = detected_feature(&observations, SODIATED, &["A", "B"]);
    assert_success(adducts(root, "report"));
    let rows = table(&root.join("report/relationships.tsv"));
    let row = relationship(&rows, (first, "[M+H]+"), (second, "[M+Na]+"));
    assert_eq!(row["disposition"], "insufficient");
    assert_eq!(row["supporting_injections"], "0");
    let evidence = table(&root.join("report/injection-evidence.tsv"));
    assert_eq!(evidence.len(), 2);
    for entry in evidence {
        assert_eq!(entry["relationship_id"], row["relationship_id"]);
        assert_eq!(entry["shared_scans"], "7");
        assert!((entry["shared_fraction"].parse::<f64>().unwrap() - 7. / 9.).abs() < 1e-9);
        assert!(entry["shape_pearson_r"].is_empty());
        assert_eq!(entry["evidence"], "insufficient_profile");
    }
}

#[test]
fn shared_core_distinguishes_missing_tails_from_missing_core_scans() {
    for (missing, expected_core_scans, expected_call) in
        [([0, 8], 5, "supported"), ([2, 6], 3, "insufficient")]
    {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let mut weaker = PEAK.map(|height| height * 0.5);
        for scan in missing {
            weaker[scan] = 0.;
        }
        let ions = [(PROTONATED, PEAK), (SODIATED, weaker)];
        batch(
            root,
            "positive",
            &[("A", "sample", &ions), ("B", "QC", &ions)],
        );
        assert_success(adducts(root, "default"));
        assert_eq!(
            table(&root.join("default/relationships.tsv"))[0]["disposition"],
            "insufficient"
        );
        assert_success(
            adduct_command(root, "core")
                .args(["--shape-coverage", "shared-core"])
                .output()
                .unwrap(),
        );
        let observations = table(&root.join("bundle/observations.tsv"));
        let lower = detected_feature(&observations, PROTONATED, &["A", "B"]);
        let higher = detected_feature(&observations, SODIATED, &["A", "B"]);
        let pairs = table(&root.join("core/relationships.tsv"));
        let pair = relationship(&pairs, (lower, "[M+H]+"), (higher, "[M+Na]+"));
        assert_eq!(pair["disposition"], expected_call);
        for record in table(&root.join("core/injection-evidence.tsv")) {
            assert_eq!(record["relationship_id"], pair["relationship_id"]);
            assert_eq!(record["shared_scans"], "7");
            assert_eq!(record["core_points_a"], "5");
            assert_eq!(record["core_points_b"], "5");
            assert_eq!(record["core_shared_scans"], expected_core_scans.to_string());
            if expected_call == "supported" {
                assert!((record["shape_pearson_r"].parse::<f64>().unwrap() - 1.).abs() < 1e-12);
            } else {
                assert!(record["shape_pearson_r"].is_empty());
            }
        }
    }
}

#[test]
fn repeated_nonblank_support_with_an_incomplete_profile_has_a_separate_tier() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let complete = [(PROTONATED, PEAK), (SODIATED, PEAK)];
    let mut sparse = PEAK;
    sparse[2] = 0.;
    sparse[6] = 0.;
    let incomplete = [(PROTONATED, PEAK), (SODIATED, sparse)];
    batch(
        root,
        "positive",
        &[
            ("A", "sample", &complete),
            ("B", "QC", &complete),
            ("C", "sample", &incomplete),
            ("D", "blank", &complete),
        ],
    );
    assert_success(adducts(root, "report"));
    let rows = table(&root.join("report/relationships.tsv"));
    let [pair] = rows.as_slice() else {
        panic!("unexpected relationships {rows:?}")
    };
    assert_eq!(pair["disposition"], "replicated_incomplete");
    assert_eq!(pair["competing_assignment"], "false");
    assert_eq!(pair["supporting_injections"], "2");
    assert_eq!(pair["insufficient_profile_injections"], "1");
    assert_eq!(pair["conflicting_injections"], "0");
    let mut evidence: Vec<_> = table(&root.join("report/injection-evidence.tsv"))
        .into_iter()
        .map(|entry| (entry["acquisition_id"].clone(), entry["evidence"].clone()))
        .collect();
    evidence.sort_unstable();
    assert_eq!(
        evidence,
        [
            ("A".into(), "supports".into()),
            ("B".into(), "supports".into()),
            ("C".into(), "insufficient_profile".into())
        ]
    );
    assert_success(
        adduct_command(root, "three")
            .args(["--min-injections", "3"])
            .output()
            .unwrap(),
    );
    let stricter = table(&root.join("three/relationships.tsv"));
    assert_eq!(stricter[0]["disposition"], "insufficient");
    assert!(stricter[0]["competing_assignment"].is_empty());
}

#[test]
fn competing_review_assignments_cannot_demote_a_strict_call() {
    let third_mass = 344.971160;
    let complete = [(PROTONATED, PEAK), (SODIATED, PEAK), (third_mass, PEAK)];
    let mut sparse = PEAK;
    sparse[2] = 0.;
    sparse[6] = 0.;
    for (partial_index, first_status, first_competes) in [
        (2, "supported", "false"),
        (1, "replicated_incomplete", "true"),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let mut partial = complete;
        partial[partial_index].1 = sparse;
        batch(
            root,
            "positive",
            &[
                ("A", "sample", &complete),
                ("B", "sample", &complete),
                ("C", "sample", &partial),
            ],
        );
        let observations = table(&root.join("bundle/observations.tsv"));
        let acquisitions = ["A", "B", "C"];
        let first = detected_feature(&observations, PROTONATED, &acquisitions);
        let middle = detected_feature(&observations, SODIATED, &acquisitions);
        let last = detected_feature(&observations, third_mass, &acquisitions);
        assert_success(adducts(root, "report"));
        let rows = table(&root.join("report/relationships.tsv"));
        let left = relationship(&rows, (first, "[M+H]+"), (middle, "[M+Na]+"));
        let right = relationship(&rows, (middle, "[M+H]+"), (last, "[M+Na]+"));
        assert_eq!(
            (
                left["disposition"].as_str(),
                left["competing_assignment"].as_str()
            ),
            (first_status, first_competes)
        );
        assert_eq!(
            (
                right["disposition"].as_str(),
                right["competing_assignment"].as_str()
            ),
            ("replicated_incomplete", "true")
        );
    }
}

#[test]
fn a_linked_doubly_charged_precursor_vetoes_single_charge_even_outside_the_joint_runs() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let ions = [(PROTONATED, PEAK), (SODIATED, PEAK)];
    batch_with_precursor(
        root,
        "positive",
        &[
            ("A", "sample", &ions),
            ("B", "sample", &ions),
            ("C", "sample", &ions[..1]),
        ],
        Some(("C", PROTONATED, 2)),
    );
    let observations = table(&root.join("bundle/observations.tsv"));
    let first = detected_feature(&observations, PROTONATED, &["A", "B", "C"]);
    let second = detected_feature(&observations, SODIATED, &["A", "B"]);
    let links = table(&root.join("bundle/spectra.tsv"));
    assert!(
        links
            .iter()
            .any(|link| link["acquisition_id"] == "C" && link["batch_feature_id"] == first)
    );
    assert_success(adducts(root, "report"));
    let rows = table(&root.join("report/relationships.tsv"));
    let row = relationship(&rows, (first, "[M+H]+"), (second, "[M+Na]+"));
    assert_eq!(row["disposition"], "conflicting");
    assert_eq!(row["supporting_injections"], "2");
    assert_eq!(row["known_charge_conflict"], "true");
}

#[test]
fn one_joint_sample_detection_is_insufficient_even_with_a_matching_blank() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let ions = [(PROTONATED, PEAK), (SODIATED, PEAK)];
    batch(
        root,
        "positive",
        &[
            ("A", "sample", &ions),
            ("B", "sample", &ions[..1]),
            ("C", "blank", &ions),
        ],
    );
    let observations = table(&root.join("bundle/observations.tsv"));
    let first = detected_feature(&observations, PROTONATED, &["A", "B", "C"]);
    let second = detected_feature(&observations, SODIATED, &["A", "C"]);
    assert_success(adducts(root, "report"));
    let rows = table(&root.join("report/relationships.tsv"));
    let row = relationship(&rows, (first, "[M+H]+"), (second, "[M+Na]+"));
    assert_eq!(row["disposition"], "insufficient");
    assert_eq!(row["supporting_injections"], "1");
}

#[test]
fn a_middle_ion_with_incompatible_forms_keeps_both_chain_edges_ambiguous() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let third_mass = 344.971160;
    let ions = [(PROTONATED, PEAK), (SODIATED, PEAK), (third_mass, PEAK)];
    batch(
        root,
        "positive",
        &[("A", "sample", &ions), ("B", "sample", &ions)],
    );
    let observations = table(&root.join("bundle/observations.tsv"));
    let first = detected_feature(&observations, PROTONATED, &["A", "B"]);
    let middle = detected_feature(&observations, SODIATED, &["A", "B"]);
    let last = detected_feature(&observations, third_mass, &["A", "B"]);
    assert_success(adducts(root, "report"));
    let rows = table(&root.join("report/relationships.tsv"));
    assert_eq!(rows.len(), 2, "{rows:?}");
    for (lighter, heavier) in [(first, middle), (middle, last)] {
        let row = relationship(&rows, (lighter, "[M+H]+"), (heavier, "[M+Na]+"));
        assert_eq!(row["disposition"], "ambiguous");
    }
}

#[test]
fn existing_reports_are_preserved_and_changed_raw_evidence_cannot_publish_a_report() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let ions = [(PROTONATED, PEAK), (SODIATED, PEAK)];
    batch(
        root,
        "positive",
        &[("A", "sample", &ions), ("B", "sample", &ions)],
    );
    let matrix = root.join("bundle/matrix.tsv");
    let matrix_bytes = fs::read(&matrix).unwrap();
    let observations = root.join("bundle/observations.tsv");
    let observations_bytes = fs::read(&observations).unwrap();
    assert_success(adducts(root, "report"));
    let provenance_path = root.join("report/provenance.json");
    let provenance = fs::read(&provenance_path).unwrap();
    let parsed: serde_json::Value = serde_json::from_slice(&provenance).unwrap();
    let batch_manifest = fs::read(root.join("bundle/provenance.json")).unwrap();
    assert_eq!(
        parsed["batch_provenance_sha256"],
        format!("{:x}", Sha256::digest(batch_manifest))
    );
    let existing = root.join("report/relationships.tsv");
    fs::write(&existing, "retained user content\n").unwrap();
    assert!(!adducts(root, "report").status.success());
    assert_eq!(
        fs::read_to_string(existing).unwrap(),
        "retained user content\n"
    );
    assert_eq!(fs::read(provenance_path).unwrap(), provenance);

    // A well-formed replacement keeps scan IDs, polarity, peak masses and times intact.
    let mut replacement = ions;
    replacement[1].1[4] += 1.;
    raw(&root.join("volume/B.mzXML"), "+", 1, &replacement, None);
    assert!(!adducts(root, "rejected-report").status.success());
    assert!(!root.join("rejected-report").exists());
    assert_eq!(fs::read(matrix).unwrap(), matrix_bytes);
    assert_eq!(fs::read(observations).unwrap(), observations_bytes);
}
