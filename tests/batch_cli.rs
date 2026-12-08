use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

const SETTINGS: &str = r#""schema_version":1,"method":"synthetic","polarity":"positive","metadata_path":"metadata.tsv","detector":{"min_height":40.0,"min_scans":3,"min_contrast":3.0,"ppm":10.0,"absolute_mz":0.003,"min_ms2_peaks":3,"max_ms2_rt_offset":2.0,"max_ms2_scans":8},"match_ppm":10.0,"match_floor_da":0.003,"match_rt_seconds":1.0,"max_anchor_shift_seconds":60.0,"max_interpolation_span_seconds":100.0,"max_check_residual_seconds":1.0,"recovery_min_height":10.0,"coverage":{"mass_range":[50.0,1000.0],"max_scan_gap_seconds":2.0}"#;

fn manifest(project: &Path, roles: &[(&str, &str)]) {
    fs::create_dir_all(project).unwrap();
    let mut metadata = String::from("filename\tsample_type\n");
    let mut acquisitions = Vec::new();
    for (name, role) in roles {
        metadata.push_str(&format!("{name}.mzXML\t{role}\n"));
        acquisitions.push(format!(
            r#"{{"acquisition_id":"{name}","filename":"{name}.mzXML","raw_path":"{name}.mzXML"}}"#
        ));
    }
    fs::write(project.join("metadata.tsv"), metadata).unwrap();
    fs::write(
        project.join("standards.json"),
        format!(
            r#"{{{SETTINGS},"acquisitions":[{}]}}"#,
            acquisitions.join(",")
        ),
    )
    .unwrap();
}

fn batch_command(root: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_picoto"));
    command
        .arg("batch")
        .arg(root.join("project/standards.json"))
        .arg(root.join("bundle"))
        .arg("--raw-root")
        .arg(root.join("volume"));
    command
}

fn invoke(root: &Path) -> Output {
    batch_command(root).arg("--gap-fill").output().unwrap()
}

#[test]
fn blank_injection_cannot_define_a_reference_clock() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    manifest(&root.join("project"), &[("solvent", "blank")]);
    fs::create_dir(root.join("volume")).unwrap();
    fs::write(root.join("volume/solvent.mzXML"), r#"<mzXML><msRun scanCount="1"><scan num="1" msLevel="1" centroided="1" polarity="+" retentionTime="PT1S"><peaks precision="64" byteOrder="network">QHLAAAAAAABAWQAAAAAAAA==</peaks></scan></msRun></mzXML>"#).unwrap();
    let output = invoke(root);
    let diagnostic = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(diagnostic.contains("no_valid_reference"), "{diagnostic}");
    assert!(!root.join("bundle").exists());
}

type Pulse = (f64, i32, [f64; 5]);
const STRONG: [f64; 5] = [2.0, 30.0, 100.0, 30.0, 2.0];

fn raw(
    path: &Path,
    cadence: i32,
    pulses: &[Pulse],
    gap: Option<(i32, i32)>,
    fragments: &[(i32, f64, u32)],
) {
    use base64::Engine;
    use std::fmt::Write;
    let encode = |points: &[(f64, f64)]| {
        let bytes: Vec<_> = points
            .iter()
            .flat_map(|(mass, intensity)| {
                mass.to_be_bytes()
                    .into_iter()
                    .chain(intensity.to_be_bytes())
            })
            .collect();
        base64::engine::general_purpose::STANDARD.encode(bytes)
    };
    let mut scans = String::new();
    let mut count = 0;
    for seconds in (20..=164).step_by(usize::try_from(cadence).unwrap()) {
        if gap.is_some_and(|(start, end)| seconds >= start && seconds <= end) {
            continue;
        }
        let mut peaks = vec![(900.0, 1.0)];
        for (mass, apex, intensities) in pulses {
            let delta = seconds - apex;
            if delta % cadence == 0 && (-2..=2).contains(&(delta / cadence)) {
                peaks.push((
                    *mass,
                    intensities[usize::try_from(delta / cadence + 2).unwrap()],
                ));
            }
        }
        peaks.sort_by(|first, second| first.0.total_cmp(&second.0));
        write!(scans,r#"<scan num="{seconds}" msLevel="1" centroided="1" polarity="+" retentionTime="PT{seconds}S"><peaks precision="64" byteOrder="network">{}</peaks></scan>"#,encode(&peaks)).unwrap();
        count += 1;
        for &(time, precursor, number) in fragments.iter().filter(|(time, _, _)| *time == seconds) {
            write!(scans,r#"<scan num="{number}" msLevel="2" centroided="1" polarity="+" retentionTime="PT{time}.1S" collisionEnergy="25"><precursorMz precursorCharge="1">{precursor}</precursorMz><peaks precision="64" byteOrder="network">{}</peaks></scan>"#,encode(&[(80.0,10.0),(120.0,25.0),(150.0,50.0),(220.0,40.0)])).unwrap();
            count += 1;
        }
    }
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(
        path,
        format!(r#"<mzXML><msRun scanCount="{count}">{scans}</msRun></mzXML>"#),
    )
    .unwrap();
}

fn table(path: &Path) -> Vec<std::collections::BTreeMap<String, String>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap();
    let headers = reader.headers().unwrap().clone();
    reader
        .records()
        .map(|record| {
            headers
                .iter()
                .zip(record.unwrap().iter())
                .map(|(key, value)| (key.to_owned(), value.to_owned()))
                .collect()
        })
        .collect()
}

fn primary_fixture(root: &Path) {
    let names = [
        ("A", "sample"),
        ("B", "sample"),
        ("C", "sample"),
        ("D", "sample"),
        ("E", "sample"),
    ];
    manifest(&root.join("project"), &names);
    for (name, _) in names {
        let times = if name == "B" {
            [36, 76, 116, 136, 156]
        } else {
            [30, 50, 70, 90, 110]
        };
        let mut pulses: Vec<_> = [400.0, 420.0, 440.0, 460.0, 480.0]
            .into_iter()
            .zip(times)
            .map(|(mass, time)| (mass, time, STRONG))
            .collect();
        match name {
            "A" => pulses.extend([(300.0, 60, STRONG), (300.0, 80, STRONG)]),
            "B" => pulses.extend([(300.0, 96, STRONG), (300.0, 126, STRONG)]),
            "C" => pulses.push((300.0, 60, [1.0, 6.0, 20.0, 6.0, 1.0])),
            _ => (),
        }
        let gap = (name == "E").then_some((55, 65));
        raw(
            &root.join("volume").join(format!("{name}.mzXML")),
            if name == "B" { 2 } else { 1 },
            &pulses,
            gap,
            if name == "A" {
                &[(60, 300.0, 901), (60, 300.0, 902)]
            } else {
                &[]
            },
        );
    }
}

#[test]
fn gap_filling_is_optional_and_preserves_the_detections_only_matrix() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    let primary = batch_command(root).output().unwrap();
    assert!(primary.status.success(), "{:?}", primary.stderr);
    assert!(primary.stderr.is_empty());
    assert!(primary.stdout.is_empty());
    let before = fs::read(root.join("bundle/matrix.tsv")).unwrap();
    let observed = cell_at(root, "300", "60", "A");
    let weak = cell_at(root, "300", "60", "C");
    assert_eq!(observed["area"], "162");
    assert_eq!(
        (&weak["state"][..], &weak["area"][..]),
        ("not_searched", "")
    );
    assert_eq!(provenance(root)["gap_filling"], false);
    assert!(!root.join("bundle/matrix.detected.tsv").exists());
    fs::rename(root.join("bundle"), root.join("detections")).unwrap();

    let filled = invoke(root);
    assert!(filled.status.success(), "{:?}", filled.stderr);
    assert!(filled.stderr.is_empty());
    assert!(filled.stdout.is_empty());
    assert_eq!(
        fs::read(root.join("bundle/matrix.detected.tsv")).unwrap(),
        before
    );
    let recovered = cell_at(root, "300", "60", "C");
    assert_eq!(recovered["batch_feature_id"], weak["batch_feature_id"]);
    assert_eq!(
        (&recovered["state"][..], &recovered["area"][..]),
        ("recovered", "33")
    );
    assert_eq!(cell_at(root, "300", "60", "A")["area"], observed["area"]);
    assert_eq!(cell_at(root, "300", "60", "D")["reason"], "no_signal");
    assert_eq!(cell_at(root, "300", "60", "E")["state"], "unassessable");
    assert_eq!(provenance(root)["gap_filling"], true);
    for product in ["batch_ms2.mgf", "spectra.tsv"] {
        assert_eq!(
            fs::read(root.join("detections").join(product)).unwrap(),
            fs::read(root.join("bundle").join(product)).unwrap()
        );
    }
}

#[cfg(target_os = "linux")]
#[test]
fn batch_terminal_reports_real_work_and_never_announces_failed_output() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    let terminal = || {
        Command::new("script")
            .args(["-qec", r#"exec "$PICOTO_TEST_BINARY" batch project/standards.json bundle --raw-root volume --gap-fill"#, "/dev/null"])
            .current_dir(root)
            .env("PICOTO_TEST_BINARY", env!("CARGO_BIN_EXE_picoto"))
            .env("TERM", "xterm-256color")
            .output()
            .unwrap()
    };
    let complete = terminal();
    let display = String::from_utf8_lossy(&complete.stdout);
    assert!(complete.status.success(), "{display}");
    for signal in [
        "Checking inputs",
        "Detecting peaks",
        "5/5",
        "Aligning",
        "Filling gaps",
        "Writing",
        "Batch complete",
    ] {
        assert!(
            display.contains(signal),
            "missing {signal:?} in {display:?}"
        );
    }
    let failed = terminal();
    let display = String::from_utf8_lossy(&failed.stdout);
    assert!(!failed.status.success());
    assert!(display.contains("output already exists"), "{display}");
    assert!(!display.contains("Batch complete"), "{display}");
}

#[test]
fn measured_recovered_missing_and_unassessable_use_native_time() {
    let directory = tempfile::tempdir().unwrap();
    primary_fixture(directory.path());
    let output = invoke(directory.path());
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let folder = directory.path().join("bundle");
    let matrix = table(&folder.join("matrix.tsv"));
    let row = matrix
        .iter()
        .find(|row| {
            row["mz"].parse::<f64>().unwrap() == 300.0
                && row["aligned_rt_seconds"].parse::<f64>().unwrap() == 60.0
        })
        .unwrap();
    assert_eq!(
        [&row["area.A"], &row["area.B"], &row["area.C"]].map(|area| area.parse::<f64>().unwrap()),
        [162.0, 324.0, 33.0]
    );
    assert_eq!((&row["area.D"][..], &row["area.E"][..]), ("", ""));
    let observations = table(&folder.join("observations.tsv"));
    let members: Vec<_> = observations
        .iter()
        .filter(|entry| entry["batch_feature_id"] == row["batch_feature_id"])
        .collect();
    assert_eq!(
        members
            .iter()
            .map(|entry| entry["state"].as_str())
            .collect::<Vec<_>>(),
        [
            "detected",
            "detected",
            "recovered",
            "missing",
            "unassessable"
        ]
    );
    assert_eq!(members[1]["raw_rt_seconds"].parse::<f64>().unwrap(), 96.0);
    assert!(members[1]["local_feature_id"].is_empty());
    assert_eq!(members[3]["reason"], "no_signal");
    assert_eq!(members[4]["reason"], "coverage");
}

#[test]
fn matcher_copies_one_native_block_per_eligible_matrix_id() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let names = [("A", "sample"), ("B", "sample"), ("C", "sample")];
    manifest(&root.join("project"), &names);
    for (name, _) in names {
        let pulses = [
            (400.0, 30, STRONG),
            (420.0, 50, STRONG),
            (440.0, 70, STRONG),
            (460.0, 90, STRONG),
            (480.0, 110, STRONG),
            (300.0, 60, STRONG),
            (300.0, 80, STRONG),
        ];
        let fragments = match name {
            "A" => vec![(60, 300.0, 901), (60, 300.0, 902)],
            "B" => vec![(80, 300.0, 903)],
            _ => vec![(60, 300.0, 904)],
        };
        raw(
            &root.join(format!("volume/{name}.mzXML")),
            1,
            &pulses,
            None,
            &fragments,
        );
    }
    let output = invoke(root);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let folder = root.join("bundle");
    let rows = table(&folder.join("matrix.tsv"));
    let text = fs::read_to_string(folder.join("batch_ms2.mgf")).unwrap();
    let links = table(&folder.join("spectra.tsv"));
    assert_eq!(text.matches("BEGIN IONS").count(), 2);
    for (run, time, scans) in [("A", 60.0, vec!["901", "902"]), ("B", 80.0, vec!["903"])] {
        let row = rows
            .iter()
            .find(|row| {
                row["mz"].parse::<f64>().unwrap() == 300.0
                    && row["aligned_rt_seconds"].parse::<f64>().unwrap() == time
            })
            .unwrap();
        let identifier = &row["batch_feature_id"];
        let source = fs::read_to_string(folder.join(format!("runs/{run}/{run}_ms2.mgf"))).unwrap();
        assert!(text.contains(&source.replacen(
            "FEATURE_ID=1\n",
            &format!("FEATURE_ID={identifier}\n"),
            1
        )));
        assert_eq!(
            text.matches(&format!("FEATURE_ID={identifier}\n")).count(),
            1
        );
        let mut selected = links
            .iter()
            .filter(|link| {
                link["batch_feature_id"] == *identifier && link["selected_for_batch"] == "true"
            })
            .map(|link| {
                assert_eq!(link["acquisition_id"], run);
                link["native_scan_id"].as_str()
            })
            .collect::<Vec<_>>();
        selected.sort_unstable();
        assert_eq!(selected, scans);
    }
    let only_ms1 = rows
        .iter()
        .find(|row| row["mz"].parse::<f64>().unwrap() == 440.0)
        .unwrap();
    assert!(!text.contains(&only_ms1["batch_feature_id"]));
}

fn panel(masses: [f64; 4], times: [i32; 4], shift: i32) -> Vec<Pulse> {
    masses
        .into_iter()
        .zip(times)
        .map(|(mass, time)| (mass, time + shift, STRONG))
        .collect()
}
fn clock_fixture(root: &Path, runs: &[(&str, &str, Vec<Pulse>)]) {
    manifest(
        &root.join("project"),
        &runs
            .iter()
            .map(|(name, role, _)| (*name, *role))
            .collect::<Vec<_>>(),
    );
    for (name, _, pulses) in runs {
        raw(
            &root.join(format!("volume/{name}.mzXML")),
            1,
            pulses,
            None,
            &[],
        );
    }
}
fn provenance(root: &Path) -> serde_json::Value {
    serde_json::from_slice(&fs::read(root.join("bundle/provenance.json")).unwrap()).unwrap()
}
fn successful(root: &Path) {
    let output = invoke(root);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn checked_qc_replaces_the_entire_clock_and_does_not_calibrate_an_empty_blank() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let first = |shift| panel([500.0, 510.0, 520.0, 530.0], [30, 50, 70, 40], shift);
    let second = |shift| panel([600.0, 610.0, 620.0, 630.0], [35, 55, 75, 45], shift);
    let mut left = first(-5);
    left.push((300.0, 55, STRONG));
    let mut right = second(8);
    right.push((300.0, 68, STRONG));
    let mut quality = first(0);
    quality.extend(second(0));
    quality.extend([(300.0, 60, STRONG), (300.0, 100, STRONG)]);
    clock_fixture(
        root,
        &[
            ("A", "sample", left),
            ("B", "sample", right),
            ("Q", "QC", quality),
            ("Z", "blank", vec![]),
        ],
    );
    successful(root);
    let evidence = provenance(root);
    assert_eq!(evidence["reference_acquisition"], "Q");
    let observations = table(&root.join("bundle/observations.tsv"));
    let left = observations
        .iter()
        .find(|entry| entry["acquisition_id"] == "A" && entry["mz"] == "300")
        .unwrap();
    let target: Vec<_> = observations
        .iter()
        .filter(|entry| entry["batch_feature_id"] == left["batch_feature_id"])
        .collect();
    assert_eq!(
        (
            &target[0]["raw_rt_seconds"][..],
            &target[1]["raw_rt_seconds"][..]
        ),
        ("55", "68")
    );
    for entry in &target[..3] {
        assert_eq!(entry["aligned_rt_seconds"], "60");
        assert_eq!(entry["clock_id"], evidence["clock_id"].as_str().unwrap());
    }
    assert_eq!(
        (&target[3]["state"][..], &target[3]["reason"][..]),
        ("unassessable", "calibration")
    );
    assert_eq!(fs::read(root.join("bundle/batch_ms2.mgf")).unwrap(), b"");
}

#[test]
fn a_rejected_reference_does_not_hide_a_checked_peer_clock() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let pulses = |times: [i32; 5]| {
        [400.0, 420.0, 440.0, 460.0, 480.0]
            .into_iter()
            .zip(times)
            .map(|(mass, time)| (mass, time, STRONG))
            .collect::<Vec<_>>()
    };
    clock_fixture(
        root,
        &[
            ("A", "sample", pulses([30, 57, 70, 97, 110])),
            ("B", "sample", pulses([30, 50, 70, 90, 110])),
            ("C", "sample", pulses([32, 52, 72, 92, 112])),
        ],
    );
    successful(root);
    let evidence = provenance(root);
    assert_eq!(evidence["reference_acquisition"], "B");
    let candidates = evidence["calibration"]["candidates"].as_array().unwrap();
    assert_eq!(candidates[0]["supported_runs"], 0);
    assert_eq!(candidates[1]["supported_runs"], 2);
}

#[test]
fn qc_cannot_trade_one_samples_checked_window_for_more_runs() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let first = |shift| panel([500.0, 510.0, 520.0, 530.0], [30, 45, 60, 40], shift);
    let second = |shift| panel([600.0, 610.0, 620.0, 630.0], [80, 90, 105, 95], shift);
    let third = |shift| panel([700.0, 710.0, 720.0, 730.0], [120, 125, 140, 132], shift);
    let mut primary = first(0);
    primary.extend(second(0));
    let mut quality = second(1);
    quality.extend(third(0));
    clock_fixture(
        root,
        &[
            ("P", "sample", primary),
            ("P2", "sample", first(3)),
            ("Q", "QC", quality),
            ("X", "sample", third(2)),
            ("X2", "sample", third(4)),
        ],
    );
    successful(root);
    let evidence = provenance(root);
    assert_eq!(evidence["reference_acquisition"], "P");
    let candidates = evidence["calibration"]["candidates"].as_array().unwrap();
    assert_eq!(candidates[0]["supported_runs"], 2);
    assert_eq!(candidates[2]["supported_runs"], 3);
    assert_eq!(candidates[2]["windows"][1], serde_json::json!([]));
}

#[test]
fn incompatible_reference_clocks_cannot_match_equal_numeric_times() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut runs = Vec::new();
    for (name, role, shift, first) in [
        ("P", "sample", 0, true),
        ("P2", "sample", 2, true),
        ("Q", "QC", 0, false),
        ("X", "sample", 3, false),
    ] {
        let mut pulses = if first {
            panel([500.0, 510.0, 520.0, 530.0], [30, 50, 70, 40], shift)
        } else {
            panel([600.0, 610.0, 620.0, 630.0], [35, 55, 75, 45], shift)
        };
        pulses.extend([(300.0, 60 + shift, STRONG), (300.0, 100 + shift, STRONG)]);
        runs.push((name, role, pulses));
    }
    clock_fixture(root, &runs);
    successful(root);
    assert_eq!(provenance(root)["reference_acquisition"], "P");
    let rows = table(&root.join("bundle/matrix.tsv"));
    let target = rows.iter().find(|row| row["mz"] == "300").unwrap();
    assert_eq!(
        (
            target["area.P"].as_str(),
            target["area.P2"].as_str(),
            target["area.Q"].as_str(),
            target["area.X"].as_str()
        ),
        ("162", "162", "", "")
    );
}

#[test]
fn a_sampling_lapse_never_produces_a_partial_audit_integral() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    let file = root.join("volume/E.mzXML");
    let mut pulses: Vec<_> = [400.0, 420.0, 440.0, 460.0, 480.0]
        .into_iter()
        .zip([30, 50, 70, 90, 110])
        .map(|(mass, time)| (mass, time, STRONG))
        .collect();
    pulses.extend([
        (300.0, 55, [0.0, 0.0, 2.0, 30.0, 100.0]),
        (300.0, 65, [50.0, 30.0, 2.0, 0.0, 0.0]),
    ]);
    raw(&file, 1, &pulses, Some((58, 62)), &[]);
    successful(root);
    let audit = table(&root.join("bundle/runs/E/E_features.tsv"));
    let crossing = audit
        .iter()
        .find(|entry| {
            entry["reason"] == "scan_lapse" && entry["mz"].parse::<f64>().unwrap() == 300.0
        })
        .unwrap();
    assert!(
        crossing["area"].is_empty(),
        "partial area {}",
        crossing["area"]
    );
    let observations = table(&root.join("bundle/observations.tsv"));
    let target = observations
        .iter()
        .find(|entry| {
            entry["acquisition_id"] == "A"
                && entry["mz"] == "300"
                && entry["raw_rt_seconds"] == "60"
        })
        .unwrap();
    let gap = observations
        .iter()
        .find(|entry| {
            entry["batch_feature_id"] == target["batch_feature_id"]
                && entry["acquisition_id"] == "E"
        })
        .unwrap();
    assert_eq!(
        (
            gap["state"].as_str(),
            gap["reason"].as_str(),
            gap["area"].as_str()
        ),
        ("unassessable", "coverage", "")
    );
}

fn settings(root: &Path, mutation: impl FnOnce(&mut serde_json::Value)) {
    let path = root.join("project/standards.json");
    let mut value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    mutation(&mut value);
    fs::write(path, serde_json::to_vec(&value).unwrap()).unwrap();
}

#[test]
fn invalid_clocks_explain_rejected_knots_spans_and_checks() {
    for (first, second, change, reason) in [
        (
            [30, 50, 70],
            [32, 52, 72],
            Some(("max_anchor_shift_seconds", 1.0)),
            "anchor_shift",
        ),
        (
            [30, 50, 70],
            [32, 52, 72],
            Some(("max_interpolation_span_seconds", 25.0)),
            "interpolation_span",
        ),
        ([30, 50, 70], [32, 56, 72], None, "failed_check"),
        ([30, 50, 70], [72, 52, 32], None, "nonmonotone"),
        ([30, 90, 70], [44, 30, 72], None, "no_internal_check"),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let pulses = |times| {
            [400.0, 420.0, 440.0]
                .into_iter()
                .zip(times)
                .map(|(mass, time)| (mass, time, STRONG))
                .collect()
        };
        clock_fixture(
            root,
            &[("A", "sample", pulses(first)), ("B", "QC", pulses(second))],
        );
        if let Some((key, value)) = change {
            settings(root, |method| method[key] = value.into());
        }
        let output = invoke(root);
        let diagnostic = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success());
        assert!(!root.join("bundle").exists());
        assert!(
            diagnostic.contains("no_valid_reference") && diagnostic.contains(reason),
            "{reason}: {diagnostic}"
        );
    }
}

#[test]
fn wide_recovery_integrates_the_complete_observed_trace() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    let mut pulses = vec![(300.0, 60, [1.0, 6.0, 20.0, 6.0, 1.0])];
    pulses.extend(
        [400.0, 420.0, 440.0, 460.0, 480.0]
            .into_iter()
            .zip([30, 50, 70, 90, 110])
            .map(|(mass, time)| (mass, time, STRONG)),
    );
    raw(&root.join("volume/C.mzXML"), 2, &pulses, None, &[]);
    successful(root);
    let members = table(&root.join("bundle/observations.tsv"));
    let reference = members
        .iter()
        .find(|entry| {
            entry["acquisition_id"] == "A"
                && entry["mz"] == "300"
                && entry["raw_rt_seconds"] == "60"
        })
        .unwrap();
    let recovery = members
        .iter()
        .find(|entry| {
            entry["batch_feature_id"] == reference["batch_feature_id"]
                && entry["acquisition_id"] == "C"
        })
        .unwrap();
    assert_eq!(
        (
            recovery["state"].as_str(),
            recovery["area"].as_str(),
            recovery["first_rt_seconds"].as_str(),
            recovery["last_rt_seconds"].as_str()
        ),
        ("recovered", "66", "56", "64")
    );
}

const WEAK: [f64; 5] = [1.0, 6.0, 20.0, 6.0, 1.0];
fn landmarks() -> Vec<Pulse> {
    [400.0, 420.0, 440.0, 460.0, 480.0]
        .into_iter()
        .zip([30, 50, 70, 90, 110])
        .map(|(mass, time)| (mass, time, STRONG))
        .collect()
}
fn target_fixture(root: &Path, targets: &[(&str, Vec<Pulse>)]) {
    let runs: Vec<_> = targets
        .iter()
        .enumerate()
        .map(|(index, (name, targets))| {
            let mut pulses = landmarks();
            pulses.extend_from_slice(targets);
            pulses.push((
                800.0 + f64::from(u32::try_from(index).unwrap()),
                150,
                STRONG,
            ));
            (*name, "sample", pulses)
        })
        .collect();
    clock_fixture(root, &runs);
}
fn cell_at(
    root: &Path,
    mass: &str,
    time: &str,
    run: &str,
) -> std::collections::BTreeMap<String, String> {
    let matrix = table(&root.join("bundle/matrix.tsv"));
    let row = matrix
        .iter()
        .find(|row| row["mz"] == mass && row["aligned_rt_seconds"] == time)
        .unwrap();
    table(&root.join("bundle/observations.tsv"))
        .into_iter()
        .find(|entry| {
            entry["batch_feature_id"] == row["batch_feature_id"] && entry["acquisition_id"] == run
        })
        .unwrap()
}
fn replace_text(path: &Path, from: &str, to: &str) {
    let text = fs::read_to_string(path).unwrap();
    assert!(text.contains(from));
    fs::write(path, text.replace(from, to)).unwrap();
}

#[test]
fn full_recovered_flanks_require_calibration_and_acquired_mass_range() {
    for reason in ["coverage", "calibration"] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let target = if reason == "coverage" { 60 } else { 68 };
        target_fixture(
            root,
            &[
                ("A", vec![(300.0, target, STRONG), (300.0, 80, STRONG)]),
                ("B", vec![(300.0, target, STRONG)]),
                ("C", vec![]),
            ],
        );
        let mut pulses = landmarks();
        if reason == "calibration" {
            pulses.truncate(3);
        }
        pulses.push((300.0, target, WEAK));
        let file = root.join("volume/C.mzXML");
        raw(&file, 2, &pulses, None, &[]);
        if reason == "coverage" {
            replace_text(
                &file,
                "num=\"64\" msLevel=\"1\"",
                "num=\"64\" startMz=\"350\" endMz=\"1000\" msLevel=\"1\"",
            );
        }
        successful(root);
        let observation = cell_at(root, "300", &target.to_string(), "C");
        assert_eq!(
            (
                observation["state"].as_str(),
                observation["reason"].as_str(),
                observation["area"].as_str()
            ),
            ("unassessable", reason, "")
        );
        assert_ne!(observation["alternatives"], "[]");
    }
}

#[test]
fn bridge_at_the_inclusive_time_limit_preserves_both_edges_and_separated_peaks() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    target_fixture(
        root,
        &[
            (
                "A",
                vec![
                    (300.0, 60, STRONG),
                    (300.0, 80, STRONG),
                    (320.0, 56, STRONG),
                    (320.0, 92, STRONG),
                ],
            ),
            ("B", vec![(300.0, 61, STRONG), (320.0, 57, STRONG)]),
            ("C", vec![(300.0, 62, STRONG)]),
        ],
    );
    successful(root);
    let matrix = table(&root.join("bundle/matrix.tsv"));
    assert!(
        !matrix
            .iter()
            .any(|row| row["mz"] == "300"
                && row["aligned_rt_seconds"].parse::<f64>().unwrap() < 70.0)
    );
    let conflict = table(&root.join("bundle/conflicts.tsv"))
        .into_iter()
        .find(|row| row["reason"] == "bridge")
        .unwrap();
    let edges: Vec<serde_json::Value> = serde_json::from_str(&conflict["edges"]).unwrap();
    assert_eq!(edges.len(), 2);
    assert!(
        edges
            .iter()
            .all(|edge| edge[3].as_f64().unwrap().abs() == 1.0)
    );
    assert_eq!(cell_at(root, "320", "56.5", "B")["area"], "162");
    assert_eq!(cell_at(root, "320", "92", "A")["area"], "162");
}

#[test]
fn measured_separation_recovers_two_doublet_peaks_without_assigning_a_lone_neighbor() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    target_fixture(
        root,
        &[
            ("A", vec![(300.0, 60, STRONG), (300.0, 68, STRONG)]),
            ("B", vec![(300.0, 61, STRONG), (300.0, 69, STRONG)]),
            ("C", vec![(300.0, 78, STRONG)]),
        ],
    );
    settings(root, |value| value["match_rt_seconds"] = 9.into());
    successful(root);
    let rows: Vec<_> = table(&root.join("bundle/matrix.detected.tsv"))
        .into_iter()
        .filter(|row| row["mz"] == "300")
        .collect();
    assert_eq!(rows.len(), 2);
    for apex in ["60.5", "68.5"] {
        let row = rows
            .iter()
            .find(|row| row["aligned_rt_seconds"] == apex)
            .unwrap();
        assert_eq!(
            (&row["area.A"][..], &row["area.B"][..], &row["area.C"][..]),
            ("162", "162", "")
        );
    }
}

#[test]
fn unplaced_spectra_remain_annotatable_without_becoming_quantitative_rows() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    manifest(&root.join("project"), &[("A", "sample"), ("B", "sample")]);
    for name in ["A", "B"] {
        let mut pulses = landmarks();
        pulses.extend([(320.0, 80, STRONG), (320.0, 100, STRONG)]);
        let mut fragments = vec![(80, 320.0, 901)];
        if name == "A" {
            pulses.extend([
                (300.0, 55, STRONG),
                (300.0, 65, STRONG),
                (520.0, 140, STRONG),
            ]);
            fragments.extend([(55, 300.0, 902), (65, 300.0, 903), (140, 520.0, 904)]);
        } else {
            pulses.push((300.0, 60, STRONG));
            fragments.push((60, 300.0, 905));
        }
        raw(
            &root.join(format!("volume/{name}.mzXML")),
            1,
            &pulses,
            None,
            &fragments,
        );
    }
    settings(root, |value| value["match_rt_seconds"] = 5.into());
    successful(root);
    let bundle = root.join("bundle");
    let unmatched = table(&bundle.join("unplaced_ms2.tsv"));
    let spectra = fs::read_to_string(bundle.join("unplaced_ms2.mgf")).unwrap();
    let quantitative = fs::read_to_string(bundle.join("batch_ms2.mgf")).unwrap();
    let rows = table(&bundle.join("matrix.tsv"));
    let seen: std::collections::BTreeSet<_> = unmatched
        .iter()
        .map(|row| row["unplaced_feature_id"].as_str())
        .collect();
    assert_eq!(seen.len(), 4);
    assert_eq!(spectra.matches("BEGIN IONS").count(), seen.len());
    assert_eq!(quantitative.matches("BEGIN IONS").count(), 1);
    for (name, seconds, reason, scan) in [
        ("A", "55", "duplicate_run", "902"),
        ("A", "65", "duplicate_run", "903"),
        ("B", "60", "duplicate_run", "905"),
        ("A", "140", "calibration", "904"),
    ] {
        let row = unmatched
            .iter()
            .find(|row| row["acquisition_id"] == name && row["raw_rt_seconds"] == seconds)
            .unwrap();
        assert_eq!(row["reason"], reason);
        let identifier = &row["unplaced_feature_id"];
        let header = format!("FEATURE_ID={identifier}\n");
        assert!(!quantitative.contains(&header));
        assert!(
            !rows
                .iter()
                .any(|other| other["batch_feature_id"] == *identifier)
        );
        let block = spectra
            .split("BEGIN IONS\n")
            .find(|block| block.starts_with(&header))
            .unwrap();
        assert!(block.contains(&format!("SCANS={scan}\n")));
        assert_eq!(
            serde_json::from_str::<Vec<String>>(&row["native_scan_ids"]).unwrap(),
            [scan]
        );
    }
}

#[test]
fn competing_primary_and_recovered_peaks_never_get_assigned_by_height() {
    for scenario in ["primary", "two_recoveries", "shared_recovery"] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let (first, second) = match scenario {
            "primary" => (
                vec![(300.0, 55, STRONG), (300.0, 65, STRONG)],
                vec![(300.0, 60, STRONG)],
            ),
            "two_recoveries" => (
                vec![(300.0, 60, STRONG)],
                vec![(300.0, 56, WEAK), (300.0, 64, [1.0, 8.0, 28.0, 8.0, 1.0])],
            ),
            _ => (
                vec![(300.0, 55, STRONG), (300.0, 65, STRONG)],
                vec![(300.0, 60, WEAK)],
            ),
        };
        target_fixture(root, &[("A", first), ("B", second)]);
        settings(root, |value| value["match_rt_seconds"] = 5.into());
        successful(root);
        if scenario == "primary" {
            assert!(
                table(&root.join("bundle/matrix.tsv"))
                    .iter()
                    .all(|row| row["mz"] != "300")
            );
            assert!(
                table(&root.join("bundle/conflicts.tsv"))
                    .iter()
                    .any(|row| row["reason"] == "duplicate_run")
            );
        } else {
            let times = if scenario == "two_recoveries" {
                vec!["60"]
            } else {
                vec!["55", "65"]
            };
            for time in times {
                let cell = cell_at(root, "300", time, "B");
                assert_eq!(
                    (cell["state"].as_str(), cell["area"].as_str()),
                    ("ambiguous", "")
                );
                let alternatives: Vec<serde_json::Value> =
                    serde_json::from_str(&cell["alternatives"]).unwrap();
                assert_eq!(
                    alternatives.len(),
                    if scenario == "two_recoveries" { 2 } else { 1 }
                );
            }
        }
    }
}

#[test]
fn missing_classifies_spikes_background_and_signals_below_the_declared_floor() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    target_fixture(
        root,
        &[
            ("A", vec![(300.0, 60, STRONG), (300.0, 80, STRONG)]),
            ("B", vec![(300.0, 60, [0.0, 0.0, 35.0, 0.0, 0.0])]),
            ("C", vec![(300.0, 60, [12.0; 5])]),
            ("D", vec![(300.0, 60, [1.0, 2.0, 8.0, 2.0, 1.0])]),
            ("E", vec![(300.0, 60, [0.0; 5]), (310.0, 62, WEAK)]),
            ("F", vec![(300.0, 60, [1.0, 3.0, 10.0, 3.0, 1.0])]),
        ],
    );
    successful(root);
    for (run, reason) in [
        ("B", "failed_shape"),
        ("C", "failed_shape"),
        ("D", "below_recovery_floor"),
        ("E", "below_recovery_floor"),
    ] {
        let cell = cell_at(root, "300", "60", run);
        assert_eq!(
            (
                cell["state"].as_str(),
                cell["reason"].as_str(),
                cell["area"].as_str()
            ),
            ("missing", reason, ""),
            "{run}"
        );
    }
    assert_eq!(cell_at(root, "300", "60", "F")["state"], "recovered");
    assert!(
        table(&root.join("bundle/matrix.tsv"))
            .iter()
            .all(|row| row["mz"] != "310")
    );
}

#[test]
fn absence_needs_a_sampled_range_or_a_declared_method_range() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    settings(root, |value| {
        value["coverage"]["mass_range"] = serde_json::Value::Null
    });
    let file = root.join("volume/D.mzXML");
    replace_text(
        &file,
        "msLevel=\"1\"",
        "msLevel=\"1\" startMz=\"50\" endMz=\"1000\"",
    );
    successful(root);
    assert_eq!(cell_at(root, "300", "60", "C")["state"], "unassessable");
    assert_eq!(cell_at(root, "300", "60", "D")["reason"], "no_signal");
}

#[test]
#[ignore = "materializes generated analytical standards in an explicitly named empty destination"]
fn export_generated_neutral_batch() {
    let destination = std::path::PathBuf::from(
        std::env::var_os("PICOTO_BATCH_FIXTURE_DIR")
            .expect("set PICOTO_BATCH_FIXTURE_DIR to a new directory"),
    );
    fs::create_dir(&destination).unwrap();
    primary_fixture(&destination);
    successful(&destination);
    assert_eq!(cell_at(&destination, "300", "60", "C")["area"], "33");
}

#[test]
fn one_failed_or_absent_held_out_check_withholds_only_its_interval() {
    for omit in [false, true] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        primary_fixture(root);
        let mut pulses: Vec<_> = [400.0, 420.0, 440.0, 460.0, 480.0]
            .into_iter()
            .zip([36, 80, 116, 136, 156])
            .filter(|(mass, _)| !omit || *mass != 420.0)
            .map(|(mass, time)| (mass, time, STRONG))
            .collect();
        pulses.extend([
            (300.0, 96, STRONG),
            (300.0, 126, STRONG),
            (300.0, 160, STRONG),
        ]);
        raw(&root.join("volume/B.mzXML"), 2, &pulses, None, &[]);
        successful(root);
        let evidence = provenance(root);
        assert_eq!(evidence["reference_acquisition"], "A");
        let selected =
            usize::try_from(evidence["calibration"]["selected"].as_u64().unwrap()).unwrap();
        let map = &evidence["calibration"]["candidates"][selected]["maps"][1];
        let reason = if omit {
            "no_internal_check"
        } else {
            "failed_check"
        };
        assert_eq!(
            map["rejected"][0],
            serde_json::json!([[36.0, 116.0], reason])
        );
        if !omit {
            assert_eq!(map["checks"][0]["residual"], 2.0);
        }
        assert_eq!(cell_at(root, "300", "60", "B")["reason"], "calibration");
        assert_eq!(cell_at(root, "300", "80", "B")["raw_rt_seconds"], "126");
        let traces = table(&root.join("bundle/traces.tsv"));
        let beyond = traces
            .iter()
            .find(|trace| {
                trace["acquisition_id"] == "B"
                    && trace["raw_rt_seconds"] == "160"
                    && trace["mz"] == "300"
            })
            .unwrap();
        let entries = table(&root.join("bundle/conflicts.tsv"));
        assert!(
            entries
                .iter()
                .filter(|entry| entry["reason"] == "calibration")
                .any(
                    |entry| serde_json::from_str::<Vec<serde_json::Value>>(&entry["members"])
                        .unwrap()
                        .iter()
                        .any(|member| member["acquisition_id"] == "B"
                            && member["trace_index"].as_u64().unwrap().to_string()
                                == beyond["trace_index"])
                )
        );
    }
}

#[test]
fn role_join_paths_raw_integrity_and_existing_outputs_fail_closed() {
    for (case, reason) in [
        ("traversal", "invalid relative raw_path"),
        ("duplicate_id", "duplicate acquisition_id"),
        ("duplicate_name", "duplicate acquisition filename"),
        ("duplicate_raw", "duplicate raw acquisition content"),
        ("bad_role", "unknown sample_type"),
        ("missing_join", "missing metadata"),
        ("duplicate_join", "duplicate metadata filename"),
        ("duplicate_scan", "duplicate native scan ID"),
        ("polarity", "declared polarity"),
        ("profile", "profile-mode"),
        ("bad_mass", "invalid base64"),
        ("existing", "output already exists"),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        primary_fixture(root);
        let file = root.join("volume/A.mzXML");
        let metadata = root.join("project/metadata.tsv");
        match case {
            "traversal" => settings(root, |value| {
                value["acquisitions"][0]["raw_path"] = "../volume/A.mzXML".into()
            }),
            "duplicate_id" => settings(root, |value| {
                value["acquisitions"][1]["acquisition_id"] = "A".into()
            }),
            "duplicate_name" => settings(root, |value| {
                value["acquisitions"][1]["filename"] = "A.mzXML".into()
            }),
            "duplicate_raw" => {
                fs::copy(&file, root.join("volume/B.mzXML")).unwrap();
            }
            "bad_role" => replace_text(&metadata, "A.mzXML\tsample", "A.mzXML\tinvalid"),
            "missing_join" => replace_text(&metadata, "A.mzXML\tsample\n", ""),
            "duplicate_join" => replace_text(
                &metadata,
                "A.mzXML\tsample\n",
                "A.mzXML\tsample\nA.mzXML\tQC\n",
            ),
            "duplicate_scan" => replace_text(&file, "num=\"21\"", "num=\"20\""),
            "polarity" => replace_text(&file, "polarity=\"+\"", "polarity=\"-\""),
            "profile" => replace_text(&file, "centroided=\"1\"", "centroided=\"0\""),
            "bad_mass" => replace_text(&file, "byteOrder=\"network\">", "byteOrder=\"network\">@"),
            "existing" => {
                fs::create_dir(root.join("bundle")).unwrap();
                fs::write(root.join("bundle/user-result"), b"keep").unwrap();
            }
            _ => unreachable!(),
        }
        let output = invoke(root);
        let diagnostic = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && diagnostic.contains(reason),
            "{case}: {diagnostic}"
        );
        if case == "existing" {
            assert_eq!(fs::read(root.join("bundle/user-result")).unwrap(), b"keep");
            assert_eq!(fs::read_dir(root.join("bundle")).unwrap().count(), 1);
        } else {
            assert!(!root.join("bundle").exists());
        }
    }
}

#[cfg(unix)]
#[test]
fn raw_volume_rejects_escape_and_alias() {
    for escape in [false, true] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        primary_fixture(root);
        let file = root.join("volume/B.mzXML");
        fs::rename(&file, root.join("outside.mzXML")).unwrap();
        let target = if escape {
            root.join("outside.mzXML")
        } else {
            root.join("volume/A.mzXML")
        };
        std::os::unix::fs::symlink(target, file).unwrap();
        let result = invoke(root);
        assert!(!result.status.success());
        let diagnostic = String::from_utf8_lossy(&result.stderr);
        assert!(
            diagnostic.contains(if escape {
                "raw_path outside root"
            } else {
                "duplicate raw acquisition content"
            }),
            "{diagnostic}"
        );
        assert!(!root.join("bundle").exists());
    }
}

#[test]
fn relocating_raw_and_permuting_inputs_preserves_all_scientific_joins() {
    use sha2::{Digest, Sha256};
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    successful(root);
    let original = provenance(root);
    fs::rename(root.join("bundle"), root.join("first")).unwrap();
    fs::rename(root.join("volume"), root.join("detached")).unwrap();
    settings(root, |value| {
        value["acquisitions"].as_array_mut().unwrap().reverse()
    });
    let metadata = root.join("project/metadata.tsv");
    let text = fs::read_to_string(&metadata).unwrap();
    let mut lines: Vec<_> = text.lines().collect();
    lines[1..].reverse();
    fs::write(metadata, lines.join("\n") + "\n").unwrap();
    let launch = || {
        Command::new(env!("CARGO_BIN_EXE_picoto"))
            .arg("batch")
            .arg(root.join("project/standards.json"))
            .arg(root.join("bundle"))
            .arg("--raw-root")
            .arg(root.join("detached"))
            .arg("--gap-fill")
            .env("RAYON_NUM_THREADS", "2")
            .output()
            .unwrap()
    };
    assert!(launch().status.success());
    let second = provenance(root);
    assert_eq!(original["batch_digest"], second["batch_digest"]);
    assert_eq!(original["clock_id"], second["clock_id"]);
    assert_ne!(original["metadata_sha256"], second["metadata_sha256"]);
    for (name, digest) in second["members_sha256"].as_object().unwrap() {
        let contents = fs::read(root.join("bundle").join(name)).unwrap();
        assert_eq!(contents, fs::read(root.join("first").join(name)).unwrap());
        assert_eq!(
            format!("{:x}", Sha256::digest(contents)),
            digest.as_str().unwrap()
        );
    }
    let matrix = table(&root.join("bundle/matrix.tsv"));
    let observations = table(&root.join("bundle/observations.tsv"));
    assert_eq!(matrix.len() * 5, observations.len());
    let mut unique = std::collections::HashSet::new();
    let mut measurements = std::collections::HashSet::new();
    for observation in &observations {
        let identifier = &observation["batch_feature_id"];
        let run = &observation["acquisition_id"];
        assert!(unique.insert((identifier, run)));
        let row = matrix
            .iter()
            .find(|row| row["batch_feature_id"] == *identifier)
            .unwrap();
        assert_eq!(row[&format!("area.{run}")], observation["area"]);
        if !observation["area"].is_empty() {
            assert!(measurements.insert((run, &observation["trace_index"])));
        }
    }
    fs::rename(root.join("bundle"), root.join("second")).unwrap();
    settings(root, |value| {
        value["max_check_residual_seconds"] = 1.5.into()
    });
    assert!(launch().status.success());
    assert_ne!(provenance(root)["batch_digest"], original["batch_digest"]);
}

fn mixed_mzml(path: &Path, pulses: &[Pulse]) {
    use base64::{Engine, engine::general_purpose::STANDARD};
    use std::fmt::Write;
    fn array(accession: &str, name: &str, values: impl Iterator<Item = f64>) -> String {
        let data = STANDARD.encode(values.flat_map(f64::to_le_bytes).collect::<Vec<_>>());
        format!(
            r#"<binaryDataArray encodedLength="{}"><cvParam cvRef="MS" accession="{accession}" name="{name}"/><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><binary>{data}</binary></binaryDataArray>"#,
            data.len()
        )
    }
    let mut spectra = String::from(
        r#"<spectrum index="0" id="optical" defaultArrayLength="0"><cvParam cvRef="MS" accession="MS:1000804" name="electromagnetic radiation spectrum"/></spectrum>"#,
    );
    for (index, seconds) in (20..=164).enumerate() {
        let mut peaks = vec![(900.0, 1.0)];
        for (mass, time, shape) in pulses {
            let delta = seconds - time;
            if (-2..=2).contains(&delta) {
                peaks.push((*mass, shape[usize::try_from(delta + 2).unwrap()]));
            }
        }
        peaks.sort_by(|first, second| first.0.total_cmp(&second.0));
        write!(spectra,r#"<spectrum index="{}" id="scan={seconds}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000294" name="mass spectrum"/><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/><cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{seconds}" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/></scan></scanList><binaryDataArrayList count="2">{}{}</binaryDataArrayList></spectrum>"#,index+1,peaks.len(),array("MS:1000514","m/z array",peaks.iter().map(|peak|peak.0)),array("MS:1000515","intensity array",peaks.iter().map(|peak|peak.1))).unwrap();
    }
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path,format!(r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="standards"><spectrumList count="146">{spectra}</spectrumList></run></mzML>"#)).unwrap();
}

#[test]
fn a_mixed_detector_mzml_preserves_raw_quantities_and_equal_stems_keep_separate_lineage() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    primary_fixture(root);
    successful(root);
    let original = provenance(root);
    let before = table(&root.join("bundle/matrix.tsv"));
    fs::rename(root.join("bundle"), root.join("first")).unwrap();
    let mut pulses = landmarks();
    pulses.push((300.0, 60, WEAK));
    mixed_mzml(&root.join("volume/right/standard.mzML"), &pulses);
    fs::create_dir(root.join("volume/left")).unwrap();
    fs::rename(
        root.join("volume/A.mzXML"),
        root.join("volume/left/standard.mzXML"),
    )
    .unwrap();
    let metadata = root.join("project/metadata.tsv");
    replace_text(&metadata, "A.mzXML", "standard.mzXML");
    replace_text(&metadata, "C.mzXML", "standard.mzML");
    settings(root, |value| {
        for (index, name, path) in [
            (0, "standard.mzXML", "left/standard.mzXML"),
            (2, "standard.mzML", "right/standard.mzML"),
        ] {
            value["acquisitions"][index]["filename"] = name.into();
            value["acquisitions"][index]["raw_path"] = path.into();
        }
    });
    successful(root);
    let after = table(&root.join("bundle/matrix.tsv"));
    assert_eq!(before.len(), after.len());
    for prior in before {
        let row = after
            .iter()
            .find(|row| {
                row["mz"] == prior["mz"] && row["aligned_rt_seconds"] == prior["aligned_rt_seconds"]
            })
            .unwrap();
        for column in ["area.A", "area.B", "area.C", "area.D", "area.E"] {
            if prior[column].is_empty() {
                assert!(row[column].is_empty());
            } else {
                assert!(
                    (row[column].parse::<f64>().unwrap() - prior[column].parse::<f64>().unwrap())
                        .abs()
                        < 1.0e-10
                );
            }
        }
    }
    let current = provenance(root);
    assert_ne!(
        original["sources"][2]["raw_sha256"],
        current["sources"][2]["raw_sha256"]
    );
    assert_eq!(
        original["sources"][0]["raw_sha256"],
        current["sources"][0]["raw_sha256"]
    );
    let recovered = cell_at(root, "300", "60", "C");
    assert_eq!(recovered["state"], "recovered");
    assert!((recovered["area"].parse::<f64>().unwrap() - 33.0).abs() < 1.0e-10);
    for run in ["A", "C"] {
        assert!(
            root.join(format!("bundle/runs/{run}/standard_features.tsv"))
                .is_file()
        );
    }
}

#[test]
fn alternative_centroid_continuations_do_not_disappear_after_the_first_claim() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    target_fixture(
        root,
        &[
            (
                "A",
                vec![
                    (300.0, 60, [2.0, 30.0, 0.0, 0.0, 0.0]),
                    (299.9975, 60, [0.0, 0.0, 100.0, 30.0, 2.0]),
                    (300.0025, 60, [0.0, 0.0, 50.0, 6.0, 1.0]),
                ],
            ),
            ("B", vec![(300.0, 60, STRONG), (300.0, 80, STRONG)]),
        ],
    );
    successful(root);
    let audit = table(&root.join("bundle/runs/A/A_features.tsv"));
    assert!(
        audit
            .iter()
            .any(|record| record["reason"] == "ambiguous_centroids" && record["area"].is_empty())
    );
    assert!(!table(&root.join("bundle/matrix.tsv")).iter().any(|row| {
        (row["mz"].parse::<f64>().unwrap() - 300.0).abs() < 0.01
            && row["aligned_rt_seconds"] == "60"
    }));
}

#[test]
fn a_blank_cannot_extend_the_only_reference_clock_past_nonblank_peer_support() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut reference = landmarks();
    reference.extend([(300.0, 60, STRONG), (300.0, 80, STRONG)]);
    let mut peer = landmarks();
    peer[1].1 = 57;
    let mut blank = landmarks();
    blank.push((300.0, 60, STRONG));
    clock_fixture(
        root,
        &[
            ("A", "sample", reference),
            ("B", "sample", peer),
            ("Z", "blank", blank),
        ],
    );
    successful(root);
    let evidence = provenance(root);
    assert_eq!(evidence["reference_acquisition"], "A");
    let matrix = table(&root.join("bundle/matrix.tsv"));
    assert!(
        !matrix
            .iter()
            .any(|row| row["mz"] == "300" && row["aligned_rt_seconds"] == "60")
    );
    let maps = &evidence["calibration"]["candidates"][0]["maps"];
    assert_eq!(
        maps[2]["segments"][0]["reference"],
        serde_json::json!([70.0, 110.0])
    );
}

/// Two displaced nine-scan injections with disjoint three-scan peaks and an optional enclosing trace.
fn marker_competition_fixture(root: &Path, include_broad: bool, narrow_count: usize) {
    use base64::{Engine, engine::general_purpose::STANDARD};
    use std::fmt::Write;

    manifest(&root.join("project"), &[("A", "QC"), ("B", "QC")]);
    settings(root, |method| {
        method["detector"]["min_height"] = 100000.0.into();
        method["recovery_min_height"] = 100000.0.into();
        method["max_anchor_shift_seconds"] = 10.0.into();
        method["max_interpolation_span_seconds"] = 80.0.into();
        method["match_rt_seconds"] = 2.25.into();
        method["max_check_residual_seconds"] = 2.25.into();
        method["coverage"]["max_scan_gap_seconds"] = 2.25.into();
        method["coverage"]["mass_range"] = serde_json::Value::Null;
    });
    let volume = root.join("volume");
    fs::create_dir(&volume).unwrap();
    let broad_heights = [
        1000., 30000., 60000., 100000., 200000., 100000., 60000., 30000., 1000.,
    ];
    for (shift, name) in [(0, "A"), (1, "B")] {
        let mut spectra = String::new();
        for (index, &broad_height) in broad_heights.iter().enumerate() {
            let mut peaks = Vec::<(f64, f64)>::new();
            if include_broad {
                peaks.push((100.0, broad_height));
            }
            if index / 3 < narrow_count {
                peaks.push((
                    [200., 300., 400.][index / 3],
                    [1000., 150000., 1000.][index % 3],
                ));
            }
            if peaks.is_empty() {
                peaks.push((900.0, 1.0));
            }
            let bytes: Vec<_> = peaks
                .into_iter()
                .flat_map(|(mass, height)| {
                    mass.to_be_bytes().into_iter().chain(height.to_be_bytes())
                })
                .collect();
            write!(spectra,r#"<scan num="{}" msLevel="1" centroided="1" polarity="+" startMz="50" endMz="1200" retentionTime="PT{}S"><peaks precision="64" byteOrder="network">{}</peaks></scan>"#,index+1,100+index+shift,STANDARD.encode(bytes)).unwrap();
        }
        fs::write(
            volume.join(format!("{name}.mzXML")),
            format!("<mzXML><msRun scanCount=\"9\">{spectra}</msRun></mzXML>"),
        )
        .unwrap();
    }
}

#[test]
fn broad_trace_cannot_mask_independent_calibration_landmarks() {
    let mut original_clock = None;
    for (broad, count, reverse_order) in [
        (true, 3, false),
        (false, 3, false),
        (true, 3, true),
        (true, 2, false),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        marker_competition_fixture(root, broad, count);
        if reverse_order {
            settings(root, |method| {
                method["acquisitions"].as_array_mut().unwrap().reverse()
            });
        }
        let output = invoke(root);
        let diagnostic = String::from_utf8_lossy(&output.stderr);
        if count == 2 {
            assert!(
                !output.status.success() && diagnostic.contains("insufficient_fit_pairs"),
                "{diagnostic}"
            );
            assert!(!root.join("bundle").exists());
            continue;
        }
        assert!(output.status.success(), "{diagnostic}");
        let evidence = provenance(root);
        assert_eq!(evidence["reference_acquisition"], "A");
        let calibration = &evidence["calibration"];
        let markers = calibration["markers"].as_array().unwrap();
        let roles: Vec<_> = markers
            .iter()
            .map(|marker| {
                (
                    marker["mass"].as_f64().unwrap(),
                    marker["fit"].as_bool().unwrap(),
                )
            })
            .collect();
        assert_eq!(roles, [(200.0, true), (300.0, false), (400.0, true)]);
        let map = &calibration["candidates"][0]["maps"][1];
        assert_eq!(
            map["segments"],
            serde_json::json!([{"raw":[102.0,108.0],"reference":[101.0,107.0]}])
        );
        assert_eq!(
            map["checks"],
            serde_json::json!([{"marker":1,"raw":105.0,"reference":104.0,"prediction":104.0,"residual":0.0}])
        );
        if broad {
            if let Some(clock) = &original_clock {
                assert_eq!(clock, &evidence["clock_id"]);
            } else {
                original_clock = Some(evidence["clock_id"].clone());
            }
        }
    }
}

#[test]
fn a_failed_compact_check_is_never_replaced_by_an_overlapping_passing_check() {
    for (include_compact, displacement) in [(true, 0), (true, 3), (false, 3)] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let runs: Vec<_> = [("A", 0), ("B", 1)]
            .into_iter()
            .map(|(name, shift)| {
                let mut pulses = vec![
                    (200.0, 30 + shift, STRONG),
                    (310.0, 50 + shift, STRONG),
                    (400.0, 70 + shift, STRONG),
                ];
                if include_compact {
                    let compact_apex = 50 + shift + if name == "B" { displacement } else { 0 };
                    pulses.push((300.0, compact_apex, [0.0, 2.0, 100.0, 2.0, 0.0]));
                }
                (name, "QC", pulses)
            })
            .collect();
        clock_fixture(root, &runs);
        let result = invoke(root);
        let diagnostic = String::from_utf8_lossy(&result.stderr);
        if include_compact && displacement != 0 {
            assert!(
                !result.status.success() && diagnostic.contains("failed_check"),
                "{diagnostic}"
            );
            assert!(!root.join("bundle").exists());
        } else {
            assert!(result.status.success(), "{diagnostic}");
            let evidence = provenance(root);
            let check = &evidence["calibration"]["markers"][1];
            assert_eq!(check["mass"], if include_compact { 300.0 } else { 310.0 });
            assert_eq!(check["fit"], false);
        }
    }
}

#[test]
fn common_elution_order_checks_an_otherwise_unbracketed_panel() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let standards = |shift| {
        let mut peaks = panel([400.0, 410.0, 420.0, 430.0], [45, 30, 75, 90], shift);
        peaks.extend([24, 60, 130].map(|time| (300.0, time + shift, STRONG)));
        peaks
    };
    clock_fixture(
        root,
        &[
            ("A", "sample", standards(0)),
            ("B", "sample", standards(2)),
            (
                "Z",
                "blank",
                panel([400.0, 410.0, 420.0, 430.0], [75, 105, 45, 30], 0),
            ),
        ],
    );
    successful(root);
    let evidence = provenance(root);
    assert_eq!(evidence["reference_acquisition"], "A");
    let calibration = &evidence["calibration"];
    let map = &calibration["candidates"][0]["maps"][1];
    assert_eq!(
        map["segments"],
        serde_json::json!([{"raw":[32.0,92.0],"reference":[30.0,90.0]}])
    );
    let checks: Vec<_> = map["checks"]
        .as_array()
        .unwrap()
        .iter()
        .map(|check| {
            (
                check["raw"].as_f64().unwrap(),
                check["residual"].as_f64().unwrap(),
            )
        })
        .collect();
    assert_eq!(checks, [(47.0, 0.0), (77.0, 0.0)]);
    assert_eq!(cell_at(root, "300", "60", "B")["raw_rt_seconds"], "62");
    let rows = table(&root.join("bundle/matrix.tsv"));
    assert_eq!(rows.iter().filter(|row| row["mz"] == "300").count(), 1);
    assert!(
        calibration["markers"]
            .as_array()
            .unwrap()
            .iter()
            .all(|marker| marker["mass"] != 300.0)
    );
}

#[test]
fn common_elution_order_never_replaces_a_failed_check_or_an_unresolved_isomer() {
    for (times, ambiguous, reason) in [
        ([47, 32, 82, 92], false, "failed_check"),
        ([47, 32, 77, 92], true, "insufficient_fit_pairs"),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let masses = if ambiguous {
            [400.0, 410.0, 400.0, 430.0]
        } else {
            [400.0, 410.0, 420.0, 430.0]
        };
        clock_fixture(
            root,
            &[
                ("A", "sample", panel(masses, [45, 30, 75, 90], 0)),
                ("B", "sample", panel(masses, times, 0)),
            ],
        );
        let output = invoke(root);
        let diagnostic = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success());
        assert!(diagnostic.contains(reason), "{diagnostic}");
        assert!(!root.join("bundle").exists());
    }
}

#[test]
fn an_unused_inner_knot_can_check_two_empty_adjacent_intervals_without_changing_neighbors() {
    for displacement in [0, 5] {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path();
        let standards = |shift, change| {
            let mut pulses: Vec<_> = [30, 90, 50 + change, 100, 70, 130, 110]
                .into_iter()
                .enumerate()
                .map(|(index, time)| (400.0 + 10.0 * index as f64, time + shift, STRONG))
                .collect();
            pulses.extend([40, 80, 145].map(|time| (300.0, time + shift, STRONG)));
            pulses
        };
        clock_fixture(
            root,
            &[
                ("A", "sample", standards(0, 0)),
                ("B", "sample", standards(2, displacement)),
            ],
        );
        successful(root);
        let evidence = provenance(root);
        let calibration = &evidence["calibration"];
        let candidate =
            &calibration["candidates"][calibration["selected"].as_u64().unwrap() as usize];
        let reference = candidate["reference"].as_u64().unwrap() as usize;
        let map = &candidate["maps"][1 - reference];
        let checks = map["checks"].as_array().unwrap();
        let reserved = checks
            .iter()
            .filter(|entry| entry["role"] == "reserved_for_this_map")
            .collect::<Vec<_>>();
        assert_eq!(reserved.len(), 1);
        assert_eq!(
            reserved[0]["residual"].as_f64().unwrap().abs(),
            f64::from(displacement)
        );
        let matrix = table(&root.join("bundle/matrix.tsv"));
        let targets: Vec<_> = matrix.iter().filter(|row| row["mz"] == "300").collect();
        assert_eq!(targets.len(), if displacement == 0 { 2 } else { 1 });
        assert!(
            targets
                .iter()
                .all(|row| row["area.A"] == "162" && row["area.B"] == "162")
        );
        assert!(
            targets.iter().any(
                |row| (79.0..83.0).contains(&row["aligned_rt_seconds"].parse::<f64>().unwrap())
            )
        );
        assert!(
            checks
                .iter()
                .filter(|entry| entry["role"].is_null())
                .all(|entry| entry["residual"] == 0.0)
        );
        if displacement != 0 {
            assert!(
                map["rejected"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|entry| entry[1] == "failed_check")
            );
        }
    }
}

#[test]
fn native_join_scores_competing_apices_without_landmarks_and_preserves_singletons() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    clock_fixture(
        root,
        &[
            (
                "A",
                "sample",
                vec![
                    (300.0, 60, STRONG),
                    (300.001953125, 70, STRONG),
                    (410.0, 115, STRONG),
                    (450.0, 90, STRONG),
                    (550.0, 80, STRONG),
                    (600.0, 50, STRONG),
                ],
            ),
            (
                "B",
                "blank",
                vec![
                    (300.001953125, 61, STRONG),
                    (410.0, 130, STRONG),
                    (450.00390625, 100, STRONG),
                    (550.0, 82, WEAK),
                    (600.005, 50, STRONG),
                ],
            ),
        ],
    );
    settings(root, |method| {
        method["match_rt_seconds"] = 10.into();
        method["match_ppm"] = 0.into();
        method["match_floor_da"] = 0.00390625.into();
    });
    let output = batch_command(root)
        .args(["--aligner", "join"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let bundle = root.join("bundle");
    let metadata = provenance(root);
    assert_eq!(metadata["aligner"], "join");
    assert!(metadata["calibration"].is_null() && metadata["reference_acquisition"].is_null());
    let detections: Vec<_> = table(&bundle.join("observations.tsv"))
        .into_iter()
        .filter(|cell| cell["state"] == "detected")
        .collect();
    assert_eq!(detections.len(), 10);
    assert!(
        detections
            .iter()
            .all(|cell| cell["aligned_rt_seconds"] == cell["raw_rt_seconds"]
                && cell["area"] == "162")
    );
    let feature = |name: &str, mass: f64, time: &str| {
        &detections
            .iter()
            .find(|cell| {
                cell["acquisition_id"] == name
                    && (cell["mz"].parse::<f64>().unwrap() - mass).abs() < 1e-7
                    && cell["raw_rt_seconds"] == time
            })
            .unwrap()["batch_feature_id"]
    };
    assert_eq!(
        feature("B", 300.001953125, "61"),
        feature("A", 300.001953125, "70")
    );
    assert_ne!(feature("B", 300.001953125, "61"), feature("A", 300.0, "60"));
    assert_eq!(feature("B", 450.00390625, "100"), feature("A", 450.0, "90"));
    assert_ne!(feature("B", 410.0, "130"), feature("A", 410.0, "115"));
    assert_ne!(feature("B", 600.005, "50"), feature("A", 600.0, "50"));
    let alternatives = table(&bundle.join("join-competition.tsv"));
    assert_eq!(alternatives.len(), 2);
    assert_eq!(
        alternatives
            .iter()
            .filter(|edge| edge["selected"] == "true")
            .count(),
        1
    );
    let primary = fs::read(bundle.join("matrix.tsv")).unwrap();
    fs::rename(&bundle, root.join("primary")).unwrap();
    let filled = batch_command(root)
        .args(["--aligner", "join", "--gap-fill"])
        .output()
        .unwrap();
    assert!(
        filled.status.success(),
        "{}",
        String::from_utf8_lossy(&filled.stderr)
    );
    assert_eq!(
        primary,
        fs::read(bundle.join("matrix.detected.tsv")).unwrap()
    );
    let recovery = table(&bundle.join("observations.tsv"))
        .into_iter()
        .find(|cell| cell["state"] == "recovered" && cell["mz"] == "550")
        .unwrap();
    assert_eq!(
        (
            &recovery["acquisition_id"][..],
            &recovery["raw_rt_seconds"][..]
        ),
        ("B", "82")
    );
}

const FAINT: [f64; 5] = [0.1, 1.5, 5.0, 1.5, 0.1];

fn blocks(text: &str) -> Vec<&str> {
    text.split_inclusive("END IONS\n\n").collect()
}

fn peak_lines(block: &str) -> Vec<&str> {
    block
        .lines()
        .filter(|line| line.starts_with(|first: char| first.is_ascii_digit()))
        .collect()
}

fn sha256(bytes: &[u8]) -> String {
    use sha2::Digest;
    format!("{:x}", sha2::Sha256::digest(bytes))
}

#[test]
fn paired_file_prefixes_each_representative_spectrum_with_its_local_isotope_block() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let spacing = 1.003_355;
    manifest(&root.join("project"), &[("A", "sample"), ("B", "sample")]);
    raw(
        &root.join("volume/A.mzXML"),
        1,
        &[
            (300.0, 60, STRONG),
            (300.0 + spacing, 60, FAINT),
            (350.0, 100, STRONG),
            (350.0 + spacing, 100, FAINT),
            (450.0, 130, STRONG),
        ],
        None,
        &[(60, 300.0, 901)],
    );
    raw(
        &root.join("volume/B.mzXML"),
        1,
        &[
            (300.0, 60, STRONG),
            (300.0 + spacing, 60, [0.1, 2.0, 8.0, 2.0, 0.1]),
            (350.0, 100, STRONG),
            (450.0, 130, STRONG),
        ],
        None,
        &[(100, 350.0, 902)],
    );
    let output = batch_command(root)
        .args(["--aligner", "join"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let bundle = root.join("bundle");
    let rows = table(&bundle.join("matrix.tsv"));
    assert_eq!(rows.len(), 3);
    let sources = [(300.0, "A", "60"), (350.0, "B", "100")];
    let source = |row: &std::collections::BTreeMap<String, String>| {
        let mass = row["mz"].parse::<f64>().unwrap();
        sources.iter().find(|(target, _, _)| *target == mass)
    };

    let mut expected = String::new();
    for row in &rows {
        let Some((_, run, _)) = source(row) else {
            continue;
        };
        let single = Command::new(env!("CARGO_BIN_EXE_picoto"))
            .arg(root.join(format!("volume/{run}.mzXML")))
            .arg(root.join("single"))
            .args(["--min-height", "40", "--max-ms2-rt-offset", "2"])
            .output()
            .unwrap();
        assert!(
            single.status.success(),
            "{}",
            String::from_utf8_lossy(&single.stderr)
        );
        let local = fs::read_to_string(root.join(format!("single/{run}_sirius.mgf"))).unwrap();
        assert_eq!(blocks(&local).len(), 2);
        expected.push_str(&local.replace(
            "FEATURE_ID=1\n",
            &format!("FEATURE_ID={}\n", row["batch_feature_id"]),
        ));
    }
    let paired = fs::read_to_string(bundle.join("batch_sirius.mgf")).unwrap();
    assert_eq!(paired, expected);

    let fragment_text = fs::read_to_string(bundle.join("batch_ms2.mgf")).unwrap();
    let fragment_blocks = blocks(&fragment_text);
    let paired_blocks = blocks(&paired);
    assert_eq!(paired_blocks.len(), 4);
    let ledger = table(&bundle.join("batch_sirius.tsv"));
    assert_eq!(ledger.len(), 2);
    for row in &rows {
        let identifier = &row["batch_feature_id"];
        let label = format!("FEATURE_ID={identifier}\n");
        let Some(&(mass, run, apex_scan)) = source(row) else {
            assert!(!paired.contains(&label));
            continue;
        };
        let position = paired_blocks
            .iter()
            .position(|block| block.contains(&label))
            .unwrap();
        let (survey, fragments) = (paired_blocks[position], paired_blocks[position + 1]);
        assert!(survey.contains("\nMSLEVEL=1\n"));
        assert!(fragments.contains(&label) && fragments.contains("\nMSLEVEL=2\n"));
        assert!(fragment_blocks.contains(&fragments));
        assert_eq!(
            peak_lines(survey),
            if mass == 300.0 {
                vec!["300.00000000 100.000", "301.00335500 5.000"]
            } else {
                vec!["350.00000000 100.000"]
            }
        );
        let record = ledger
            .iter()
            .find(|record| record["batch_feature_id"] == *identifier)
            .unwrap();
        assert_eq!(
            (
                &record["acquisition_id"][..],
                &record["local_feature_id"][..],
                &record["apex_scan_id"][..],
                &record["ms1_block_sha256"][..],
            ),
            (run, "1", apex_scan, &sha256(survey.as_bytes())[..])
        );
    }
    assert_eq!(
        provenance(root)["members_sha256"]["batch_sirius.mgf"],
        sha256(paired.as_bytes())
    );
}
