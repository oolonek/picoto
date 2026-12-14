use std::{collections::BTreeMap, fs, path::Path, process::Command};

use base64::Engine;

const SODIUM_MINUS_PROTON: f64 = 22.989_220_702 - 1.007_276_467;
const AMMONIUM_MINUS_PROTON: f64 = 18.033_825_553 - 1.007_276_467;
const GAUSSIAN: [f64; 9] = [1.0, 5.0, 20.0, 60.0, 100.0, 60.0, 20.0, 5.0, 1.0];
const NEAR_GAUSSIAN: [f64; 9] = [2.0, 6.0, 18.0, 55.0, 100.0, 65.0, 22.0, 6.0, 2.0];
const EARLY_SKEWED: [f64; 9] = [20.0, 50.0, 100.0, 90.0, 70.0, 55.0, 45.0, 30.0, 10.0];

struct Ion {
    mz: f64,
    /// Retention time in seconds of the scan holding the fifth shape point.
    centre: i32,
    shape: [f64; 9],
    scale: f64,
    ms2: bool,
}

fn encode(points: &[(f64, f64)]) -> String {
    let mut bytes = Vec::new();
    for &(mz, intensity) in points {
        bytes.extend_from_slice(&mz.to_be_bytes());
        bytes.extend_from_slice(&intensity.to_be_bytes());
    }
    base64::engine::general_purpose::STANDARD.encode(bytes)
}

/// Writes one MS1 scan per second and one MS2 scan right after the apex scan of each fragmented ion.
fn write_run(path: &Path, ions: &[Ion]) {
    let mut scans = String::new();
    let mut fragment_number = 1000;
    for second in 1..=80 {
        let mut peaks: Vec<(f64, f64)> = ions
            .iter()
            .filter_map(|ion| {
                let offset = usize::try_from(second - ion.centre + 4).ok()?;
                ion.shape
                    .get(offset)
                    .map(|relative| (ion.mz, relative * ion.scale))
            })
            .collect();
        peaks.sort_by(|left, right| left.0.total_cmp(&right.0));
        scans.push_str(&format!(
            r#"<scan num="{second}" msLevel="1" centroided="1" polarity="+" retentionTime="PT{second}S"><peaks precision="64" byteOrder="network">{}</peaks></scan>"#,
            encode(&peaks)
        ));
        for ion in ions.iter().filter(|ion| ion.ms2) {
            let apex = ion.centre - 4
                + i32::try_from(
                    ion.shape
                        .iter()
                        .enumerate()
                        .max_by(|left, right| left.1.total_cmp(right.1))
                        .unwrap()
                        .0,
                )
                .unwrap();
            if apex != second {
                continue;
            }
            fragment_number += 1;
            scans.push_str(&format!(
                r#"<scan num="{fragment_number}" msLevel="2" centroided="1" polarity="+" retentionTime="PT{second}.1S" collisionEnergy="25"><precursorMz precursorCharge="1">{}</precursorMz><peaks precision="64" byteOrder="network">{}</peaks></scan>"#,
                ion.mz,
                encode(&[(80.0, 10.0), (120.0, 25.0), (150.0, 50.0)])
            ));
        }
    }
    fs::write(
        path,
        format!(r#"<?xml version="1.0"?><mzXML><msRun>{scans}</msRun></mzXML>"#),
    )
    .unwrap();
}

fn table(path: &Path) -> Vec<BTreeMap<String, String>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap()
        .deserialize()
        .collect::<Result<_, _>>()
        .unwrap()
}

fn blocks(mgf: &str) -> Vec<&str> {
    mgf.split_inclusive("END IONS\n")
        .filter(|block| block.contains("BEGIN IONS"))
        .collect()
}

fn feature_at(list: &[BTreeMap<String, String>], mz: f64) -> &BTreeMap<String, String> {
    list.iter()
        .find(|row| (row["mz"].parse::<f64>().unwrap() - mz).abs() < 1e-6)
        .unwrap_or_else(|| panic!("no accepted feature at {mz}"))
}

#[test]
fn a_correlated_partner_in_one_injection_labels_the_ion_form() {
    let directory = tempfile::tempdir().unwrap();
    let raw = directory.path().join("run.mzXML");
    let output = directory.path().join("out");
    let ion = |mz, centre, shape, scale, ms2| Ion {
        mz,
        centre,
        shape,
        scale,
        ms2,
    };
    write_run(
        &raw,
        &[
            // A protonated ion whose sodium partner has no MS2.
            ion(300.0, 8, GAUSSIAN, 1000.0, true),
            ion(300.0 + SODIUM_MINUS_PROTON, 8, NEAR_GAUSSIAN, 100.0, false),
            // A lone ion keeps today's blocks.
            ion(400.0, 22, GAUSSIAN, 1000.0, true),
            // An ammonium partner that co-elutes but has another shape.
            ion(500.0, 36, GAUSSIAN, 1000.0, true),
            ion(
                500.0 + AMMONIUM_MINUS_PROTON,
                36,
                EARLY_SKEWED,
                100.0,
                false,
            ),
            // Partners that make one ion both a protonated and a sodiated form.
            ion(600.0, 50, GAUSSIAN, 1000.0, true),
            ion(600.0 + SODIUM_MINUS_PROTON, 50, NEAR_GAUSSIAN, 100.0, false),
            ion(600.0 - SODIUM_MINUS_PROTON, 50, NEAR_GAUSSIAN, 100.0, false),
            // Both ions of the pair are fragmented features.
            ion(700.0, 64, GAUSSIAN, 1000.0, true),
            ion(700.0 + SODIUM_MINUS_PROTON, 64, NEAR_GAUSSIAN, 300.0, true),
        ],
    );
    let result = Command::new(env!("CARGO_BIN_EXE_picoto"))
        .arg(&raw)
        .arg(&output)
        .args(["--mode", "both", "--min-height", "1000"])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );

    let list = table(&output.join("run_feature_list.tsv"));
    assert_eq!(list.len(), 6, "{list:?}");
    let expected = [
        (300.0, "[M+H]+"),
        (400.0, ""),
        (500.0, ""),
        (600.0, ""),
        (700.0, "[M+H]+"),
        (700.0 + SODIUM_MINUS_PROTON, "[M+Na]+"),
    ];
    for (mz, form) in expected {
        assert_eq!(feature_at(&list, mz)["ion_form"], form, "feature at {mz}");
    }

    for file in ["run_sirius.mgf", "run_ms2.mgf"] {
        let mgf = fs::read_to_string(output.join(file)).unwrap();
        for block in blocks(&mgf) {
            let pepmass = block
                .lines()
                .find_map(|line| line.strip_prefix("PEPMASS="))
                .unwrap()
                .parse::<f64>()
                .unwrap();
            let form = expected
                .iter()
                .find(|(mz, _)| (mz - pepmass).abs() < 1e-6)
                .unwrap()
                .1;
            let labels: Vec<_> = block
                .lines()
                .filter_map(|line| line.strip_prefix("ION="))
                .collect();
            if form.is_empty() {
                assert!(labels.is_empty(), "{file}: {block}");
            } else {
                assert_eq!(labels, [form], "{file}: {block}");
                assert!(
                    block.contains(&format!("CHARGE=1+\nION={form}\n")),
                    "{file}: {block}"
                );
            }
        }
    }

    let evidence = table(&output.join("run_ion_forms.tsv"));
    let rows_of = |mz: f64| -> Vec<&BTreeMap<String, String>> {
        let identifier = &feature_at(&list, mz)["feature_id"];
        evidence
            .iter()
            .filter(|row| &row["feature_id"] == identifier)
            .collect()
    };
    let protonated = rows_of(300.0);
    assert_eq!(protonated.len(), 1, "{evidence:?}");
    assert_eq!(protonated[0]["form"], "[M+H]+");
    assert_eq!(protonated[0]["partner_form"], "[M+Na]+");
    assert_eq!(protonated[0]["partner_feature_id"], "");
    assert_eq!(protonated[0]["shared_scans"], "9");
    assert_eq!(protonated[0]["evidence"], "supports");
    let pearson = protonated[0]["pearson_r"].parse::<f64>().unwrap();
    assert!((0.996..0.998).contains(&pearson), "{pearson}");
    assert!(
        protonated[0]["neutral_delta_da"]
            .parse::<f64>()
            .unwrap()
            .abs()
            < 1e-6
    );

    assert!(rows_of(400.0).is_empty());
    let reshaped = rows_of(500.0);
    assert_eq!(reshaped.len(), 1, "{evidence:?}");
    assert_eq!(reshaped[0]["partner_form"], "[M+NH4]+");
    assert_eq!(reshaped[0]["evidence"], "shape_conflict");
    assert_eq!(
        reshaped[0]["apex_delta_seconds"].parse::<f64>().unwrap(),
        2.0
    );

    let competing = rows_of(600.0);
    assert_eq!(competing.len(), 2, "{evidence:?}");
    assert!(competing.iter().all(|row| row["evidence"] == "ambiguous"));
    let mut forms: Vec<_> = competing.iter().map(|row| &row["form"][..]).collect();
    forms.sort_unstable();
    assert_eq!(forms, ["[M+H]+", "[M+Na]+"]);

    let sodiated = rows_of(700.0 + SODIUM_MINUS_PROTON);
    assert_eq!(sodiated.len(), 1, "{evidence:?}");
    assert_eq!(
        sodiated[0]["partner_feature_id"],
        feature_at(&list, 700.0)["feature_id"]
    );
    assert_eq!(sodiated[0]["form"], "[M+Na]+");
    assert_eq!(sodiated[0]["evidence"], "supports");
}
