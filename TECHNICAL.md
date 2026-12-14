# picoto technical guide

[Back to the picoto introduction](README.md).

## Processing raw files

From the flock directory containing all the sibling crates (for example, `/path/to/oolonek/isla-gabriola-flock`), replace the example input/output paths with your own paths before running these commands. Choose an output directory deliberately: a successful run **replaces existing outputs for its selected mode** for each processed file; other mode outputs remain untouched. Picoto extracts features independently from each centroided acquisition and writes a feature list, an acceptance/rejection audit, and derived spectra; an MS2 spectrum in an MGF output is not necessarily one unmodified instrument scan. See [Selection and provenance](#selection-and-provenance) for how scans are selected and combined.

```sh
cargo run --release --manifest-path picoto/Cargo.toml -- \
  /path/to/raw.mzXML /path/to/output
cargo run --release --manifest-path picoto/Cargo.toml -- \
  /path/to/raw-directory /path/to/output --jobs 2 --mode both
```

For a selected batch without copying raw files, create a UTF-8 text file at a path you choose, with one relative mzXML/mzML path per line, for example:

```text
pos/run.mzXML
neg/run.mzML
```

Then, from the flock directory, pass that file with `--files-from`:

```sh
cargo run --release --manifest-path picoto/Cargo.toml -- \
  /path/to/raw-directory /path/to/output --files-from /path/to/selected-files.txt --jobs 2
```

This option requires a directory input; only listed files are processed, using the same worker pool and mirrored output subpaths as recursive discovery. An empty list, duplicate paths (including aliases of one file), absolute or parent-traversing paths, invalid UTF-8, unsupported extensions, missing/non-file targets, and symlinks leading outside the input root are rejected before processing starts. Without `--files-from`, file and recursive-directory inputs behave as before.


A file or recursively searched directory is accepted. Directory subpaths are mirrored beneath the output directory; only `.mzXML` and `.mzML` files are processed. Output names for `run.mzXML` are `run_sirius.mgf` (default, paired MS1+MS2), `run_ms2.mgf` (`--mode ms2` or `--mode both`), `run_feature_list.tsv` (accepted features only, always), `run_ion_forms.tsv` (ion-form evidence, always), and `run_features.tsv` (acceptance/rejection audit, always). See [Ion forms](#ion-forms) for the `ION=` field and its evidence. `--mode ms2` produces MS2-only MGF rather than the paired file. Existing outputs for a selected mode are replaced after successful per-file processing; outputs from previously selected modes are left untouched. A file failure does not prevent other files completing, but the batch exits nonzero. Jobs bound simultaneous file processing (`--jobs 4` by default). A terminal progress bar and per-file feature counts are displayed.

Mixed-detector `mzML` files can contain wavelength spectra anywhere in the spectrum list. Picoto uses the measurement axis and spectrum type to distinguish them. A vendor scan ID alone does not identify the detector.

| Spectrum list input | Processing |
| --- | --- |
| A mass spectrum type, an m/z array or a nonzero MS level | Require a centroided MS1 or MS2 spectrum and read its peaks. |
| A wavelength spectrum type or wavelength array, with none of the mass evidence above | Count the record and skip its signal arrays without decoding them. |
| An unidentified record with no MS level | Reject the file. |
| An XML parsing error or a missing scan ID | Reject the file. |
| End of the spectrum list | Check the number of parsed records against the declared total, including optical records. |

The feature list defaults to `feature_id`, `mz`, `rt_seconds`, `peak_height`, `peak_area`, `isotope_peaks`, `quality_score`, and `ion_form`, which is always last and empty for an unlabelled feature. IDs match the accepted audit rows and MGF feature IDs. Height is the apex MS1 intensity; area is the trapezoidal integral of the traced MS1 intensity over retention time (intensity·seconds), **not** a MZmine area. `isotope_peaks` counts observed +1/+2/+3 isotope peaks at the apex (not the monoisotopic peak); `quality_score` is the detector's ranking heuristic, `ln(1 + apex / max(minimum traced intensity, 1)) × (1 + 0.2 × isotope_peaks)`, not a probability or identification confidence. The audit prints this score to three decimals, whereas the feature list retains full precision. MZmine reference tables use minutes for RT and a different peak-picker, so neither coordinates nor areas need match exactly. Add `--metrics data-points,fwhm` to include `ms1_data_points` (number of traced MS1 scans) and `fwhm_seconds` (linearly interpolated width at half height above the trace minimum). Either metric may be requested alone; FWHM is blank if either half-height crossing is absent. Every trace keeps its measured scan intensities for the ion-form check, and collecting FWHM also keeps their retention times, increasing memory use.

```sh
picoto/target/release/picoto /path/to/run.mzXML /path/to/output --metrics data-points,fwhm
```

## Selection and provenance

The mzXML reader streams base64 peak pairs (32/64-bit, uncompressed/zlib); `mzdata` streams mzML peak arrays. Profile or unknown-polarity scans are rejected, not silently centroided or relabeled. MS1 centroids are linked over successive scans using the larger of `--ppm 10` or `--absolute-mz 0.003` Da. Separate chromatographic apices at the same m/z can split at a valley (≤40% of the preceding apex followed by a ≥50% rise). The default gate requires `--min-scans 3`, `--min-height 100000`, an apex-to-minimum intensity ratio of `--min-contrast 3`, a rising and falling trace, and a matched MS2 with at least `--min-ms2-peaks 3` signals above 1% of its base peak. `--max-ms2-rt-offset 20` seconds restricts precursor matching around the feature apex. These are **heuristic defaults**, not a validated chemical identification or signal-to-noise estimate. Check the audit table and adjust for the instrument and samples.

The isotope/correlated-MS1 block contains the monoisotopic apex peak and observed +1/+2/+3 isotope peaks, if present. Missing isotopes do not reject a feature; their count increases the audit `quality_score`, a ranking heuristic (not a probability). The detector retains up to `--max-ms2-scans 8` candidates near the current apex **and** up to eight more from the most recent acquisition window; this protects a later apex from having its MS2 scans evicted by earlier high-scoring scans. Only spectra within `--max-ms2-rt-offset` of the final apex can be exported. Scans can merge only with matching precursor/charge/polarity, collision energy (within 1 eV when recorded), and fragment cosine similarity ≥0.7; fragment alignment uses the larger of 20 ppm or 0.005 Da and never collapses distinct peaks from the same scan. Otherwise the best scan by informative fragment count and intensity is used. Native scan IDs and rejection reasons are recorded in the TSV; MGF `SCANS` and `MERGED_SCANS` contain numeric scan identifiers when available. Collision energy is retained in MGF. The per-file audit includes candidate traces observed in at least two MS1 scans or with an MS2 assignment; isolated single-scan noise is omitted.

Processing uses streaming raw readers, active trace summaries, and a capped MS2 candidate list, not a copy of every input spectrum. Parallel memory still increases with `--jobs`, active chromatograms, accepted features, and audit/output buffers. Files are processed independently: a blank sample is **not** used to filter a biological sample. Feature count alone is not a quality metric; compare audit scores and chromatograms before interpreting biology.

`--jobs N` runs up to N separate raw files concurrently; it does not speed up a single file. Each worker owns an input reader, feature state, and temporary audit/list/MGF outputs in its destination directory. More jobs multiply peak memory use and simultaneous disk reads/writes; large chromatograms, many accepted features, and `--metrics fwhm` increase per-file memory, while `--mode both` stages two MGF files per input until publication. Start with the default `--jobs 4`; try 8 only when available memory and input/output storage throughput allow it, and budget these workers alongside other pipeline stages. The progress bar counts completed files, including failures. After all files finish, successes are printed in input order to stdout and failures in input order to stderr; the batch exits nonzero if any file failed.

## Ion forms

Picoto writes `ION=` with a SIRIUS ion name on both blocks of an accepted feature in `<stem>_sirius.mgf`, and on its block in `<stem>_ms2.mgf`, when another singly charged form of the same neutral co-elutes with it in the same injection. SIRIUS then computes that feature with the given ion form instead of its fallback adducts ([SIRIUS adduct handling](https://v6.docs.sirius-ms.io/adducts/)). A feature without such a partner carries no `ION=` field. The same evidence labels the local blocks that `picoto batch` copies.

Picoto tests every pair of different forms below for the polarity of the file, using the same table as [`picoto adducts`](#testing-adduct-pairs). SIRIUS reads `[M+NH4]+`, `[M+HCOO]-` and `[M+CH3COO]-` as `[M+H3N+H]+`, `[M+CH2O2-H]-` and `[M+C2H4O2-H]-`.

| Polarity | Forms |
| --- | --- |
| `positive` | `[M+H]+`, `[M+NH4]+`, `[M+Na]+`, `[M+K]+` |
| `negative` | `[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-` |

Either ion of a pair is a trace from the same detection with an apex of at least `--min-height` and at least `--min-scans` MS1 scans. It needs neither MS2 nor the contrast and rising-and-falling gates. A trace with contested centroids, or a batch trace with a scan lapse, is excluded. An accepted feature with a known precursor charge above one is never paired. The neutral masses of the two ions must agree within the larger of 0.002 Da and 5 ppm, and their apices within 2 seconds. Picoto then compares the two traces on their shared native MS1 scans with the `shared-core` rule of `picoto adducts`. At least five scans must be shared, two of them before both apices and two after, each ion must fall to half its height on each side, and at least 80% of the scans of the longer half-height core must be shared. A Pearson correlation of at least 0.85 supports the pair. These are the defaults of the within-sample feature-shape correlation in mzmine, which feeds its ion identity networking ([mzmine correlation grouping](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_ion_networking/metacorr/metacorr.html)). The shape gates admit weak partners whose tails are cut off by the centroiding floor, as long as both ions rise and fall through half height on the shared scans.

A feature is labelled when it has a supporting pair and neither ion of that pair claims two different forms or two different partners for one counterpart form. Such a pair is reported as `ambiguous` and gives no label. When both ions of a supporting pair are accepted features, both are labelled.

For example, in the ENPKG toy dataset ([Zenodo 10018590](https://doi.org/10.5281/zenodo.10018590), `VGF151_E05_pos.mzXML`, SHA-256 `103433dc0528c16f6180f8bf029d2a16b60e8b505eb5b885e415e523c324f19b`), feature 17 is scopolamine at m/z 304.1540 and 60.8 s, with an apex of 9.4e7. Its sodium partner at m/z 326.1363 is measured in five MS1 scans only, with its apex of 4.4e5 in the same scan. The detector rejects that trace as a feature because its apex is only 2.6 times its lowest point. On the five shared scans the Pearson correlation is 0.886, so feature 17 is labelled `[M+H]+`.

`<stem>_ion_forms.tsv` has one record per tested pair and accepted feature in it, sorted by feature. `feature_id` is the accepted feature and `form` its proposed form. `partner_feature_id` is empty when the partner is not an accepted feature. `partner_mz`, `partner_rt_seconds` and `partner_height` give the partner apex. `partner_form` is the partner's proposed form. `neutral_mass_da` is the feature's neutral estimate and `neutral_delta_da` the partner's estimate minus it. `apex_delta_seconds` is the absolute apex separation, `shared_scans` counts shared MS1 scans and `pearson_r` is empty when the shape is unassessable. `evidence` is `supports`, `ambiguous`, `shape_conflict` for a correlation below 0.85, or `insufficient_profile` for a shape that fails the coverage, flank or half-height gates. The `ion_form` column of the feature list holds the label.

A co-eluting compound that happens to differ by a form mass difference and has the same peak shape gets a wrong label. Other forms, in-source fragments, multimers and multiply charged ions are not tested.

## Terminal inspection and comparison

The static `picoto view chromatogram|spectrum|features|feature` commands use optional [xan](https://github.com/medialab/xan) for terminal plots (`cargo install xan`). `picoto view interactive` uses Ratatui/Crossterm instead, with **no xan requirement**; raw processing and feature selection remain pure Rust. Raw retention times, exported tables, and static plot coordinates use seconds; the interactive RT axis displays minutes by default. Supply both `--rt-start` and `--rt-end` (seconds) to limit a static chromatogram; XIC uses the larger of 10 ppm or 0.003 Da unless overridden.

```sh
picoto/target/release/picoto view chromatogram /path/to/raw.mzXML --kind tic
picoto/target/release/picoto view chromatogram /path/to/raw.mzXML --kind bpi
picoto/target/release/picoto view chromatogram /path/to/raw.mzXML --kind xic --mz 343.1548 --rt-start 220 --rt-end 290
picoto/target/release/picoto view spectrum /path/to/raw.mzXML --scan 2193
picoto/target/release/picoto view features /path/to/output/run_features.tsv --plot map
picoto/target/release/picoto view features /path/to/output/run_features.tsv --plot intensity
picoto/target/release/picoto view feature /path/to/raw.mzXML /path/to/output/run_features.tsv FEATURE_ID
picoto/target/release/picoto view interactive /path/to/raw.mzXML /path/to/output/run_features.tsv --kind xic --mz 343.1548
picoto/target/release/picoto view interactive /path/to/raw.mzXML /path/to/output/run_features.tsv --kind tic
picoto/target/release/picoto view interactive /path/to/raw.mzXML /path/to/output/run_features.tsv --feature-list /other/path/run_feature_list.tsv
picoto/target/release/picoto view interactive /path/to/raw.mzML --kind bpi
picoto/target/release/picoto view interactive /path/to/raw-dir /path/to/picoto-output-dir
picoto/target/release/picoto view interactive /path/to/raw-dir /path/to/top_n_root/N/picoto
picoto/target/release/picoto view interactive /path/to/raw-dir/batch/run.mzML /path/to/top_n_root/N/picoto/batch/run_features.tsv
picoto/target/release/picoto view interactive /path/to/raw-dir
```

The feature map shows accepted audit rows by retention time and m/z; the intensity plot shows their MS1 apex intensities. `view feature` prints audit details and plots a ±30 s XIC around its apex plus its first recorded selected MS2 scan. `view spectrum` accepts a numeric scan number or native scan ID. Use the audit `feature_id` for `view feature`, not an MGF ion-block index.

The interactive viewer draws Braille-resolution TIC, BPI, or XIC (use `--kind bpi` for BPI). Its chromatogram has a numeric RT axis in **minutes** by default; `u` toggles display to seconds without changing scan selection or extraction. Click a **◆ accepted-feature marker** to load its nearest-RT raw MS1 scan and selected raw MS2 scan; press `1`/`2` (or `m`) to switch the lower spectrum pane. MS2 metadata shows the selected raw scan's precursor m/z and its charge when present (otherwise `precursor unavailable`); the feature m/z is not substituted for a missing precursor. Clicking elsewhere on the chromatogram loads the nearest MS1 scan, without inventing an MS2 association. Strong spectrum peaks and the numeric m/z axis are labeled **below** the sticks. Click a drawn stick to show its exact m/z and generate the corresponding MS1 XIC in the upper chromatogram. XIC extraction sums matching centroids in each MS1 scan within the larger of 10 ppm or 0.003 Da (unless `--ppm`/`--absolute-mz` was set); accepted-feature markers update for that m/z, including ones outside the starting XIC. A clicked MS2 fragment can produce a flat XIC when no MS1 signal exists at its mass.

With **only a raw mzML/mzXML path**, the viewer finds a same-stem `*_features.tsv` beside the raw file and automatically loads the matching `*_feature_list.tsv` if present. It does not inspect Mato job configurations: to view output stored elsewhere, supply the exact audit TSV for a single raw file or the output directory as the second argument. For a Mato top-N run, use its `top_n_root/N/picoto` directory, preserving the raw directory's relative subpaths; for a single nested raw file, pass its exact `*_features.tsv` path. Without an audit, raw TIC/BPI/XIC and MS1 inspection still work without picked features. A supplied picoto-named audit or list from a **different raw stem** is ignored, and a warning appears in the viewer; a matching adjacent output is used when available. Names alone cannot prove the contents of renamed/custom TSV files belong to a raw file.

For a directory, the viewer finds mzXML/mzML files recursively and opens a **raw-file sidebar** (`g` shows/hides it). The optional second argument is an audit TSV for one file or an output directory whose relative subpaths match the raw directory; `--feature-list` likewise accepts a TSV for one file or a matching directory. Without an audit for a given raw file, TIC/BPI/XIC and nearest-scan MS1 still work, but accepted-feature markers, picked-feature details, and linked MS2 are unavailable. `n`/`b` move to the next/previous file; arrows or `j`/`k` select a sidebar row, Enter opens it, and mouse clicks open rows. Newly visited files become visible automatically. Each file has a distinct colored swatch and chromatogram: Space toggles the highlighted file in the sidebar (or click its checkbox), and `o` toggles the active file even with the sidebar closed. `f` switches the right pane to the active file's picked features; `g` returns to raw files. `q` or Esc closes an open sidebar before exiting.

The overlaid chromatograms share **RT and absolute-intensity axes**; they are not normalized or aligned across samples. Zoom/reset affects all visible traces. MS1/MS2 spectra, precursor metadata, and accepted-feature markers always belong to the **active** file; switching files clears its previous spectrum and pinned MS2 reference. Clicking the chromatogram inspects only the active file; show its trace before clicking. An exact-mass XIC recomputes visible files at the same m/z in the background, hiding stale traces until each result arrives. The first file loads before the viewer opens; other visited files are cached in memory.

Both MS1 and MS2 spectra emphasize peaks at **5% or more of the highest intensity in the visible m/z window**; weaker centroids remain in the raw data but are not drawn, labeled, or selected by mouse. Brighter green denotes stronger peaks. Press unshifted `h` to lower the display cutoff (5% → 1% → 0%, showing all nonzero peaks), or `l` to raise it (10% → 25%); the current percentage appears above the sticks. These keys work on Swiss French layouts where `[` and `]` may not register. Changing the cutoff does not change XIC extraction or feature picking. When multiple masses occupy one terminal column, the taller stick remains visible and a click selects the strongest peak at that column.

Spectrum sticks default to Unicode one-eighth-block heights (`▁`–`█`), giving **eight intensity steps per terminal row**. Press `v` to switch to the previous thin `│` sticks, and again to restore fractional bars; both styles use the same peak cutoff, m/z labels, and mouse selection. The fractional tip is clickable. This changes only display resolution, not centroid intensities; fractional (especially downward mirror) bars need a terminal font with Unicode block glyphs.

Press `i` to color **candidate isotope daughter peaks** magenta in either MS1 or MS2; press again to hide them. The detector's charge-one spacing rule matches the nearest peak at +1/+2/+3 × 1.003355 Da within max(10 ppm, 0.004 Da) of each candidate parent. Coincident masses are not chemical identifications, and this overlay neither assigns charge nor changes feature picking, XIC extraction, or exported isotope counts.

To compare two feature-associated MS2 scans, load the first spectrum and press `p` to **pin** it, then select another feature's MS2 (◆, `Tab`, or sidebar `s`). The pinned reference is above the center line and the current MS2 below it, each scaled to its own visible base peak on the **same m/z axis**. Wheel zoom affects both spectra; clicking a stick in either half extracts its exact-mass MS1 XIC. `1` temporarily shows MS1 without dropping the reference; `2` restores the comparison. Press `p` again to unpin. Spectrum and sidebar frames use rounded terminal borders.

Press `f` to show the accepted-feature list **on the right**, with the chromatogram above the spectrum on the left. Its table shows ID, m/z, RT in the current display unit, peak height (MS1 intensity), peak area, isotope-peak count, and quality score. Missing optional measurements appear as `-`; the row values are abbreviated to fit, while full TSV values (including optional `ms1_data_points` and `fwhm_seconds`) and the selected raw MS2 scan ID appear **below** the rows. The viewer discovers `run_feature_list.tsv` beside `run_features.tsv` automatically; `--feature-list PATH` overrides that location. A missing list does not prevent chromatogram/spectrum inspection: `f` reports how to provide it. A present list must have the same accepted IDs and coordinates as the audit before associating raw MS2 scans. The sidebar needs at least 80×20 terminal cells; narrowing the terminal hides it but leaves the plots available. The feature sidebar uses up to 50 columns to keep all seven values visible; close it with `f` for a wider plot. Left/right arrows or the mouse wheel over details scroll long records.

Click a different feature-table header to sort its column **ascending**; click the active header to reverse its direction. The sort column and arrow appear in the table border (ID starts ascending). Measurements sort numerically, not alphabetically; missing values stay last in either direction. Sorting keeps the current search filter and changes which row is selected; the detail pane, XIC, and MS2 actions follow the newly selected feature.

In the sidebar, press `/` and type a case-insensitive substring to search **every** TSV column; use `column:value` to search one named column, for example `mz:343.154`, `quality_score:8.9`, `ms1_data_points:49`, or `fwhm_seconds:2.268`. Results update as you type; Enter finishes editing, Esc stops editing, and `c` clears the filter. Up/down arrows or `j`/`k`, PageUp/PageDown, Home/End, and mouse clicks select a result. Enter or `x` extracts its full-precision MS1 XIC, focuses RT around its apex (±30 s), and shows nearest MS1; `s` or `2` loads its associated MS2. **The sidebar stays open** so you can compare features with the changing plots. Mouse clicks and wheel zoom on the left plots, `+`/`-` RT zoom, `h`/`l` intensity emphasis, `1` for MS1, and `m` for MS1/MS2 switching still work while it is open. `f`, Esc, or `q` closes only the sidebar; background readers keep input responsive.

With the sidebar closed, press `/` to enter a numeric exact-mass target (for example `343.15480712`), then Enter to extract its MS1 XIC without selecting a spectrum peak or using a mouse. Backspace edits; Esc cancels the entry without leaving the viewer. Invalid or nonpositive m/z remains editable. The typed m/z is the extraction center, **not** rounded or snapped to an observed peak; the existing ppm/absolute-Da tolerance still determines which raw MS1 centroids contribute. The full-precision target is shown in the chromatogram title.

Press `t` to leave an XIC and return to the **full chromatogram**: TIC by default, BPI if opened with `--kind bpi`, or TIC if opened with `--kind xic`. This restores the full retention-time range and recomputes enabled file overlays in the background; the selected spectrum stays available. `t` also cancels a still-pending XIC when the full trace is already shown. The key works with either sidebar open, except while entering a sidebar search.

Press `+`/`-` or scroll over the chromatogram to zoom retention time; scroll over the spectrum to zoom m/z around the cursor and resolve nearby peaks. `r` resets both zoom ranges without changing the current XIC. `Tab`/`Shift-Tab` cycle visible accepted features; right/left arrows also cycle them when the sidebar is closed. `q` or Esc exits when neither sidebar nor mass entry is active. Spectrum and chromatogram extraction run in separate background workers, so zoom/selection remains responsive while raw files are scanned; pending scan and chromatogram selections are coalesced and outdated results ignored. Rendering bounds dense chromatograms to screen-resolution buckets while preserving local intensity extrema. Large files may still take time to decode for each new spectrum or chromatogram, and the first chromatogram is loaded before the viewer opens. Interactive memory retains chromatograms and picked-feature metadata for visited files plus the selected MS1/MS2 scans, not every raw spectrum; it grows with files visited. A terminal with mouse-event support is needed to click peaks; keyboard controls, including exact-mass search, work without one.

The [six-file overlap plot](evaluation/coordinate-overlap.svg) and [quality-score distribution](evaluation/quality-distribution.svg) live in this repo. Regenerate them and the one-to-one comparison summary with `python3 picoto/evaluation/compare.py --reference-dir /path/to/msdata/processed --picoto-dir /path/to/picoto-output` (requires NumPy, SciPy, matplotlib). The script matches distinct features within `max(0.003 Da, 10 ppm)` and 15 s, with maximum matching cardinality followed by minimum coordinate error. MZmine is a comparator, **not** ground truth: extra picoto features require inspection, especially on blanks.

## Batch quantification

Use `picoto batch` to compare measured peak areas across centroided LC-MS acquisitions from one LC method and polarity. It detects peaks in each raw file and writes a feature table with a column for each acquisition. The default aligner maps apex times to a reference clock using shared landmarks.

```text
picoto batch MANIFEST OUTPUT --raw-root RAW_ROOT [--aligner calibrated|join] [--gap-fill]
```

`MANIFEST` is the method and acquisition list in `JSON`. `OUTPUT` is a new directory whose parent already exists. `--raw-root RAW_ROOT` is the required directory for the manifest's relative raw paths. `--aligner` defaults to `calibrated` and accepts `join` to compare native apex times directly. `--gap-fill` is off by default. It searches otherwise empty cells for measured peaks and also writes a detections-only matrix. `-h` or `--help` prints help.

From a checkout, this example generates five small centroided acquisitions, their manifest and metadata, and an expected gap-filled `standards-example/bundle`. It then runs the command into a separate directory. Both destination names must be unused. The fixture's thresholds apply to its generated peaks.

```sh
PICOTO_BATCH_FIXTURE_DIR="$PWD/standards-example" cargo test --locked -p picoto --test batch_cli export_generated_neutral_batch -- --ignored --exact
cargo run --locked -p picoto -- batch standards-example/project/standards.json standards-replay --raw-root standards-example/volume --gap-fill
```

### Manifest and metadata

For a hand-written manifest, use the following structure. Supply values for every field shown. `coverage.mass_range` can be omitted or set to `null` when no method range is available.

```json
{
  "schema_version": 1,
  "method": "standard LC method",
  "polarity": "positive",
  "metadata_path": "metadata.tsv",
  "acquisitions": [
    {"acquisition_id": "A", "filename": "A.mzXML", "raw_path": "positive/A.mzXML"},
    {"acquisition_id": "B", "filename": "B.mzXML", "raw_path": "positive/B.mzXML"}
  ],
  "detector": {
    "min_height": 40.0,
    "min_scans": 3,
    "min_contrast": 3.0,
    "ppm": 10.0,
    "absolute_mz": 0.003,
    "min_ms2_peaks": 3,
    "max_ms2_rt_offset": 2.0,
    "max_ms2_scans": 8
  },
  "match_ppm": 10.0,
  "match_floor_da": 0.003,
  "match_rt_seconds": 1.0,
  "max_anchor_shift_seconds": 60.0,
  "max_interpolation_span_seconds": 100.0,
  "max_check_residual_seconds": 1.0,
  "recovery_min_height": 10.0,
  "coverage": {"mass_range": [50.0, 1000.0], "max_scan_gap_seconds": 2.0}
}
```

`schema_version` must be `1`. `method` is a nonempty LC method label, and `polarity` must be `positive` or `negative`. `acquisitions` must be nonempty. Use unique `acquisition_id` values made of ASCII letters, digits, dots, underscores or hyphens and exclude `.` and `..`. Each `raw_path` must identify a `.mzML` or `.mzXML` file under `--raw-root` without parent traversal or a symlink escape. `filename` must exactly match the last component of `raw_path`. Filenames and raw file contents must be unique within the manifest. Raw files from separate subdirectories can share a stem if their full filenames differ.

A relative `metadata_path` is resolved beside the manifest. Make a tab-separated table with headers `filename` and `sample_type`, one row per selected filename, and the exact role `sample`, `QC` (quality control), or `blank`. Additional columns and rows for unselected filenames are allowed. For the manifest above the metadata is as follows, with literal tabs between fields.

```tsv
filename	sample_type
A.mzXML	sample
B.mzXML	QC
```

`detector.min_height` is the primary apex threshold in native intensity units. `detector.min_scans` counts contributing MS1 scans and must be at least three. `detector.min_contrast` sets the minimum ratio of apex intensity to the lowest measured trace intensity, with the denominator floored at one native intensity unit. `detector.ppm` and `detector.absolute_mz` set the relative (ppm) and absolute (Da) mass tolerances for detection, using the larger bound. `detector.min_ms2_peaks` counts positive peaks at or above 1% of the MS2 base peak. `detector.max_ms2_rt_offset` limits the offset in seconds used for MS2 matching and for final selection around the apex. `detector.max_ms2_scans` is the candidate budget for each of two retention windows, one near the current apex and one for recent scans. Either window can keep a scan, so the exported local block can have more contributors than the budget. Both MS2 counts must be positive integers.

`match_ppm` (ppm) and `match_floor_da` (Da) set the cross-acquisition mass tolerance. Calibrated grouping and gap filling use the larger of the floor and the relative tolerance at the mean m/z of the two peaks. The [join aligner](#native-time-join-aligner) uses the candidate m/z for its initial assignments. Both settings are nonnegative, at least one must be positive, and the ppm value must be less than one million. `match_rt_seconds` is the apex matching tolerance in seconds. `max_anchor_shift_seconds` limits raw-to-reference landmark displacement, `max_interpolation_span_seconds` bounds a fitted interval on either clock, and `max_check_residual_seconds` bounds the error at an independent check. All three are in seconds. `recovery_min_height` is a native intensity threshold no greater than `detector.min_height`. `coverage.max_scan_gap_seconds` limits the elapsed time between successive MS1 scans. `coverage.mass_range` is a fallback lower and upper acquired m/z bound when an MS1 scan has no recorded acquisition window. Its lower bound must be nonnegative and smaller than the upper bound. All numerical settings must be finite. Unless a zero is explicitly allowed, thresholds, tolerances and limits must be positive.

### Detection and calibrated reference clock

Picoto traces MS1 centroids separately in each acquisition on its native time axis. A primary MS1 peak must reach the height, scan-count and contrast thresholds, and the apex must be higher than both ends of its trace. Primary batch detection does not require MS2. The per-acquisition accepted feature list and its MS2 export require a matched spectrum, as described in [Selection and provenance](#selection-and-provenance). Quantification uses the trapezoidal area over measured trace points, in native intensity·seconds. An interrupted or contested trace supplies no quantitative integral.

Candidate clock landmarks come from primary nonblank peaks. Each landmark family needs at least two injections, exactly one peak per represented injection, pairwise mass and compatible known charge, and no contested centroids or scan lapse. The clock ranks families by the smaller of their `sample` and `QC` counts capped at two each, then by shortest maximum native trace duration, then by larger membership, median m/z and source order. If a family touches a selected trace interval in any shared injection, it is excluded as the same elution event. The remaining families alternate between fit and held-out check in mass order. When the mass split brackets no check in the first nonblank acquisition, a complete panel with identical strict elution order across every nonblank injection can instead bracket checks in elution order. A blank can receive a unique matching trace for an established landmark, subject to one trace per landmark and all-member mass and charge agreement. It cannot establish a landmark or a reference.

Each potential reference gets direct maps from the other injections. Picoto interpolates linearly between consecutive fit apices with increasing times on both axes. If fit order crosses, it rejects the map when the undisplaced subset still crosses or fewer than two undisplaced fits remain. Intervals touching a disputed displaced landmark on either axis are withheld, as are intervals with an over-shifted endpoint or excessive span. For sparse panels, the middle of three consecutive fit apices can be held out for one map if the triple is ordered, shifts and combined span are within bounds, and neither axis touches a disputed landmark or scheduled check across the full span. This reservation is made before measuring residuals. The two outer fits predict the middle apex without using it to fit the interval.

A fitted interval needs an internal check. Every check that lies inside on either axis must lie strictly inside on both axes and satisfy the shift and residual limits. A missing or failed check withholds that interval. Nothing is extrapolated beyond checked ranges. The reference's own clock is supported only over the union of its checked nonblank peer ranges, and blank maps are restricted to that same support. Candidates are ranked by number of supported comparison acquisitions, then total supported native seconds, then acquisition ID. Comparison uses `sample` when present and `QC` otherwise. A viable `QC` reference can be chosen over the best viable sample reference only if it preserves all checked sample windows and adds coverage. With fewer than two nonblank injections or no viable reference, the command exits with `no_valid_reference`.

### Rows, recovery and spectra

In `calibrated` mode, Picoto links primary peaks from different acquisitions when their mapped apices are within `match_rt_seconds`, their m/z values match, and their charges agree where both are known. Each quantitative group must be pairwise compatible, contain at most one peak per acquisition, and contain no contested trace. A supported singleton can form a row. If a linked group has duplicate acquisitions, it can be split into disjoint measured elution envelopes where each trace's full interval is checked and the envelopes remain disjoint after extending both ends by `max_check_residual_seconds`. A split part still needs all pairwise links and at least two members. A lone neighbor in such a split stays unplaced. Unsupported and conflicting placements are recorded in `conflicts.tsv`. Row coordinates are the median member m/z and median mapped apex time.

With `--gap-fill`, an empty cell is searched using the common mass and apex bounds of the primary members. In `calibrated` mode those bounds are mapped back to native time. Recovery needs a single shaped, nonprimary and uncontested trace, compatible with every primary member and claimed by only one row. The full measured trace must have enough MS1 scans, no sampling lapse, and acquired mass coverage for the target bounds. In `calibrated` mode it also needs clock support. Picoto integrates the complete native trace, including its measured flanks. For absence, it checks the combined primary trace envelope extended by `match_rt_seconds`, requiring the full search to be checked when using a reference clock. The native interval must be bracketed and contain at least `detector.min_scans` MS1 scans. Every scan through the bracketed interval must cover the target mass bounds, using recorded windows when available and `coverage.mass_range` otherwise.

| `state` | Interpretation |
| --- | --- |
| `detected` | A primary measured area, with `reason` set to `primary_ms1`. |
| `not_searched` | Empty cell with gap filling disabled, reported as `gap_filling_disabled`. |
| `recovered` | An exclusively assigned measured area, reported as `targeted_ms1`. |
| `missing` | A covered search with `no_signal`, `below_recovery_floor` or `failed_shape`, classified from raw centroids in the search window. |
| `unassessable` | Unchecked time or inadequate sampling or mass coverage, reported as `calibration` or `coverage`. |
| `ambiguous` | `competing_traces` marks multiple alternatives, a trace claimed by several rows, or a sole trace that is primary or contested. `incompatible_recoveries` marks otherwise recoverable traces that disagree across acquisitions. |

Only `detected` and `recovered` cells carry areas. Gap filling preserves primary areas and row IDs. It creates no rows, estimates no missing values, and adds no MS2 support. A `missing` call describes a search at the declared thresholds, without establishing chemical absence.

For each row with MS2, Picoto copies the first available local block in acquisition-ID order into `batch_ms2.mgf`, changing only `FEATURE_ID` to the batch row ID. It does not merge spectra across acquisitions. The local block can combine compatible native MS2 scans from its own acquisition. `spectra.tsv` records contributors from all linked local blocks, including blocks that were not chosen. A locally accepted feature excluded from the matrix keeps its spectrum in `unplaced_ms2.mgf` with a separate ID, so it can be inspected without a quantitative row.

`batch_sirius.mgf` offers the same rows to SIRIUS as pairs. Each copied MS2 block follows the MS1 block of the local feature it came from, and both carry the batch row ID. The MS1 block holds the monoisotopic peak and any observed +1, +2 and +3 isotope peaks from that feature's apex scan, as in the single-acquisition paired output. A feature with no observed isotope peak contributes its monoisotopic peak alone. Rows without MS2 are absent. `batch_sirius.tsv` names the acquisition and apex scan behind each MS1 block.

### Native-time join aligner

Use `--aligner join` when matching native apex times is appropriate for the LC method. It fits no reference clock and does not require a minimum number of nonblank injections or a landmark panel. For example, after generating the batch fixture above, run the following into an unused directory.

```sh
cargo run --locked -p picoto -- batch standards-example/project/standards.json standards-join --raw-root standards-example/volume --aligner join --gap-fill
```

Each round uses the acquisition with the most unassigned eligible primary peaks, breaking ties by acquisition ID. Each of its peaks seeds a row. Traces with a sampling lapse or contested centroids are excluded and recorded in `conflicts.tsv`. For each other acquisition independently, candidate peaks must match a fixed seed within `match_rt_seconds` and the larger of `match_floor_da` or `match_ppm` at the candidate's m/z. Within each bound, distance scores linearly from one at the center to zero at the edge. The score is `(3 × mass agreement + time agreement) / 4`. Picoto assigns the highest-scoring pairs first, breaks ties by seed then candidate acquisition and trace index, and uses each seed slot and candidate only once per comparison. The seed remains fixed as other acquisitions are matched. Unassigned peaks can seed later rounds, so even a peak with no match can form a singleton. Initial placements compare each member to its seed, without member-to-member or charge checks.

Matrix `mz` and `aligned_rt_seconds` are arithmetic means of the members' measured m/z and native apex times. In `observations.tsv`, `aligned_rt_seconds` is the injection's native apex time. Gap filling searches in native seconds and still requires an exclusive trace, agreement with every primary member on mass and apex time, and full measured sampling and mass coverage. `--aligner join` does not correct drift. Drift beyond the tolerance can split an analyte into several rows, and nearby isomers inside the tolerance can compete for the same row.

`join-competition.tsv` reports each candidate pair in a contested assignment when either endpoint has more than one option in that injection. Fields are one-based `round`, `seed_acquisition_id`, `seed_trace_index`, `candidate_acquisition_id`, `candidate_trace_index`, the unitless `score`, and `selected`. In `provenance.json`, `aligner` is `join`, `join_weights` records weights `mz` and `retention_time`, and `reference_acquisition`, `reference_type`, and `calibration` are `null`. `clock_id` identifies the native-time axis and the acquisitions. In `calibrated` mode `join_weights` is `null` and no competition table is written.

### Batch output bundle

The following tables are tab separated. Retention times and offsets are in seconds, m/z values use the raw mass-to-charge scale, height and fragment intensity are in native intensity units, and area is in intensity·seconds. An empty field means the value is unavailable. In trace references `run_index` and `trace_index` start at zero, `audit_record` and `local_feature_id` start at one, and raw centroid ordinals start at zero in original scan order.

| File | Fields |
| --- | --- |
| `matrix.tsv` | `batch_feature_id`, row `mz`, `aligned_rt_seconds` on the selected time axis, and `area.<acquisition_id>` for each acquisition in ID order. |
| `matrix.detected.tsv` | With `--gap-fill` only. Same fields and rows as `matrix.tsv`, with only primary areas populated. |
| `observations.tsv` | One record per row and acquisition. `batch_feature_id`, `acquisition_id`, `clock_id`, `state`, `reason`, measured `mz`, `raw_rt_seconds` and `aligned_rt_seconds` at the apex, `height`, `area`, `trace_index`, `audit_record`, `local_feature_id`, `first_scan_id`, `apex_scan_id`, `last_scan_id`, `first_rt_seconds`, `last_rt_seconds`, `ms1_data_points` (count), `search_mz_min`, `search_mz_max`, `search_rt_min`, `search_rt_max` (native search-envelope bounds when available), and `alternatives` (`JSON` array of trace references with zero-based `run` and `trace`). |
| `traces.tsv` | Native traces at or above `recovery_min_height` that pass the shape gate or are flagged as interrupted or contested. Traces with fewer than two contributing scans and no matched MS2 are skipped. Fields are `acquisition_id`, `run_index`, `trace_index`, `audit_record`, `local_feature_id`, `mz`, `raw_rt_seconds` at the apex, `first_scan_id`, `apex_scan_id`, `last_scan_id`, `first_rt_seconds`, `last_rt_seconds`, `height`, `area`, `scan_lapse`, `contested`, and `contributors` (`JSON` pairs of native scan ID and original centroid ordinal). |
| `conflicts.tsv` | `reason` is `scan_lapse`, `calibration`, `duplicate_run`, `bridge`, `contested`, `no_supported_partner`, or `competing_recovery`. `members` are `JSON` trace references with `acquisition_id`, `trace_index`, `first_scan_id`, `first_centroid_ordinal`, and `audit_record`. `edges` are `JSON` arrays holding two trace references with `run` and `trace`, followed by the second trace's m/z and aligned time minus the first's in Da and seconds, respectively. |
| `spectra.tsv` | One record per contributing native scan. `batch_feature_id`, `acquisition_id`, `trace_index`, `audit_record`, `local_feature_id`, bundle-relative `source_mgf`, `source_block_ordinal` (one-based), `source_offset` and `source_bytes` (byte offset and length), `source_sha256` of the local block, `contributor_ordinal` (one-based), `native_scan_id`, `selected_for_batch`, and `batch_block_sha256` of the rewritten block when selected. |
| `batch_sirius.tsv` | One record per row in `batch_sirius.mgf`. `batch_feature_id`, then `acquisition_id`, `trace_index`, `audit_record` and `local_feature_id` of the feature that supplied both blocks, `apex_scan_id` of the MS1 scan its isotope peaks were read from, and `ms1_block_sha256` of the rewritten MS1 block. |
| `unplaced_ms2.tsv` | `unplaced_feature_id`, `acquisition_id`, `local_feature_id`, `audit_record`, `trace_index`, primary placement `reason` from `conflicts.tsv` (excluding `competing_recovery`), `mz`, `raw_rt_seconds` at the apex, `height`, `area`, `source_mgf`, `source_offset`, `source_bytes`, `source_sha256`, `native_scan_ids` (`JSON` array), and `unplaced_block_sha256` of the rewritten block. |
| `runs/<acquisition_id>/<stem>_features.tsv` | Per-acquisition detector audit. `feature_id`, `mz`, `rt_seconds`, `apex_intensity`, `apex_to_baseline` (ratio), `ms1_scans` (count), `area`, `isotope_peaks` (count), `quality_score` (ranking score), `status`, `reason`, `ms2_scan_ids` (comma-separated), `ms2_quality` (ranking score), and `collision_energy` as read from the raw metadata. For an accepted trace, both `status` and `reason` are `accepted`. For a `rejected` trace, `reason` is the first applicable value from `scan_lapse`, `ambiguous_centroids`, `too_few_ms1_scans`, `low_ms1_height`, `no_chromatographic_peak`, and `no_matched_ms2`, in that order. |
| `runs/<acquisition_id>/<stem>_feature_list.tsv` | Accepted local MS2-linked features. `feature_id`, `mz`, `rt_seconds`, `peak_height`, `peak_area`, `isotope_peaks`, `quality_score`, `ms1_data_points`, and `ion_form`. |
| `runs/<acquisition_id>/<stem>_ion_forms.tsv` | Ion-form evidence of the local features, with the fields described in [Ion forms](#ion-forms). |
| `runs/<acquisition_id>/<stem>_ms2.mgf` | Local MS2 blocks, with the local `FEATURE_ID`. |
| `batch_ms2.mgf`, `unplaced_ms2.mgf` | The copied blocks, with `FEATURE_ID` set to the matrix ID or unplaced ID respectively. |
| `batch_sirius.mgf` | For each block in `batch_ms2.mgf`, the MS1 isotope block of the same local feature followed by that MS2 block, both with `FEATURE_ID` set to the matrix ID. |

Each MS2 block has `BEGIN IONS` and `END IONS` delimiters, a `TITLE` containing the filename and local feature identity, `PEPMASS` (feature m/z), `CHARGE` (magnitude and polarity, with magnitude one if absent), `RTINSECONDS` (native feature apex), `MSLEVEL`, and `FILENAME`. It carries `ION` when the local feature has an [ion form](#ion-forms). It can carry the numeric `SCANS` and `MERGED_SCANS` fields and `COLLISIONENERGY` as read from the raw metadata. Each peak line gives fragment m/z and intensity.

Each MS1 block shares the delimiters, `TITLE`, `PEPMASS`, `CHARGE`, `ION`, `RTINSECONDS`, `MSLEVEL` and `FILENAME` fields of its MS2 partner, and adds `SPECTYPE=CORRELATED MS` and `SCANS=-1`. Each peak line gives the m/z and intensity of one isotope peak in the apex scan.

`provenance.json` records `schema_version`, `picoto_version`, `algorithm_sha256` of the implementation sources, `cargo_lock_sha256` of the dependency lockfile, `batch_digest`, `clock_id`, `aligner`, `reference_acquisition`, `reference_type`, `metadata_sha256`, `scientific_settings` (the manifest settings without `metadata_path` and `acquisitions`), and `gap_filling`. `sources` records `acquisition_id`, `filename`, `raw_path`, `raw_sha256`, and `sample_type` in acquisition-ID order. `counts_by_run` is an array in the same order, with one object per acquisition and counts only for states present. `indexing` describes numbering conventions and `members_sha256` maps relative output paths to hashes, excluding `provenance.json` itself. Feature IDs (`BF1-…` for matrix rows, `UF1-…` for unplaced spectra) contain the batch digest. Use them to relate files within a bundle. They are not compound identifiers or guaranteed to persist across builds.

Within `calibration`, `selection_rule` is `shared_role_priority_then_shortest_max_native_duration_v1`, `selected` indexes `candidates`, `markers` lists `mass`, `fit`, and `members` by acquisition (with `null` for an absent member), and `excluded` records landmark `reason` and `members`. Landmark exclusions use `not_shared`, `nonunique_or_interrupted`, `mass_chain_or_charge`, or `shared_elution_event`. Each candidate records its zero-based `reference` acquisition index, `maps`, `windows` (checked native ranges per acquisition), `supported_runs` (count) and `duration` (summed supported seconds). Each map has `segments` with `raw` and `reference` ranges, `checks` with zero-based `marker` and times `raw`, `reference`, `prediction` and signed `residual`, and `rejected` pairs of a native range and reason. Rejection codes are `insufficient_fit_pairs` (range `[0, 0]`), `nonmonotone`, `insufficient_undisplaced_fits`, `anchor_shift`, `displaced_anchor_region`, `interpolation_span`, `no_internal_check`, `failed_check`, and `reference_without_peer_support`. A sparse check has `role` set to `reserved_for_this_map`. Landmark `members` use the zero-based `run` and `trace` convention.

The command rejects an existing output, malformed or out-of-scope inputs, and a raw file that no longer matches its initial hash after detection or before publication. Within an acquisition, native scan IDs must be unique and times must be finite and nonnegative, with MS1 times strictly increasing. Mass spectra must be centroided and match the declared polarity. Invalid centroids or MS1 acquisition windows also cause an error. Picoto stages the bundle beside the destination. On Linux, Android, Apple targets and Redox, publication uses an atomic directory rename that fails if the destination exists. Windows uses a plain directory rename after the initial absence check. Publication fails on other targets. The command leaves the raw files unchanged. It supplies no blank subtraction, intensity normalization, concentration calibration or compound identification. A successful reference only supports the checked windows described in the provenance, and the generated fixture does not establish suitability for another LC method.

On a terminal, standard error shows the processing stage and completed acquisitions where a total is known. With redirected standard error, the progress display is suppressed.

## Additional MS2 evidence

Use `picoto ms2-evidence` after `picoto batch` on known data-dependent acquisitions (DDA). It links additional original fragmentation scans to primary detections and can extend the batch spectrum collection for annotation. It does not redetect peaks, change areas or infer compound identity.

```text
picoto ms2-evidence BUNDLE NEW_OUTPUT --raw-root RAW_ROOT
```

`BUNDLE` is a finished schema-1 batch directory containing `provenance.json`. `NEW_OUTPUT` must be an unused directory path outside the bundle, with an existing parent. `--raw-root RAW_ROOT` is required and must contain the original uncompressed `.mzML` files at their provenance-relative paths. There are no configurable scan gates on the command line. `-h` or `--help` prints help. For example, with a bundle in `batch-bundle` and the corresponding raw files under `raw`, run the following.

```sh
picoto ms2-evidence batch-bundle ms2-supplement --raw-root raw
```

Picoto checks the bundle schema and settings in `provenance.json` and verifies the SHA-256 digests of `observations.tsv`, `traces.tsv`, `spectra.tsv`, `unplaced_ms2.tsv`, and `batch_ms2.mgf` against it before parsing the tables. It checks each raw file's digest before reading its scans and again after replay. It verifies the consumed bundle members and provenance again before publication. These checks establish consistency with the supplied provenance. They assume trusted provenance and cover only the consumed members.

The command takes only `detected` observations whose native trace has no `scan_lapse` or `contested` flag. It reserves all scan IDs listed in `spectra.tsv` and `unplaced_ms2.tsv` within their acquisition, including contributors whose blocks were not selected for `batch_ms2.mgf`. Picoto reconstructs traces by original MS1 scan ID and centroid ordinal. A trace supplies no evidence unless all contributors replay as positive-intensity centroids in increasing scan and time order, at positive times and with the batch polarity. The recorded first, apex and last scan IDs and times must agree with the replay, and no contributor may exceed the apex intensity. The apex lobe is the uninterrupted run of contributing survey scans around the apex at or above the midpoint between the minimum trace intensity and the apex intensity. Adjacent lobe points must occupy successive MS1 scans within `coverage.max_scan_gap_seconds` of each other.

An unreserved MS2 must have one precursor and one selected ion, and explicitly name the immediately preceding MS1 as its parent. Parent and fragment scans must have the batch polarity and positive recorded times. The parent must contribute to the lobe. The time from parent to MS2 must be between zero and `coverage.max_scan_gap_seconds`. The MS2 time must also fall within the full measured trace and within `detector.max_ms2_rt_offset` of its apex. The raw `.mzML` must give the selected m/z, isolation target and both offsets inline as positive values. External precursor references, absolute isolation limits and parameter-group references in the selected ion or isolation window disqualify the scan. The resulting bounds must be positive and bracket the target. The selected ion and its matching centroid must lie within those bounds.

The selected ion must have exactly one positive parent centroid within the larger of 0.001 Da or 5 ppm of its m/z. The trace m/z must satisfy the same tolerance. The centroid must belong to the trace at its original ordinal in that parent scan. Its intensity must be at least 90% of the sum of positive intensities inside the isolation window. If more than one trace qualifies, the scan is left unassigned.

Finally, a product counts if it is at least 1.5 Da below the selected m/z and its positive intensity is at least 1% of the entire MS2 scan's base peak. The required count is the larger of three and `detector.min_ms2_peaks`. Qualifying a scan preserves its full measured peak list, in source order. Picoto never merges these additional scans.

| File | Fields and interpretation |
| --- | --- |
| `additional-scans.mgf` | One block per accepted original. `FEATURE_ID` and `SPECTRUMID` use the scan's `NS1-…` ID, derived from the raw digest, acquisition ID and native scan ID. `PARENT_FEATURE_ID` is the batch row ID. `ACQUISITION_ID`, `NATIVE_SCAN_ID`, `PEPMASS` (selected m/z), `RTINSECONDS` (native MS2 seconds), and `MSLEVEL` preserve source coordinates. `CHARGE` (magnitude and polarity) is written for known nonzero charge and `COLLISIONENERGY` for a positive recorded value. Each line between the headers and `END IONS` gives fragment m/z and native intensity. |
| `extended-batch-ms2.mgf` | The original `batch_ms2.mgf` bytes followed by one representative block per newly supported row, in lexical order by batch feature ID. A row listed in `spectra.tsv` already has support. In the appended blocks `FEATURE_ID` is the batch row ID and the remaining fields match the corresponding additional block. Picoto ranks representatives by highest purity, smallest absolute native time offset from the apex, most qualifying products, then lexical spectrum ID. |
| `links.tsv` | One record per accepted scan. Columns in order are `spectrum_id`, `batch_feature_id`, `acquisition_id`, `trace_index`, `native_scan_id`, `parent_scan_id`, `parent_centroid_ordinal`, `parent_mz`, `parent_intensity`, `isolation_lower`, `isolation_upper`, `purity`, `trace_mz`, `selected_mz`, `ms2_rt_seconds`, `parent_rt_seconds`, `first_scan_id`, `apex_scan_id`, `last_scan_id`, `first_rt_seconds`, `raw_apex_rt_seconds`, `last_rt_seconds`, `half_height_floor`, `product_count`, `apex_offset_seconds`, and `previously_supported`. Trace indices and centroid ordinals are zero-based. Times are native seconds and the apex offset is absolute. Isolation bounds use m/z. Intensities and the half-height floor use native intensity units. Purity is a fraction, `product_count` is a count, and `previously_supported` is a boolean. |
| `summary.json` | Supplement provenance with `schema_version` `1` and `method` `picoto-native-ms2-evidence-v1`. Includes `batch_digest`, `provenance_sha256` of the input bundle's provenance, `members_sha256` of the consumed files, and `sources` with `acquisition_id`, `raw_path`, and `raw_sha256`. |

In `summary.json`, `settings` records `positive`, `max_ms2_rt_offset` and `max_scan_gap_seconds` in seconds, and the effective `min_ms2_peaks`. `gates` records `mass_floor_da` and `product_separation_da` in Da, `mass_ppm` in ppm, and the fractions `min_isolation_purity`, `lobe_fraction_above_baseline`, and `min_product_base_peak_fraction`. `counts_by_acquisition` records `raw_ms2_scans`, `eligible_traces`, `reserved_scan_ids`, and `accepted_scans` for each acquisition ID. `counts` records total `raw_ms2_scans` and `accepted_scans`, plus `previously_supported_rows`, `newly_supported_rows`, and `extended_supported_rows`.

A changed raw file, a digest mismatch in a consumed member, or invalid input prevents publication. Missing or duplicate native scan IDs, invalid scan times, or a spectrum count mismatch cause an error. Mass spectra must be centroided MS1 or MS2 with exactly one scan event. Duplicate detected features or trace indices within an acquisition, missing traces for detections, and trace entries out of acquisition or index order also cause an error. Picoto stages results beside the destination. On Linux, Android, Apple targets and Redox, publication uses an atomic directory rename that fails if the destination exists. Windows uses a plain directory rename after the initial absence check. Publication fails on other targets. Picoto leaves the input bundle and raw files unchanged. With no accepted scans, `additional-scans.mgf` is empty, `links.tsv` has its header only, and the extended file contains the baseline unchanged.

Recognized wavelength-only records are ignored. `.mzXML`, vendor raw formats and compressed raw files are outside this command's input scope. Missing or ambiguous precursor and isolation metadata yield no evidence for the scan. Recognized data-independent or all-ion annotations exclude the annotated scan, or the entire file's scans when the annotation applies to the run. An absence of those annotations does not establish DDA. This supplement gives neither evidence for gap-filled cells nor a quantitative or structural interpretation of the spectra.

## Testing adduct pairs

Use `picoto adducts` to test whether two rows of a finished batch could represent different singly charged monomer ions of one neutral compound. The report compares native chromatographic evidence from repeated nonblank co-detections and preserves the original rows.

```text
picoto adducts BUNDLE OUTPUT --raw-root RAW_ROOT
  [--mass-ppm MASS_PPM] [--mass-floor-da MASS_FLOOR_DA]
  [--max-apex-seconds MAX_APEX_SECONDS] [--min-shape-r MIN_SHAPE_R]
  [--shape-coverage whole-trace|shared-core] [--min-injections MIN_INJECTIONS]
```

`BUNDLE` is an existing schema-1 batch directory. `OUTPUT` must be a new directory outside the bundle, with an existing parent. `--raw-root RAW_ROOT` is required and must contain the original centroided `.mzML` or `.mzXML` files at the relative paths in the bundle. The original manifest and metadata table are not needed separately. `-h` or `--help` prints help.

| Option | Default | Gate |
| --- | --- | --- |
| `--mass-ppm` | 5 ppm | Relative neutral-mass tolerance, nonnegative and less than one million ppm. |
| `--mass-floor-da` | 0.002 Da | Nonnegative absolute floor for the neutral-mass tolerance. At least one mass tolerance must be positive. |
| `--max-apex-seconds` | 2 s | Nonnegative maximum native apex separation. It also contributes to the aligned candidate time window. |
| `--min-shape-r` | 0.9 | Minimum within-injection Pearson correlation, a unitless threshold from zero through one. |
| `--shape-coverage` | `whole-trace` | Minimum overlap from either the whole trace or, with `shared-core`, the whole trace or the measured half-height cores. |
| `--min-injections` | 2 | Minimum count of distinct nonblank co-detections passing every gate. The count must be at least two. |

For example, after generating the batch fixture, write an adduct report from the finished bundle and its original data.

```sh
picoto adducts standards-example/bundle standards-adducts --raw-root standards-example/volume
```

Picoto tests pairs of different forms from the batch polarity below. Subtract the signed mass shift from each row's m/z to get its candidate neutral mass. Both estimates must be positive. Their difference must fit the larger of `--mass-floor-da` and `--mass-ppm` at the lower-m/z row's neutral estimate. Row times must fall within twice the batch `match_rt_seconds` plus `--max-apex-seconds` of each other. These row coordinates only nominate candidates.

| Polarity | Form | Signed mass shift (Da) |
| --- | --- | ---: |
| `positive` | `[M+H]+` | 1.007276467 |
| `positive` | `[M+NH4]+` | 18.033825553 |
| `positive` | `[M+Na]+` | 22.989220702 |
| `positive` | `[M+K]+` | 38.963157906 |
| `negative` | `[M-H]-` | −1.007276467 |
| `negative` | `[M+Cl]-` | 34.969401262 |
| `negative` | `[M+HCOO]-` | 44.998202851 |
| `negative` | `[M+CH3COO]-` | 59.013852915 |

For native evidence, Picoto uses primary `detected` observations in `sample` and `QC` injections. Blanks, recoveries and other cells supply no evidence. Picoto checks the hashes of `matrix.tsv`, `observations.tsv`, `traces.tsv` and `spectra.tsv` against batch provenance and verifies the raw files. It replays measured centroids by native MS1 scan ID and original ordinal, checking the recorded apex time and intensity. In each co-detection, it repeats the neutral-mass test on the observed m/z values and checks the absolute native apex separation against `--max-apex-seconds`. A linked precursor with known absolute charge greater than one vetoes the pair even if that primary observation of either endpoint is outside the joint injections. Missing charge metadata leaves the unit-charge hypothesis unverified.

For the shape gate, Picoto compares intensities only on shared native MS1 scans, scaling each trace by its own apex height. Both apex scans and at least five scans overall must be shared. There must be at least two shared scans strictly before both apices and two strictly after both, with each ion reaching at most half its own apex height on each flank. Both intensity profiles must vary. The default `whole-trace` coverage requires shared scans to account for at least 80% of the longer trace. With `shared-core`, if whole-trace coverage falls short, Picoto can use the shared fraction of the longer core instead. Each core extends from the closest measured point at or below half height before its apex to the closest such point after its apex, inclusive. Both cores must exist, and at least 80% of the longer core's scans must occur in both cores. Other shape gates still apply. Pearson correlation always uses all shared measured scans, without interpolation, shifted times or invented zero intensities. A usable correlation below `--min-shape-r` is a conflict. Inadequate overlap or missing profile evidence leaves the shape unassessed.

| `disposition` | Interpretation |
| --- | --- |
| `supported` | At least `--min-injections` distinct nonblank co-detections pass every gate and every jointly detected nonblank profile passes. |
| `replicated_incomplete` | At least `--min-injections` pass every gate, with one or more other joint profiles unassessed and no conflict. This is a separate review tier. |
| `insufficient` | No observed conflict, with fewer than `--min-injections` passing co-detections. |
| `conflicting` | At least one mass, apex, assessed shape or known charge conflict. A conflict vetoes both evidence tiers. |
| `ambiguous` | A strict pair touches an endpoint where strict claims compete. |

Claims compete at an endpoint when they require incompatible forms or distinct partners for the same counterpart form. A strict pair is flagged if either endpoint has competing strict claims, even when the pair's own claim is compatible. A review-tier pair keeps its `replicated_incomplete` label and sets `competing_assignment` if either endpoint is flagged after considering both tiers.

| File | Fields and interpretation |
| --- | --- |
| `relationships.tsv` | All candidate pairs, including pairs with no joint detection. `relationship_id` starts at one. `feature_a` and `feature_b` are the lower- and higher-m/z batch IDs, and `form_a` and `form_b` are their proposed forms. `neutral_mass_da` is the mean of the row-based neutral estimates and `neutral_delta_da` is the signed second-minus-first difference. `supporting_injections`, `insufficient_profile_injections`, and `conflicting_injections` are counts. `known_charge_conflict` is a boolean, `disposition` gives the result, and `competing_assignment` is a boolean for qualifying tiers and empty for insufficient or conflicting pairs. |
| `injection-evidence.tsv` | One record per nonblank primary co-detection. `relationship_id`, `acquisition_id`, `feature_a`, `feature_b`, and zero-based `trace_a` and `trace_b` link the evidence to the batch. `neutral_a_da`, `neutral_b_da`, and `neutral_delta_da` record native mass estimates and the signed second-minus-first difference in Da. `apex_a_seconds`, `apex_b_seconds`, and `apex_delta_seconds` give native apex times and their absolute separation in seconds. `shared_scans` is a count, `shared_fraction` is relative to the longer whole trace, and `shape_pearson_r` is unitless and empty when unassessable. `evidence` is `supports`, `insufficient_profile`, `mass_conflict`, `apex_conflict`, `shape_conflict`, or `charge_conflict`. With `shared-core`, the table also has `core_shared_scans`, `core_points_a`, and `core_points_b`. The core counts are empty when whole-trace coverage suffices or either core is unavailable. A measured count of zero means both cores existed without a shared scan. |
| `provenance.json` | `schema_version` is `2` and `method` is `picoto-native-adduct-pairs-v2`. `batch_digest`, `batch_provenance_sha256` and `consumed_members_sha256` identify the inputs. `sources` lists `acquisition_id`, `sample_type`, `raw_path` and `raw_sha256`. `polarity` and `forms_and_mass_shifts_da` record the forms tested and their signed shifts in Da. `cargo_lock_sha256` and `algorithm_sha256` identify the dependency lockfile and implementation sources. |

Report provenance also records `mass_ppm` in ppm, `mass_floor_da` in Da, `max_apex_seconds` and `aligned_candidate_window_seconds` in seconds, `min_shape_r`, `min_injections`, `shape_coverage`, `min_shared_scans`, `min_shared_fraction_of_longer_trace`, `min_shared_scans_per_flank`, and `flank_max_relative_height`. `shape`, `support`, `competing_assignment`, and `interpretation` describe the decision rules.

A hash mismatch in a consumed table or raw file, invalid evidence, or an existing destination prevents publication. Matrix IDs must be nonempty and unique, with one observation per matrix row and acquisition in matrix-row and source order. Observation IDs and `clock_id` must match the bundle. Trace records follow provenance source order. During replay, missing or reused contributor centroids, inconsistent apex measurements, non-increasing MS1 times and missing linked MS2 scans cause errors. Picoto checks raw hashes before replay and again after decoding files used to reconstruct traces or check linked precursor charge. It stages the report beside the destination. On Linux, Android, Apple targets and Redox, publication uses an atomic directory rename that fails if the destination exists. Windows uses a plain directory rename after the initial absence check. Publication fails on other targets. Picoto leaves the batch and raw files unchanged and imputes no intensity or area.

These are direct pairwise hypotheses. The report does not collapse features, infer relationships through chains, or transfer MS2 or structural identity. Other forms, multimers and multiply charged ions are outside the hypothesis set. Distinct analytes can coelute repeatedly. The thresholds give no calibrated sensitivity or false-discovery rate, and missing or sparse evidence does not establish the absence of an adduct.

## Verification and boundaries

To reproduce the Rust checks locally, run these commands from the checkout. `rustup` selects the version in `rust-toolchain.toml`. The Linux viewer tests use `script` from `util-linux` to open a terminal.

```sh
cargo fmt --all --check
cargo clippy --locked --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps
cargo test --locked --release
```

Pull requests also check duplicate functions and documentation examples with [`cargo-echoes`](https://github.com/LucaCappelletti94/cargo-echoes). With `echoes` version `0.12.0` installed, run `cargo echoes --all-targets --functions` from the same directory.

CLI tests cover paired chromatographic features and their height/area list, optional traced-point count and FWHM (including an absent crossing), separated apices at one m/z, compatible/incompatible MS2 scans, close-fragment preservation, optional MS2-only output, parallel recursive batches, rejected traces, profile rejection, later-apex MS2 retention under a tight candidate cap, and ion-form labels from a correlated partner, with lone, reshaped and competing partners left unlabelled. The [six-file overlap plot](evaluation/coordinate-overlap.svg) and [quality-score distribution](evaluation/quality-distribution.svg) illustrate a comparison on Zenodo record 10018590; MZmine files are a comparator, **not** exact expected results. This small illustration does not establish throughput on many thousands of files.

Batch CLI tests exercise reference selection, held-out and sparse calibration checks, separation of competing peaks, optional recovery on native time, source-spectrum lineage including unplaced spectra, agreement of the paired MS1 and MS2 blocks with the single-acquisition paired output, rejection of invalid inputs and pre-existing outputs, and native-time join scores, competition and singleton retention.

MS2 evidence CLI tests cover original-scan eligibility, stricter configured product counts, preservation of the baseline and matrix, extension of a native-time batch, and failure without publication on input digest mismatch.

Adduct CLI tests cover both polarities, shared-core and whole-trace coverage, repeated incomplete evidence, competing assignments, charge vetoes, blank exclusion, and rejection of changed raw input or existing outputs.

Feature-list unit tests cover generic searches across optional columns, named-column filtering, row-to-audit/MS2 mapping, and rejection of stale coordinates. The viewer has also been inspected with optional metrics, a filtered raw MS2 scan and a full-precision m/z XIC at different terminal sizes.

On 2026-12-08 the SIRIUS 6.3.3 command-line program, logged in with an academic licence, read a `batch_sirius.mgf` that `picoto batch --aligner join` wrote from the source tree of commit `8282f1b`. It ran the `formulas`, `zodiac`, `fingerprints`, `classes` and `structures` tools with the `orbitrap` profile, and `write-summaries --full-summary` exported the results. Every row of `formula_identifications_all.tsv` carried a `BF1-…` batch row ID in `mappingFeatureId`. Formula rows had positive `IsotopeScore` values, which indicates that SIRIUS joined each MS1 block to the MS2 block with the same ID. The SIRIUS reader rejected the blocks with `CHARGE=2+` or `CHARGE=3+`. The batch is private, so this run cannot be repeated from public data. A single-acquisition `run_sirius.mgf` has not been given to SIRIUS. No credentials are needed to run picoto itself.
