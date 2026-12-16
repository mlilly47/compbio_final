# Organoid drug-screen pipeline and app (R)

Raw CellTiter-Glo plate-reader exports and reference sheets go in; a curated DuckDB database, QC, dose-response results and a web app come out. Everything is R, and everything runs in Docker.

## Run it

From the repo root (Docker Desktop, OrbStack, Colima or Podman; nothing else to install):

```bash
docker compose build
docker compose run --rm pipeline   # raw files -> curated tables -> outputs/organoid.duckdb
docker compose run --rm sql        # Challenge 2 queries -> outputs/sql/q1.csv .. q4.csv
docker compose run --rm tests      # full automated test suite (exit status is non-zero on any failure)
docker compose up app              # web app at http://localhost:8080
```

* The first `build` is slow on Apple Silicon: the `duckdb` R package has no prebuilt arm64 binary in this base image and compiles from source (about 15 to 30 minutes). Later builds are cached.
* `data/` is mounted read-only and is never modified. Results go to `outputs/` and `logs/` on the host.
* Inputs expected in `data/raw/`: the 5 reference CSVs (model registry, run history, run sheet, sequencing snapshot, culture log) and the LumiScan reader exports (anywhere below `data/raw/`, usually `data/raw/reader_exports/`). Files are recognised by their **content** (column headings, "Plate ID" and RLU lines), not by name. CSV, semicolon-separated and tab-separated files all work. For Challenge 2 the database is `data/genomics.duckdb`.
* Plate layouts A and B, their dilution sheets and the CONTROLS tables are **hard-coded** in `01_pipeline.R` (section "LAYOUT_TEXT"), so there is no layout input file.

## What the pipeline does (`run_pipeline.R`, functions in `01_pipeline.R`)

1. **Read** every CSV, whatever its delimiter or quoting, and classify it by content. Each input file is logged.
2. **Clean identifiers**: plate barcodes (case, spaces, dashes, O/0 and I/1 slips, one wrong or swapped digit), model IDs, layout names, compound names (edit-distance match to the 13 known compounds), concentration units (nM, uM, "uM" and Greek-mu spellings to uM), dilution formats ("3-fold", "1:3"), dates (m/d/Y and ISO, day/month swaps checked against the instrument read time). Each fix is a logged correction.
3. **Tidy well table**: one row per well per plate read with compound, dose in uM, role (vehicle, kill, media, treated, empty) and raw signal. Unreadable cells (`OVRFLW`, `-`) are recorded as unreadable wells and excluded, never imputed.
4. **One read per plate**: if a plate has several reads, one inside the chamber range 22 to 26 C beats one outside it; ties go to the latest read. Every decision is logged.
5. **Orientation**: a plate read turned 180 degrees (vehicle wells reading below kill wells) is rotated back and logged.
6. **Normalize**: viability % = (RLU - kill mean) / (vehicle mean - kill mean) x 100, per plate.
7. **Plate QC**: Z' = 1 - 3(SDv + SDk) / |mean_v - mean_k|; the plate **passes if Z' >= 0.5**. Also CVs and signal-to-background. Failing plates are kept and flagged, not dropped.
8. **Curve fit**: 4-parameter logistic (`minpack.lm::nlsLM`) per plate and compound. Reports absolute IC50 with a qualifier (`=`, `>` not reached, `<`, `n/a` for fewer than 4 doses), Emax (mean viability at the top dose) and AUC (trapezoid area of mean viability, 0 to 1, over log10 dose, scaled to 0 to 1).
9. **Load** 12 tables into DuckDB, run 15 example queries to `outputs/queries/`, and write `outputs/results.csv`, `plate_qc.csv`, `data_issues.csv`.

### Database schema (DuckDB, `outputs/organoid.duckdb`)

| table | one row per | keys |
|---|---|---|
| `model` | patient-derived organoid model | PK `model_id` |
| `model_driver` | driver mutation named in the registry diagnosis | PK (`model_id`, `gene`), FK model |
| `compound` | compound (target, mechanism) | PK `compound` |
| `culture_event` | culture-log event (thaw, split, seed, freeze) | PK `event_id`, FK model |
| `sequencing_variant` | variant call in a sequencing sample | PK (`sample_id`, `gene`, `protein_change`), FK model |
| `plate` | physical plate (run sheet or earlier run history), with who registered it and when | PK `plate_id`, FK model |
| `plate_analysis` | plate-level QC of one analysis (`pipeline_v2` or `run_history`) | PK (`analysis_source`, `plate_id`), FK plate |
| `response` | IC50 / Emax / AUC per plate x compound x analysis | PK (`analysis_source`, `plate_id`, `compound`), FK plate_analysis, compound |
| `plate_well` | well of every plate analysed | PK (`plate_id`, `well`), FK plate |
| `well_action` | well flagged or excluded by a technician, with reason | PK `action_id`, FK plate |
| `data_correction` | every change, drop or inference the pipeline made, and why | PK `correction_id` |
| `audit_log` | every manual edit in the app (who, what, when, why) | PK `audit_id` |

Plate QC lives only in `plate_analysis`, results only in `response`, and well exclusions only in `well_action`; nothing is stored twice. Earlier (spring) results are kept next to the new ones, tagged by `analysis_source`, so old and new analyses can be compared.

## Logs

JSON lines in `logs/pipeline.jsonl` (also printed to the console): input files, row and well counts, every data correction, every QC decision, and errors with file, plate and well. Levels: INFO normal, WARN something was corrected or looks wrong, ERROR something failed.

## App user guide (bench scientists)

Open http://localhost:8080. The 5 reference files found in `data/raw/` are pre-loaded (the left panel shows "yes"); you can upload different ones there.

1. **Register a plate** (tab 1). Upload the ONE raw reader file (CSV) that holds your plate. The plates in that file are listed. Enter the plate ID, the date you are registering it, and your initials, then click *Register plate*. Misspelled IDs are corrected and you are told; if an ID could be two plates you are asked to type it exactly. Model, layout and dates come from the run sheet. Repeat for each plate. A second read of the same plate (another file) is added by registering the same plate from that file.
2. Results stay **locked** until the 5 reference files are present and at least one plate is registered. Then click **Analyse**.
3. **Flag or exclude wells** (tab 2): pick the plate and well, choose *flag* (kept, marked) or *exclude* (removed from QC and fitting), give a reason and your initials. All tables and figures update.
4. Read the results: **Data issues** (what was corrected), **Plate QC** (pass/fail), **Plate heatmap**, **Dose-response** curves, **IC50 / Emax / AUC** table (download as CSV), **SQL queries** (the 15 queries on the live database), **Audit trail and logs**.
5. **Pipeline database** shows the plates already processed by `docker compose run --rm pipeline`.
6. The database of what you did in the app can be downloaded from the left panel (DuckDB), together with the audit trail and the logs.

## Known limitations

* The Docker images have not been built or run (including on Apple Silicon); the R code was tested in a Linux sandbox. The `duckdb` R package write path was tested through the SQLite stand-in (all 15 queries were verified in DuckDB separately).
* The app was exercised with simulated sessions (`shiny::testServer`), not by a person in a browser.
* The app builds its own database in memory from the reference files and the plates registered in the session; it only **reads** the pipeline's `outputs/organoid.duckdb` (tab "Pipeline database"). Registrations made in the app are not written back to that file; use the download button.
* Plates processed by the command-line pipeline have no registration record (nobody registered them); plates registered in the app do.
* App state (uploads, registrations) is per R process, so run it for one user at a time.
* No bench-notes file was part of the supplied data, so nothing is parsed from bench notes; the equivalent information in the run-sheet comments (discarded, mycoplasma pending) and the culture log is used. See `DECISIONS.md`.
* The stretch feature "upload a reader export and process it on demand" is covered by registering a plate from an uploaded export; there is no separate batch upload.
* Dose direction of each layout (which end of a block has the top dose) is inferred from the data, not read from a sheet.
* Reader exports must be LumiScan-style (Plate ID, Units: RLU, 16 x 24 grid).
* Challenge 2 queries were run on the supplied `genomics.duckdb` with DuckDB; BigQuery notes are untested advice (`sql/README.md`).
