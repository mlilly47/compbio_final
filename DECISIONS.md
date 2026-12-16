# Decisions

Each entry: what I saw, where, what I chose, why. "Not fixed" items are at the end with what I would do next.

## Design

1. **R throughout.** Pipeline, app, tests and the Challenge 2 runner are all R (`minpack.lm` for curve fits, Shiny for the app, DuckDB through DBI). One language, one Docker image for all four services.
2. **Layouts are hard-coded** (`LAYOUT_TEXT` and `CONTROLS_TEXT` in `01_pipeline.R`), exactly as supplied, typos included, and parsed by the same code that would parse a file. Reason: the layout is a property of the assay design, not of a run, so it should not depend on a file being present or on an R session. The corrections it needs are still logged on every run.
3. **Input files are recognised by content, not name** (column headings, with a spelling tolerance; reader exports by their "Plate ID" and RLU lines). Reason: file names change between exports; headings do not. The delimiter (comma, semicolon, tab) is detected, and quoted fields and an unquoted comma inside a diagnosis are handled.
4. **Database: 12 tables, one fact in one place** (see README). Earlier analyses (run history, spring 2026) are stored beside the new ones with `analysis_source`, so old and new IC50s and QC rules can be compared (query q11, q07).
5. **Registration in the app asks for three things only**: plate ID, a registration date (arbitrary, today by default, not in the future) and initials. Model, layout and dates are taken from the run sheet so a technician cannot contradict it. One raw reader file is uploaded per plate; results are locked until the 5 reference files are present and at least one plate is registered. A plate that has a read but is not registered is not analysed and is reported as a problem.
6. **Bench notes**: none were in the supplied data. Information that normally lives there is taken from the run-sheet comments ("dropped plate ... discarded", "myco pending") and the culture log notes, by simple keyword rules (`discard`, `myco`), and carried into `plate.plate_status` and the results table notes. A structured notes file would be better with more time.
7. **Validation rules** (tested): plate ID shape `MC384-12345`, duplicate or unknown plates, plate must have reader data and be in the run sheet, real date not in the future, 2 to 5 letter initials, well address A01 to P24, required reason for a flag or exclusion. Bad input is rejected with a message, never stored. Harmless formatting slips are tidied and reported.
8. **Misspelled plate IDs**: formatting slips (case, spaces, dashes, O for 0, I or l for 1) are corrected. One wrong, missing or extra digit, or two swapped characters, is matched only when exactly **one** known plate is that close, and is flagged "please confirm". If two plates are equally close the ID is refused (for example MC384-10273 is one digit from 10233 and a swap of 10237). Guessing between plates is worse than asking.

## Analysis

9. **Viability** = (RLU - mean kill) / (mean vehicle - mean kill) x 100, per plate, using that plate's own controls (layout A: columns 1-2 vehicle, 23-24 kill; layout B: column 1 and 24 each split into halves, because the vehicle and kill halves are swapped between the two edges; media-only columns 12-13 are not used for normalization).
10. **Plate QC rule: Z' >= 0.5** (Z' = 1 - 3(SDv+SDk)/|mean_v - mean_k|). Earlier analyses used >= 0.3. Run R1 (MC384-08812, Z' 0.36) passed the old rule and fails the current one (q07). I kept the recorded historical decision and show both. Failing plates are kept, flagged, and their IC50s marked unreliable, not deleted.
11. **IC50** is the absolute IC50 (concentration where the fitted curve crosses 50 % viability), with a qualifier: `=` reached, `>` not reached within the dose range (value shown is the top dose), `<` below the lowest dose, `n/a` fewer than 4 usable doses. An inactive compound is reported as `>` top dose, never as an invented number.
12. **Emax** = mean viability at the top dose. **AUC** = trapezoid area of mean viability (0 to 1) over log10 dose, divided by the log10 dose range, so 1 = no effect and 0 = complete kill.
13. **Dose direction per layout is inferred from the data** (log event `dose_direction`): in layout A the top dose is in the first column of each block, in layout B in the last (rank correlation of viability with dose, +-0.8 on the supplied plates). The dilution sheets do not say which end is the top dose.

## Data problems found and fixed (all logged, all in `data_correction`)

| where | what | fix |
|---|---|---|
| layout A dilution sheet | "Trametinb" (typo), "Gemcitabine " (trailing space), "osimertinib" lower case, "5-FU" synonym | edit-distance and synonym matching to 13 known compounds |
| both dilution sheets | four spellings of micromolar (uM, uM, Greek mu), nM; "3-fold" and "1:3" notation | all converted to uM and a fold factor |
| MC384-10235 (layout A) | plate read turned 180 degrees (vehicle below kill) | detected from control positions, rotated back, logged |
| MC384-10236 | read twice: 19.4 C (LS9_20261107_1015) and 23.6 C (LS9_20261107_1048) | 22-26 C rule: the 23.6 C read is used, the other is recorded as "not used" |
| MC384-10233 | wells F17, F18 read OVRFLW | excluded as unreadable, not imputed |
| MC384-10238 | well K07 reads "-" | excluded as unreadable |
| run sheet, MC384-10235 and 10238 | seeded/treated/read dates day and month swapped | detected by comparing the run-sheet read date with the instrument read time, corrected |
| run sheet, MC384-10237 | barcode with trailing space | trimmed |
| run sheet, MC384-10238 | model ORG-OV-091 not in the registry | closest registry ID ORG-OV-019, flagged "please confirm" |
| run sheet, MC384-10239 | dropped plate, discarded; no reader data | recorded, not analysed |
| run sheet, MC384-10238 | mycoplasma test pending | analysed, results marked provisional |
| MC384-10237 | Z' 0.125, vehicle CV 28 % | fails QC, kept and flagged |

## Found but not fixed, and what I would do next

* **ORG-CR-031 trametinib resistance** (q05, q06). IC50 rose from 0.0036 uM (R1) and 0.061 uM (R2) in spring to > 1 uM in autumn (R3, R4); sequencing shows MAP2K1 Q56P VAF going from 0.04 (P8) to 0.28 (P17). That fits a real resistant subclone, but three confounders changed at the same time: seeding density 1000 to 2000 cells per well (SOP v4), a new basal media lot (June) and supplement lot (August), and the QC rule. I did not adjust for any of them. Next: repeat at 1000 cells per well on the old lots, and run the spring and autumn plates side by side.
* **Run history layouts**: the spring plates are recorded with a layout ID only; I could not re-analyse them from raw reads (none supplied), so only their recorded QC and results are in the database.
* **Culture log has no model column**; I assumed it is ORG-CR-031 because passages, dates and the seeded plate IDs match that model's plates. Confirm with the lab.
* **Run sheet correction ORG-OV-091 to ORG-OV-019** is an inference; it should be confirmed with the operator before the result is used.
* **MC384-10251** (run R4) appears in run history but has no reader export or run-sheet row in the supplied data, so it only exists as a historical result.
* **Dose direction** should come from the lab's plate-map record, not be inferred.
* **Challenge 2** data problems (orphan model ORG-LU-999, impossible values for ORG-LU-414, ORG-LU-339, ORG-LU-344, a conflicting duplicate for ORG-LU-181 gemcitabine) are listed and discussed in `sql/README.md`; none was deleted from the database.
* **Tests of the app** cover its validation rules and a simulated session, not browser behaviour.
