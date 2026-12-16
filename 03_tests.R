# =====================================================================================
# 03_tests.R -- Script 3: automated tests.  Run Script 1 first (same R session), then:
#     source("03_tests.R")        # or paste it into the console
# Needs (once): install.packages("testthat").  Writes nothing to disk, needs no uploaded files.
# From a terminal:  Rscript run_tests.R   (exits with an error status if any test fails)
# Covers: CSV reading (comma, semicolon, tab, quotes, BOM), reader-export parsing (incl. unusual values),
# misspelled plate IDs, model IDs and layout names, unit handling,
# normalization and QC math against hand-computed numbers, curve-fitting edge cases, plate rotation,
# well exclusion, logging, and the app's input-validation rules.
# =====================================================================================
library(testthat)
if (!exists("run_screen")) stop("Run Script 1 (01_pipeline.R) first, in this same R session.")
LOG_ENV$console <- FALSE                       # keep the test output readable

# All tests run under one reporter, so every failure is listed instead of stopping at the first.
LAST <- ListReporter$new()
with_reporter(MultiReporter$new(list(SummaryReporter$new(), LAST)), {

# A synthetic LumiScan export: the same layout as the real files, but with values we choose.
make_ls9 <- function(plates, newline = "\n") {
  one <- function(p, i, n) {
    rows <- vapply(seq_len(16), function(r) paste(c(LETTERS[r], p$matrix[r, ]), collapse = "\t"), "")
    paste(c(sprintf("[Plate %d of %d]", i, n), paste("Plate ID:", p$id), "Read Time: 11/07/2026 10:17:05",
            "Protocol: CTG_384_LUM_0.5s", "Integration Time (s): 0.50", "Gain: AUTO", paste("Chamber Temp (C):", p$temp),
            paste("Units:", if (is.null(p$units)) "RLU" else p$units), "", paste(c("<>", 1:24), collapse = "\t"), rows,
            sprintf("[End Plate %d]", i)), collapse = "\n")
  }
  txt <- paste(c("LumiScan 9000 Data Export", "Operator: rsingh", "",
                 unlist(Map(one, plates, seq_along(plates), MoreArgs = list(n = length(plates))))), collapse = "\n")
  gsub("\n", newline, txt, fixed = TRUE)
}
flat <- function(v = 1000) matrix(v, 16, 24)

test_that("reader export: values, header fields and several plates per file", {
  m1 <- flat(); m1[1, 1] <- 123456; m2 <- flat(2000)
  r <- parse_lumiscan(make_ls9(list(list(id = "MC384-10001", matrix = m1, temp = 23.4), list(id = "MC384-10002", matrix = m2, temp = 19.4))), "x.txt")
  expect_length(r, 2)
  expect_equal(r[[1]]$plate_id, "MC384-10001"); expect_equal(r[[2]]$plate_id, "MC384-10002")
  expect_equal(r[[1]]$temp_c, 23.4); expect_equal(r[[2]]$temp_c, 19.4)
  expect_equal(r[[1]]$matrix[1, 1], 123456); expect_equal(r[[2]]$matrix[16, 24], 2000)
  expect_equal(r[[1]]$operator, "rsingh"); expect_equal(r[[1]]$file, "x.txt")
  expect_length(r[[1]]$bad_wells, 0)
})
test_that("reader export: unusual values (OVRFLW, '-', blanks) become unreadable wells, not numbers", {
  m <- matrix(as.character(flat()), 16, 24); m[1, 1] <- "OVRFLW"; m[2, 3] <- "-"; m[16, 24] <- ""
  r <- parse_lumiscan(make_ls9(list(list(id = "MC384-10001", matrix = m, temp = 24))), "x.txt")[[1]]
  expect_equal(unname(r$bad_wells[c("A01", "B03")]), c("OVRFLW", "-")); expect_true("P24" %in% names(r$bad_wells))
  expect_true(is.na(r$matrix[1, 1])); expect_true(is.na(r$matrix[2, 3])); expect_equal(r$matrix[1, 2], 1000)
})
test_that("reader export: Windows line endings and wrong units", {
  r <- parse_lumiscan(make_ls9(list(list(id = "MC384-10001", matrix = flat(), temp = 24)), newline = "\r\n"), "x.txt")
  expect_equal(r[[1]]$matrix[8, 8], 1000); expect_equal(r[[1]]$plate_id, "MC384-10001")
  expect_error(parse_lumiscan(make_ls9(list(list(id = "MC384-10001", matrix = flat(), temp = 24, units = "CPS"))), "x.txt"), "Unexpected units")
})

test_that("units: every spelling of micromolar and the other prefixes convert to uM", {
  expect_equal(to_micromolar(5, "uM"), 5); expect_equal(to_micromolar(5, "UM"), 5)
  expect_equal(to_micromolar(5, "\u00b5M"), 5)       # micro sign
  expect_equal(to_micromolar(5, "\u03bcM"), 5)       # Greek mu
  expect_equal(to_micromolar(5, "?M"), 5)            # what as_text() leaves of a non-ASCII mu
  expect_equal(to_micromolar(250, "nM"), 0.25); expect_equal(to_micromolar(2, "mM"), 2000)
  expect_error(to_micromolar(1, "kg"), "Unknown concentration unit")
})
test_that("compound names: typos, synonyms and unknown names", {
  expect_equal(canonical_compound("Trametinb"), "trametinib")
  expect_equal(canonical_compound("5-FU"), "5-fluorouracil"); expect_equal(canonical_compound("SN-38"), "sn38")
  expect_equal(canonical_compound("  Olaparib "), "olaparib")
  expect_error(canonical_compound("aspirin"), "Unrecognised compound")
})
test_that("dilution factors: '3-fold' and '1:3' mean the same", {
  expect_equal(parse_fold("3-fold"), 3); expect_equal(parse_fold("1:3"), 3); expect_equal(parse_fold("1:2"), 2)
  expect_error(parse_fold("three"), "Unreadable")
})
test_that("identifiers are canonicalised", {
  expect_equal(normalize_barcode(" mc384-10235 "), "MC384-10235"); expect_equal(normalize_model_id("org-cr-031 "), "ORG-CR-031")
  expect_equal(normalize_well(c("a1", "F17 ", "p24", "A25", "Q1", "")), c("A01", "F17", "P24", NA, NA, NA))
  expect_equal(rotate_well("A01"), "P24"); expect_equal(rotate_well("F17"), "K08")
})

test_that("QC math matches hand calculation", {
  # vehicle 100,110 -> mean 105, sd 7.0711 ; kill 10,20 -> mean 15, sd 7.0711 ; Z' = 1 - 3*(14.1421)/90 = 0.5286
  d <- data.frame(role = c("vehicle", "vehicle", "kill", "kill", "media"), rlu = c(100, 110, 10, 20, 1),
                  row = "A", col = 1:5, bad_token = NA_character_, stringsAsFactors = FALSE)
  q <- qc_plate(d, 0.5)
  expect_equal(q$zprime, 0.529, tolerance = 1e-3); expect_equal(q$qc, "PASS")
  expect_equal(q$vehicle_mean, 105); expect_equal(q$kill_mean, 15); expect_equal(q$signal_to_background, 7)
  expect_equal(q$vehicle_cv, sd(c(100, 110)) / 105 * 100)
  expect_equal(qc_plate(d, 0.6)$qc, "FAIL")                      # the threshold is applied, not hard-coded
  expect_equal(qc_plate(transform(d, rlu = c(100, 110, 90, 100, 1)), 0.5)$qc, "FAIL")    # kill ~ vehicle
})
test_that("normalization: kill mean is 0 %, vehicle mean is 100 %", {
  d <- data.frame(rlu = c(15, 105, 60, 195)); qc <- list(kill_mean = 15, vehicle_mean = 105)
  expect_equal(normalize(d, qc)$viability, c(0, 100, 50, 200))
})
test_that("excluded wells leave the QC but keep their raw signal", {
  w <- LAYOUTS$A$codes; w$role <- "treated"; w$compound <- "x"; w$conc_uM <- 1
  m <- flat(); read <- list(matrix = m, bad_wells = character())
  d <- plate_to_long(read, w, FALSE, excl = c(B03 = "bubble"), flags = c(C04 = "edge effect"))
  expect_true(d$excluded[d$well == "B03"]); expect_true(is.na(d$rlu[d$well == "B03"])); expect_equal(d$rlu_raw[d$well == "B03"], 1000)
  expect_equal(d$flag_reason[d$well == "C04"], "edge effect"); expect_equal(d$rlu[d$well == "C04"], 1000)
  d$role[1:3] <- "vehicle"; d$role[4:6] <- "kill"; d$rlu[c(1, 4)] <- c(900, 100); d$rlu[c(2, 3, 5, 6)] <- c(1000, 1100, 90, 110)
  expect_equal(qc_plate(d, 0.5)$n_excluded, 1L); expect_equal(qc_plate(d, 0.5)$n_flagged, 1L)
})

# ---- curve fitting ----
dose_series <- function(top = 10, fold = 3, n = 8, reps = 2) { x <- top / fold^(0:(n - 1)); rep(x, each = reps) }
test_that("curve fit recovers a known IC50 and reports AUC and Emax", {
  x <- dose_series(); set.seed(1)
  y <- four_pl(log10(x), 100, 5, log10(0.8), 1.2) + rnorm(length(x), 0, 1)
  f <- fit_compound(data.frame(conc_uM = x, viability = y))
  expect_equal(f$ic50_qualifier, "="); expect_equal(f$ic50_uM, 0.8, tolerance = 0.1)
  expect_true(f$emax_viability_pct < 10); expect_true(f$auc > 0 && f$auc < 1); expect_true(f$r_squared > 0.95)
})
test_that("curve fit edge case: no effect gives '>' at the top dose and a flag, never an invented IC50", {
  x <- dose_series(); set.seed(2); y <- 100 + rnorm(length(x), 0, 2)
  f <- fit_compound(data.frame(conc_uM = x, viability = y))
  expect_equal(f$ic50_qualifier, ">"); expect_equal(f$ic50_uM, max(x)); expect_match(f$flags, "inactive_in_range")
  expect_true(f$auc > 0.95)
})
test_that("curve fit edge case: partial effect that never reaches 50 % is '>' even if the fit extrapolates", {
  x <- dose_series(); y <- four_pl(log10(x), 100, 70, log10(1), 1) ; set.seed(3); y <- y + rnorm(length(x), 0, 1)
  f <- fit_compound(data.frame(conc_uM = x, viability = y))
  expect_equal(f$ic50_qualifier, ">"); expect_true(f$emax_viability_pct > 50)
})
test_that("curve fit edge case: too few usable doses gives no IC50 at all", {
  g <- data.frame(conc_uM = rep(c(1, 0.3, 0.1), each = 2), viability = c(90, 95, 60, 55, 20, 25))
  f <- fit_compound(g)
  expect_equal(f$ic50_qualifier, "n/a"); expect_true(is.na(f$ic50_uM)); expect_equal(f$flags, "too_few_wells")
})
test_that("AUC is the trapezoid area over log10 dose scaled to 0-1 (hand check)", {
  g <- data.frame(conc_uM = rep(c(100, 10, 1, 0.1), each = 2), viability = rep(c(0, 0, 100, 100), each = 2))
  # means by dose (0.1,1,10,100) = 100,100,0,0 ; trapezoids over log-steps of 1: 1.0, 0.5, 0.0 ; total 1.5 / range 3 = 0.5
  expect_equal(fit_compound(g)$auc, 0.5)
  expect_equal(fit_compound(transform(g, viability = 100))$auc, 1)
})

# ---- plate orientation and layout (need the layout sheets that Script 1 read from your session) ----
test_that("a plate read turned 180 degrees is detected; a correctly oriented one is not", {
  skip_if_not(exists("LAYOUTS"))
  w <- well_table(LAYOUTS$A); m <- matrix(50000, 16, 24)
  for (i in seq_len(nrow(w))) m[match(w$row[i], ROWS), w$col[i]] <- switch(w$role[i], vehicle = 100000, kill = 1000, 50000)
  expect_false(detect_orientation(list(matrix = m, bad_wells = character()), w)$rotated)
  expect_true(detect_orientation(list(matrix = m[16:1, 24:1], bad_wells = character()), w)$rotated)
})
test_that("layout A: 8 compounds x 16 wells, highest dose first, controls where the CONTROLS table says", {
  skip_if_not(exists("LAYOUTS"))
  w <- well_table(LAYOUTS$A, "desc")
  expect_equal(sum(w$role == "vehicle"), 32); expect_equal(sum(w$role == "kill"), 32)
  expect_equal(length(unique(na.omit(w$compound))), 8)
  expect_equal(max(w$conc_uM[!is.na(w$compound) & w$compound == "trametinib"]), 1)
  expect_equal(length(layout_problems(LAYOUTS$A)), 0); expect_equal(length(layout_problems(LAYOUTS$B)), 0)
})

# ---- logging ----
test_that("logging: one JSON object per line with level, event and context", {
  n0 <- length(LOG_ENV$lines)
  log_event("WARN", "qc_decision", plate_id = "MC384-10237", zprime = 0.125)
  l <- LOG_ENV$lines[n0 + 1]; j <- jsonlite::fromJSON(l)
  expect_equal(j$level, "WARN"); expect_equal(j$event, "qc_decision"); expect_equal(j$plate_id, "MC384-10237"); expect_equal(j$zprime, 0.125)
  expect_equal(tail(log_table(), 1)$level, "WARN")
})

# ---- app input validation ----
TODAY <- as.Date("2026-12-15")
READ <- c("MC384-10240", "MC384-10241"); SHEET <- c("MC384-10240", "MC384-10241", "MC384-10242")
reg <- function(plate = "MC384-10240", date = as.Date("2026-12-14"), ini = "JK", existing = character())
  validate_registration(plate, date, ini, READ, SHEET, existing, TODAY)
test_that("register plate: only plate ID, date and initials; a valid entry is accepted and tidied (and reported)", {
  v <- reg(" mc384-10240 ", as.Date("2026-12-14"), " jk ")
  expect_true(v$ok); expect_equal(v$row$plate_id, "MC384-10240"); expect_equal(v$row$registered_by, "JK")
  expect_equal(v$row$registered_on, "2026-12-14"); expect_equal(names(v$row), c("plate_id", "registered_on", "registered_by")); expect_length(v$notes, 2)
})
test_that("register plate: malformed, duplicate, unknown plate IDs are rejected with a clear message", {
  expect_match(reg("MC384-1")$errors, "MC384-12345", all = FALSE)
  expect_match(reg("")$errors, "Plate ID is required", all = FALSE)
  expect_match(reg("MC384-10240", existing = "MC384-10240")$errors, "already registered", all = FALSE)
  expect_match(reg("MC384-10299")$errors, "No raw plate-reader data", all = FALSE)       # no reader data uploaded for it
  e <- validate_registration("MC384-10241", as.Date("2026-12-14"), "JK", READ, "MC384-10240", character(), TODAY)
  expect_false(e$ok); expect_match(e$errors, "not in the uploaded run sheet", all = FALSE)  # reader data but no run-sheet row
  expect_false(reg("MC384-10299")$ok); expect_null(reg("MC384-10299")$row)
})
test_that("register plate: the date must be real and not in the future", {
  expect_match(reg(date = as.Date("2027-01-01"))$errors, "future", all = FALSE)
  expect_match(reg(date = as.Date("1990-01-01"))$errors, "impossible", all = FALSE)
  expect_match(reg(date = NA)$errors, "registration date is required", all = FALSE)
  expect_true(reg(date = TODAY)$ok)                                                      # any date up to today is fine
})
test_that("register plate: initials are required, 2 to 5 letters", {
  expect_match(reg(ini = " ")$errors, "initials are required", all = FALSE)
  expect_match(reg(ini = "J")$errors, "2 to 5 letters", all = FALSE)
  expect_match(reg(ini = "J.K9")$errors, "2 to 5 letters", all = FALSE)
  expect_true(reg(ini = "ab")$ok)
})
test_that("well action: reason is required, well must exist, duplicates are rejected, bad rows are never stored", {
  known <- c("MC384-10233", "MC384-10234")
  ok <- validate_well_action("MC384-10233", "f17", "exclude", "bubble in well", known)
  expect_true(ok$ok); expect_equal(ok$row$well, "F17"); expect_length(ok$notes, 1)
  expect_match(validate_well_action("MC384-10233", "F17", "exclude", "", known)$errors, "reason", all = FALSE)
  expect_match(validate_well_action("MC384-10233", "F17", "exclude", "abc", known)$errors, "reason", all = FALSE)
  expect_match(validate_well_action("MC384-10233", "Z99", "exclude", "bubble in well", known)$errors, "not a well address", all = FALSE)
  expect_match(validate_well_action("MC384-99999", "F17", "exclude", "bubble in well", known)$errors, "not known", all = FALSE)
  expect_match(validate_well_action("MC384-10233", "F17", "delete", "bubble in well", known)$errors, "flag", all = FALSE)
  expect_null(validate_well_action("MC384-10233", "F17", "exclude", "", known)$row)
  expect_match(validate_well_action("MC384-10233", "F17", "exclude", "bubble in well", known, ok$row)$errors, "already has", all = FALSE)
  expect_true(validate_well_action("MC384-10233", "F17", "flag", "bubble in well", known, ok$row)$ok)     # a different action is allowed
})
test_that("audit trail: needs a user, and records who, what, when and why", {
  a <- audit_add(audit_empty(), "JK", "exclude_well", "MC384-10233 F17", "exclude", "bubble in well")
  expect_equal(nrow(a), 1); expect_equal(a$user_name, "JK"); expect_equal(a$reason, "bubble in well"); expect_s3_class(a$logged_at, "POSIXct")
  expect_error(audit_add(a, "  ", "x", "y"))
})


# ---- CSV reading, reference-file recognition, misspelled identifiers ----
test_that("CSV reading: delimiter is detected, quotes and blank trailing cells are kept, a BOM is removed", {
  expect_equal(sniff_sep("a,b,c\n1,2,3"), ","); expect_equal(sniff_sep("a\tb\n1\t2"), "\t"); expect_equal(sniff_sep("a;b\n1;2"), ";")
  expect_equal(split_row('a,"b, c",d,', ","), c("a", "b, c", "d", ""))
  expect_equal(split_row('x,"say ""hi""",y', ","), c("x", 'say "hi"', "y"))
  d <- read_table(as_text("\ufeffModel ID,Tissue,Diagnosis\nORG-1,Lung,\"Lung, KRAS (G12C)\"\nORG-2,Colon,"))
  expect_equal(names(d), c("model_id", "tissue", "diagnosis")); expect_equal(d$diagnosis[1], "Lung, KRAS (G12C)"); expect_true(is.na(d$diagnosis[2]))
  d2 <- read_table("Model ID,Tissue,Diagnosis\nORG-1,Breast,Invasive ductal carcinoma, HR+ (PIK3CA H1047R)")   # unquoted comma in the diagnosis
  expect_equal(d2$diagnosis, "Invasive ductal carcinoma, HR+ (PIK3CA H1047R)")
  expect_equal(nrow(read_table("a,b\n1,2\n,\n,,\n3,4")), 2)                                                   # empty spreadsheet rows are dropped
})
test_that("reader export: a comma-separated file, with Plate ID as 'key,value', parses like the tab version", {
  m <- flat(); m[2, 2] <- 777
  tab <- make_ls9(list(list(id = "MC384-10001", matrix = m, temp = 24)))
  csv <- gsub("\t", ",", tab); csv <- sub("Plate ID: MC384-10001", "Plate ID,MC384-10001,,,", csv, fixed = TRUE)
  csv <- gsub("Chamber Temp (C): 24", "Chamber Temp (C),24", csv, fixed = TRUE)
  a <- parse_lumiscan(tab, "t.txt")[[1]]; b <- parse_lumiscan(csv, "t.csv")[[1]]
  expect_equal(b$plate_id, "MC384-10001"); expect_equal(b$temp_c, 24); expect_equal(b$matrix, a$matrix); expect_equal(b$matrix[2, 2], 777)
  semi <- parse_lumiscan(gsub("\t", ";", tab), "s.csv")[[1]]; expect_equal(semi$matrix, a$matrix)
  noMarkers <- gsub("\\[(End )?Plate [0-9]+( of [0-9]+)?\\]", "", tab)                                       # no [Plate n of m] lines at all
  expect_equal(parse_lumiscan(noMarkers, "n.csv")[[1]]$plate_id, "MC384-10001")
})
test_that("plate IDs: formatting slips are tidied, one typo or one swap is matched, doubtful matches are refused", {
  expect_equal(tidy_barcode(c("mc384 10233", "MC38410233", "MC-384_10233", "MC384-1O233", " MC384-l0233 ", "MC384\u201310233")), rep("MC384-10233", 6))
  expect_equal(tidy_barcode("garbage"), "GARBAGE")
  known <- c("MC384-10233", "MC384-10234", "MC384-10450", "MC384-10600")
  expect_equal(match_barcode("MC384-10450", known)$how, "exact"); expect_equal(match_barcode("mc384 10450", known)$how, "tidied")
  m <- match_barcode("MC384-1045", known); expect_equal(m$how, "fuzzy"); expect_equal(m$id, "MC384-10450")        # one digit missing
  m <- match_barcode("MC384-10451", known); expect_equal(m$how, "fuzzy"); expect_equal(m$id, "MC384-10450")      # one wrong digit
  m <- match_barcode("MC384-10540", known); expect_equal(m$how, "fuzzy"); expect_equal(m$id, "MC384-10450")      # two digits swapped
  expect_equal(match_barcode("MC384-10235", known)$how, "ambiguous")      # one typo from 10233 AND from 10234: do not guess
  expect_equal(match_barcode("MC384-99999", known)$how, "none")
  expect_equal(tidy_model(c("org lu 014", "ORG_LU_014", " org-lu-014 ")), rep("ORG-LU-014", 3))
  expect_equal(canon_layout(c("A", " b ", "Layout-B", "LAYOUT_A")), c("A", "B", "B", "A"))
})
test_that("reads are matched to the run sheet by plate ID, and the original spelling is kept", {
  rd1 <- list(plate_id = "MC384-1235", raw_id = "MC384-1235", file = "f.csv")
  r <- map_read_ids(list(rd1), c("MC384-10235", "MC384-10240"))[[1]]
  expect_equal(r$plate_id, "MC384-10235"); expect_equal(r$raw_id, "MC384-1235"); expect_equal(r$id_fix, "fuzzy")
})
test_that("registration accepts a typo only when it matches one plate in the uploaded file, and says so", {
  v <- validate_registration("MC384-1024", as.Date("2026-12-14"), "JK", c("MC384-10240", "MC384-10399"), SHEET, character(), TODAY)
  expect_true(v$ok); expect_equal(v$row$plate_id, "MC384-10240"); expect_match(v$notes, "typo", all = FALSE)
  e <- validate_registration("MC384-10243", as.Date("2026-12-14"), "JK", c("MC384-10240", "MC384-10241"), SHEET, character(), TODAY)
  expect_false(e$ok); expect_match(e$errors, "several plates", all = FALSE)      # 10243 is one typo from both 10240 and 10241
})
test_that("reference files are recognised by their headings, whatever the file is called", {
  expect_equal(identify_reference("Model ID,Tissue,Diagnosis,Date Established,Status\nORG-1,Lung,x,1/1/2024,Active", "a1.csv"), "model_registry")
  expect_equal(identify_reference("Plate Barcode,Model,Layout,Seeded,Treated,Read,Operator,Comments\nMC384-1,ORG-1,A,1/1/2026,,,JK,", "final_v3.csv"), "run_sheet_text")
  expect_equal(identify_reference("run_id,screen,model_id,plate_barcode,read_date,ic50_um\nR1,S,O,M,d,1", "x.csv"), "run_history")
  expect_equal(identify_reference("sample_id,model_id,passage,gene,protein_change,vaf,depth\n", "s.csv"), "sequencing_snapshot")
  expect_equal(identify_reference("date,passage,event,split_ratio,basal_media_lot,supplement_lot\n", "c.csv"), "culture_log")
  expect_equal(identify_reference("Modl ID,Tisue,Diagnosis,Date Established,Status\n", "q.csv"), "model_registry")    # misspelled headings still count
  expect_true(is.na(identify_reference("a,b,c\n1,2,3", "random.csv")))
})
test_that("the layouts are built in: 2 layouts, 384 wells each, misspelled compound names corrected", {
  expect_equal(sort(names(LAYOUTS)), c("A", "B")); expect_equal(nrow(LAYOUTS$A$codes), 384); expect_equal(nrow(LAYOUTS$B$codes), 384)
  expect_true("Trametinb" %in% LAYOUTS$A$dilution$raw_name); expect_true("trametinib" %in% LAYOUTS$A$dilution$compound)
  expect_equal(sum(LAYOUTS$A$dilution$compound == "gemcitabine"), 1)             # "Gemcitabine " with a trailing space
  expect_equal(length(layout_problems(LAYOUTS$A)), 0); expect_equal(length(layout_problems(LAYOUTS$B)), 0)
  l <- parse_layout(paste(c(paste(c("", 1:24), collapse = ","), vapply(ROWS, function(r) paste(c(r, rep("dms0", 2), rep("TRA", 20), rep("sts", 2)), collapse = ","), "")), collapse = "\n"))
  expect_true(all(l$code[l$col %in% 1:2] == "DMSO")); expect_true(all(l$code[l$col %in% 23:24] == "STS"))   # DMS0 (zero) and sts are read as controls
})
})
res_df <- as.data.frame(LAST$get_results())
n_bad <- sum(res_df$failed) + sum(res_df$error)
cat(sprintf("\n%d tests, %d expectations failed or errored.\n", nrow(res_df), n_bad))
if (n_bad > 0 && !interactive()) quit(status = 1)          # so `docker run ... Rscript run_tests.R` fails when a test fails
