# =====================================================================================
# 01_pipeline.R  --  Script 1: pipeline functions, validation, logging, DuckDB schema, SQL queries
# Input files are CSV (tab-separated .txt also works: the delimiter is detected, not assumed).
# Needs R >= 4.1 and (once): install.packages(c("minpack.lm", "ggplot2", "DBI", "duckdb", "jsonlite"))
# The plate layouts (A and B), their dilution sheets and the CONTROLS tables are HARD-CODED below, so
# nothing has to exist in your R session. Everything else is uploaded in the web app (Script 2):
#   * the 3 raw plate-reader files (LS9_*.csv), one per plate you register
#   * the 5 reference files (model_registry, run_history, run_sheet, sequencing_snapshot, culture_log)
# Misspellings are handled: plate IDs (case, spaces, dashes, O/0 and I/1 slips, one wrong or swapped
# character), compound names, concentration units, model IDs, layout names, date formats.
# Every correction is reported in the app (Data issues tab), the logs and the database.
# Writes NOTHING to disk by itself: the database is built in memory and offered as a download in
# the app; logs are kept in memory (and written to a folder only if you call set_log_dir()).
# =====================================================================================
suppressPackageStartupMessages({
  library(minpack.lm); library(ggplot2); library(DBI); library(jsonlite)
})

# ---- Reading CSV text ------------------------------------------------------------------------
# A file is read as one block of ASCII text. The delimiter (comma, semicolon or tab) is detected from
# the file itself, quoted fields ("a, b") are respected, and a leading byte-order mark is removed.
norm_name <- function(x) sub("_(txt|csv)$", "", gsub("[^a-z0-9]+", "_", tolower(x)))
as_text <- function(x) {
  x <- paste(x, collapse = "\n")
  x <- gsub("[^\\x01-\\x7F]", "?", x, perl = TRUE, useBytes = TRUE)   # any non-ASCII byte -> "?" (so parsing never depends on the locale)
  sub("^\\?\\?\\?(?=[A-Za-z<\"\\[])", "", x, perl = TRUE)            # a UTF-8 byte-order mark at the start of a file became "???"
}
sniff_sep <- function(text) {
  ln <- strsplit(text, "\n", fixed = TRUE)[[1]]; ln <- head(ln[nzchar(trimws(ln))], 40)
  n <- c("\t" = 0, "," = 0, ";" = 0)
  for (s in names(n)) n[s] <- sum(nchar(ln) - nchar(gsub(s, "", ln, fixed = TRUE)))
  if (max(n) == 0) "," else names(n)[which.max(n)]            # ties go to tab, then comma
}
split_row <- function(line, sep) {            # one line -> fields; blank trailing fields are kept
  if (!grepl('"', line, fixed = TRUE)) { p <- strsplit(paste0(line, sep, "."), sep, fixed = TRUE)[[1]]; return(p[-length(p)]) }
  ch <- strsplit(line, "")[[1]]; n <- length(ch); out <- character(); cur <- character(); inq <- FALSE; i <- 1
  while (i <= n) {
    c1 <- ch[i]
    if (inq) { if (c1 == '"') { if (i < n && ch[i + 1] == '"') { cur <- c(cur, '"'); i <- i + 1 } else inq <- FALSE } else cur <- c(cur, c1) }
    else if (c1 == '"') inq <- TRUE
    else if (c1 == sep) { out <- c(out, paste(cur, collapse = "")); cur <- character() }
    else cur <- c(cur, c1)
    i <- i + 1
  }
  c(out, paste(cur, collapse = ""))
}
table_rows <- function(text, sep = sniff_sep(text)) {
  ln <- strsplit(gsub("\r", "", text, fixed = TRUE), "\n", fixed = TRUE)[[1]]
  ln <- ln[nzchar(gsub(paste0("[ ", sep, "\"]"), "", ln))]    # drop blank lines and ",,,," lines left by a spreadsheet
  lapply(ln, split_row, sep = sep)
}
snake <- function(x) gsub(" +", "_", tolower(trimws(gsub("[^A-Za-z0-9]+", " ", x))))   # "Model ID" -> "model_id"
read_table <- function(text, na_blank = TRUE) {        # header row + data rows -> data frame of text columns
  rows <- table_rows(text); if (!length(rows)) stop("The file is empty.", call. = FALSE)
  hdr <- rows[[1]]; while (length(hdr) && !nzchar(trimws(hdr[length(hdr)]))) hdr <- hdr[-length(hdr)]
  nm <- snake(hdr); w <- length(nm); di <- match("diagnosis", nm)
  body <- lapply(rows[-1], function(p) {
    if (length(p) > w && !is.na(di)) {              # an unquoted comma inside a diagnosis, e.g. "Invasive ductal carcinoma, HR+ (...)"
      k <- length(p) - w; p <- c(p[seq_len(di - 1)], paste(p[di:(di + k)], collapse = ","), p[-seq_len(di + k)])
    }
    p <- p[seq_len(w)]; p[is.na(p)] <- ""; p })
  m <- if (length(body)) do.call(rbind, body) else matrix(character(), 0, w)
  d <- as.data.frame(m, stringsAsFactors = FALSE); names(d) <- nm
  if (na_blank) d[] <- lapply(d, function(x) { x[!nzchar(trimws(x))] <- NA_character_; x })
  d
}

# ---- The 5 reference files ---------------------------------------------------------------------
# Uploaded in the app and kept as text in UPLOADS. A file is recognised by its column headings (so a
# file called anything.csv works, and a misspelled heading still counts); the file name is a fallback.
UPLOADS <- new.env()
REF_KEYS <- c("model_registry", "run_history", "run_sheet_text", "sequencing_snapshot", "culture_log")
REF_SIGNATURE <- list(
  model_registry      = c("model_id", "tissue", "diagnosis", "date_established", "status"),
  run_history         = c("run_id", "screen", "plate_barcode", "ic50_um", "plate_zprime"),
  run_sheet_text      = c("plate_barcode", "model", "layout", "seeded", "treated", "read"),
  sequencing_snapshot = c("sample_id", "gene", "protein_change", "vaf", "depth"),
  culture_log         = c("passage", "split_ratio", "basal_media_lot", "supplement_lot", "seeding_cells_per_well"))
identify_reference <- function(text, filename = "") {
  hdr <- tryCatch(snake(table_rows(text)[[1]]), error = function(e) character())
  score <- vapply(REF_SIGNATURE, function(sig) sum(vapply(sig, function(s)
    length(hdr) > 0 && any(adist(s, hdr) <= max(1, floor(nchar(s) * 0.25))), TRUE)), 0)
  if (max(score) >= 3 && sum(score == max(score)) == 1) return(REF_KEYS[which.max(score)])
  nm <- norm_name(filename); nm <- sub("^run_sheet$", "run_sheet_text", nm)
  hit <- REF_KEYS[vapply(REF_KEYS, function(k) grepl(k, nm, fixed = TRUE), TRUE)]
  if (length(hit)) hit[1] else NA_character_
}
have_ref   <- function(key) exists(key, envir = UPLOADS, inherits = FALSE)
ref_text   <- function(key) if (have_ref(key)) get(key, envir = UPLOADS) else
  stop("The reference file '", key, "' has not been uploaded.", call. = FALSE)
ref_table  <- function(key, na_blank = TRUE) read_table(ref_text(key), na_blank)
# Optional, for use outside the app (tests, console): load reference files from paths you give.
load_reference_files <- function(paths) {
  out <- data.frame(file = basename(paths), as = NA_character_, stringsAsFactors = FALSE)
  for (i in seq_along(paths)) {
    txt <- as_text(readLines(paths[i], warn = FALSE, encoding = "UTF-8")); k <- identify_reference(txt, paths[i])
    out$as[i] <- k; if (!is.na(k)) assign(k, txt, envir = UPLOADS)
  }
  out
}

# ---- Structured logging -------------------------------------------------------------------
# One JSON object per line: {"time":..., "level":"INFO|WARN|ERROR", "event":..., <context fields>}.
# Every line goes to the R console and is kept in memory (LOG_ENV$lines; the app can download it).
# To ALSO write logs/pipeline.jsonl on disk, call set_log_dir("logs") once.
LOG_ENV <- new.env(); LOG_ENV$lines <- character(); LOG_ENV$dir <- NULL; LOG_ENV$console <- TRUE
set_log_dir <- function(dir) { dir.create(dir, recursive = TRUE, showWarnings = FALSE); LOG_ENV$dir <- dir; invisible(dir) }
log_event <- function(level, event, ...) {
  rec <- c(list(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), level = level, event = event), list(...))
  line <- as.character(toJSON(rec, auto_unbox = TRUE, na = "null", null = "null", digits = 6))
  LOG_ENV$lines <- c(LOG_ENV$lines, line)
  if (isTRUE(LOG_ENV$console)) cat(line, "\n", sep = "")
  if (!is.null(LOG_ENV$dir)) cat(line, "\n", file = file.path(LOG_ENV$dir, "pipeline.jsonl"), append = TRUE, sep = "")
  invisible(line)
}
log_table <- function() {            # the log as a data frame, for display in the app
  if (!length(LOG_ENV$lines)) return(data.frame(time = character(), level = character(), event = character(), detail = character()))
  do.call(rbind, lapply(LOG_ENV$lines, function(l) {
    r <- fromJSON(l)
    rest <- r[-(1:3)]
    data.frame(time = r$time, level = r$level, event = r$event,
               detail = paste(names(rest), vapply(rest, function(v) paste(v, collapse = ","), ""), sep = "=", collapse = "; "),
               stringsAsFactors = FALSE)
  }))
}

# ---- Identifier canonicalisation and input validation (used by the app and the tests) ------
BARCODE_RE <- "^MC384-[0-9]{5}$"
MODEL_RE   <- "^ORG-[A-Z]{2}-[0-9]{3}$"

# Plate IDs: "mc384 10233", "MC38410233", "MC-384_10233", "MC384-1O233" (letter O for zero) and
# "MC384-l0233" (l or I for one) are all read as MC384-10233. Anything else is only upper-cased and trimmed.
tidy_barcode <- function(x) vapply(as.character(x), function(v) {
  if (is.na(v)) return(NA_character_)
  s <- toupper(gsub("[^A-Za-z0-9]", "", v)); m <- regmatches(s, regexec("^MC384([0-9OIL]{5})$", s))[[1]]
  if (length(m) == 2) paste0("MC384-", chartr("OIL", "011", m[2])) else toupper(trimws(v))
}, "", USE.NAMES = FALSE)
normalize_barcode <- tidy_barcode
# Known IDs that are one wrong, missing or extra character away, or one swap of two characters away.
near_barcodes <- function(x, known) {
  known <- unique(known[!is.na(known)]); if (!length(known) || is.na(x) || !nzchar(x)) return(character())
  d <- drop(adist(x, known)); chars <- function(s) sort(strsplit(s, "")[[1]])
  swap <- d == 2 & vapply(known, function(k) identical(chars(k), chars(x)), TRUE)
  known[d <= 1 | swap]
}
# How does a typed or read plate ID relate to a list of known IDs?
#   exact | tidied (formatting only) | fuzzy (one typo, a single close ID) | ambiguous (several close IDs) | none
match_barcode <- function(x, known) {
  t <- tidy_barcode(x); known <- unique(known[!is.na(known)])
  if (t %in% known) return(list(id = t, how = if (identical(t, trimws(as.character(x)))) "exact" else "tidied", candidates = t))
  nb <- near_barcodes(t, known)
  if (length(nb) == 1) return(list(id = nb, how = "fuzzy", candidates = nb))
  list(id = t, how = if (length(nb) > 1) "ambiguous" else "none", candidates = nb)
}
# Model IDs: "org lu 014", "ORG_LU_014" -> ORG-LU-014
tidy_model <- function(x) vapply(as.character(x), function(v) {
  if (is.na(v)) return(NA_character_)
  s <- toupper(gsub("[^A-Za-z0-9]", "", v)); m <- regmatches(s, regexec("^ORG([A-Z]{2})([0-9]{3})$", s))[[1]]
  if (length(m) == 3) paste0("ORG-", m[2], "-", m[3]) else toupper(trimws(v))
}, "", USE.NAMES = FALSE)
normalize_model_id <- tidy_model
# Layout names: "A", "a ", "Layout-A", "LAYOUT_B" -> A / B
canon_layout <- function(x) sub("^LAYOUT[-_ ]*", "", toupper(trimws(as.character(x))))
# Reads carry the ID as written in the file (raw_id) and the ID they are filed under (plate_id).
# Given the run-sheet IDs, a misspelled read ID is mapped to the one close run-sheet ID (if there is exactly one).
map_read_ids <- function(reads, sheet_ids = character()) lapply(reads, function(r) {
  raw <- if (is.null(r$raw_id)) r$plate_id else r$raw_id
  m <- match_barcode(raw, sheet_ids); r$raw_id <- raw; r$plate_id <- m$id; r$id_fix <- m$how; r$id_candidates <- m$candidates; r
})
normalize_well <- function(x) vapply(x, function(w) {        # "a1" -> "A01"; NA if not a 384-well address
  w <- toupper(trimws(w)); m <- regmatches(w, regexec("^([A-P])0*([0-9]{1,2})$", w))[[1]]
  if (length(m) != 3) return(NA_character_)
  n <- as.integer(m[3]); if (n < 1 || n > 24) NA_character_ else sprintf("%s%02d", m[2], n)
}, "", USE.NAMES = FALSE)

s1 <- function(x) if (is.null(x) || !length(x) || is.na(x[1])) "" else trimws(as.character(x[1]))

# Registering a plate needs exactly three things: the plate barcode, the date it is registered in the
# app, and the registering person's initials. The plate must have raw reader data in the ONE reader file
# uploaded for it and must be listed in the run sheet (which supplies model, layout and dates).
# Bad input is REJECTED with a message, never stored. Harmless tidying (case, spaces) is reported in `notes`.
validate_registration <- function(plate_id, registered_on, initials, read_ids, sheet_ids, existing_ids, today = Sys.Date()) {
  errors <- character(); notes <- character()
  raw <- s1(plate_id); read_ids <- tidy_barcode(read_ids); sheet_ids <- tidy_barcode(sheet_ids)
  m <- match_barcode(raw, read_ids); pid <- m$id            # typos are matched against the plates in the uploaded reader file
  if (!nzchar(raw)) errors <- c(errors, "Plate ID is required.") else {
    if (m$how == "tidied") notes <- c(notes, sprintf("Plate ID '%s' was tidied to '%s'.", raw, pid))
    if (m$how == "fuzzy")  notes <- c(notes, sprintf("Plate ID '%s' looks like a typo. It was matched to %s, the only close plate in the uploaded reader file. Check that is the plate you meant.", raw, pid))
    if (m$how == "ambiguous") errors <- c(errors, sprintf("Plate ID '%s' is close to several plates in the reader file (%s). Type the exact ID.", raw, paste(m$candidates, collapse = ", ")))
    else if (!grepl(BARCODE_RE, pid)) errors <- c(errors, sprintf("Plate ID '%s' must look like MC384-12345 (MC384- and 5 digits).", pid))
    else if (pid %in% tidy_barcode(existing_ids)) errors <- c(errors, sprintf("Plate %s is already registered.", pid))
    else {
      if (!pid %in% read_ids) errors <- c(errors, sprintf("No raw plate-reader data for %s was found in the uploaded reader file. Upload the file that holds this plate.", pid))
      if (!pid %in% sheet_ids) errors <- c(errors, sprintf("Plate %s is not in the uploaded run sheet, so its model, layout and dates are unknown.", pid))
    }
  }
  d <- tryCatch(as.Date(registered_on), error = function(err) as.Date(NA))
  if (!length(d) || is.na(d)) errors <- c(errors, "A registration date is required and must be a real date.")
  else if (d > today) errors <- c(errors, sprintf("The registration date %s is in the future.", format(d)))
  else if (d < as.Date("2000-01-01")) errors <- c(errors, sprintf("The registration date %s is impossible (before 2000).", format(d)))
  ini <- toupper(gsub("\\s", "", s1(initials)))
  if (!nzchar(ini)) errors <- c(errors, "Your initials are required.")
  else if (!grepl("^[A-Z]{2,5}$", ini)) errors <- c(errors, "Initials must be 2 to 5 letters, e.g. JK.")
  else if (ini != s1(initials)) notes <- c(notes, sprintf("Initials '%s' were tidied to '%s'.", s1(initials), ini))
  ok <- !length(errors)
  list(ok = ok, errors = errors, notes = notes, warnings = character(),
       row = if (ok) data.frame(plate_id = pid, registered_on = format(d), registered_by = ini, stringsAsFactors = FALSE) else NULL)
}

# Flag (keep in analysis, mark) or exclude (remove from QC and fitting) one well, with a required reason.
validate_well_action <- function(plate_id, well, action, reason, known_plates, existing = NULL) {
  errors <- character(); notes <- character()
  pid <- normalize_barcode(s1(plate_id))
  if (!pid %in% known_plates) errors <- c(errors, sprintf("Plate '%s' is not known; choose a plate from the list.", pid))
  w <- normalize_well(s1(well))
  if (is.na(w)) errors <- c(errors, sprintf("'%s' is not a well address. Use a letter A-P and a number 1-24, e.g. F17.", s1(well)))
  else if (w != s1(well)) notes <- c(notes, sprintf("Well '%s' was read as %s.", s1(well), w))
  if (!s1(action) %in% c("flag", "exclude")) errors <- c(errors, "Action must be 'flag' or 'exclude'.")
  rs <- s1(reason)
  if (nchar(rs) < 5) errors <- c(errors, "A reason of at least 5 characters is required.")
  if (!is.na(w) && !is.null(existing) && nrow(existing) &&
      any(existing$plate_id == pid & existing$well == w & existing$action == s1(action)))
    errors <- c(errors, sprintf("Well %s on %s already has a '%s' entry.", w, pid, s1(action)))
  ok <- !length(errors)
  list(ok = ok, errors = errors, notes = notes,
       row = if (ok) data.frame(plate_id = pid, well = w, action = s1(action), reason = rs, stringsAsFactors = FALSE) else NULL)
}

# ---- Audit trail: who, what, when, why -----------------------------------------------------
audit_empty <- function() data.frame(audit_id = integer(), logged_at = as.POSIXct(character()), user_name = character(),
                                     action = character(), object = character(), detail = character(), reason = character(),
                                     stringsAsFactors = FALSE)
audit_add <- function(audit, user, action, object, detail = "", reason = "") {
  stopifnot(nzchar(trimws(user)))
  rbind(audit, data.frame(audit_id = nrow(audit) + 1L, logged_at = Sys.time(), user_name = trimws(user), action = action,
                          object = object, detail = detail, reason = reason, stringsAsFactors = FALSE))
}

# The CONTROLS tables (the same for every plate that uses the layout), typed in as CSV.
CONTROLS_TEXT <- list(
  A = paste(c("CONTROLS", "Columns,Rows,Content,Conc,Units",
              "1-2,A-P,DMSO (vehicle),0.1,% v/v",
              "23-24,A-P,Staurosporine (kill control),10,uM"), collapse = "\n"),
  B = paste(c("CONTROLS", "Columns,Rows,Content,Conc,Units",
              "1,A-H,DMSO (vehicle),0.1,% v/v",
              "1,I-P,Staurosporine,10,uM",
              "24,A-H,Staurosporine,10,uM",
              "24,I-P,DMSO (vehicle),0.1,% v/v",
              "12-13,A-P,Media only (no cells)"), collapse = "\n"))

# The four layout sheets, hard-coded exactly as supplied (including their misspellings, e.g. "Trametinb",
# "Gemcitabine " with a trailing space, "osimertinib" in lower case, and four spellings of micromolar).
# The pipeline corrects these when it reads them and reports each correction.
LAYOUT_TEXT <- list(
  A = c(
    ",1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24",
    "A,DMSO,DMSO,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,STS,STS",
    "B,DMSO,DMSO,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,STS,STS",
    "C,DMSO,DMSO,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,STS,STS",
    "D,DMSO,DMSO,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,SOT,STS,STS",
    "E,DMSO,DMSO,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,STS,STS",
    "F,DMSO,DMSO,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,GEM,STS,STS",
    "G,DMSO,DMSO,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,STS,STS",
    "H,DMSO,DMSO,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,OXA,STS,STS",
    "I,DMSO,DMSO,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,STS,STS",
    "J,DMSO,DMSO,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,STS,STS",
    "K,DMSO,DMSO,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,STS,STS",
    "L,DMSO,DMSO,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,PTX,STS,STS",
    "M,DMSO,DMSO,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,STS,STS",
    "N,DMSO,DMSO,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,STS,STS",
    "O,DMSO,DMSO,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,STS,STS",
    "P,DMSO,DMSO,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,OSI,STS,STS"
  ),
  A_dilution = c(
    "A,Trametinb,1,\u00b5M,3-fold,3\u201312,13\u201322",
    "B,,,,,,",
    "C,Sotorasib,10,uM,3-fold,3\u201312,13\u201322",
    "D,,,,,,",
    "E,Gemcitabine ,1,\u00b5M,3-fold,3\u201312,13\u201322",
    "F,,,,,,",
    "G,Oxaliplatin,30,\u00b5M,3-fold,3\u201312,13\u201322",
    "H,,,,,,",
    "I,5-FU,100,\u00b5M,3-fold,3\u201312,13\u201322",
    "J,,,,,,",
    "K,Paclitaxel,100,nM,3-fold,3\u201312,13\u201322",
    "L,,,,,,",
    "M,Olaparib,30,\u03bcM,3-fold,3\u201312,13\u201322",
    "N,,,,,,",
    "O,osimertinib,1000,nM,3-fold,3\u201312,13\u201322",
    "P,,,,,,"
  ),
  B = c(
    ",1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24",
    "A,DMSO,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,media,media,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,STS",
    "B,DMSO,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,media,media,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,TRA,STS",
    "C,DMSO,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,media,media,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,STS",
    "D,DMSO,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,media,media,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,CIS,STS",
    "E,DMSO,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,media,media,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,STS",
    "F,DMSO,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,media,media,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,SN38,STS",
    "G,DMSO,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,media,media,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,STS",
    "H,DMSO,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,media,media,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,ALP,STS",
    "I,STS,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,media,media,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,DMSO",
    "J,STS,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,media,media,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,PAL,DMSO",
    "K,STS,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,media,media,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DMSO",
    "L,STS,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,media,media,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DOC,DMSO",
    "M,STS,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,media,media,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,DMSO",
    "N,STS,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,media,media,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,5FU,DMSO",
    "O,STS,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,media,media,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,DMSO",
    "P,STS,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,media,media,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,OLA,DMSO"
  ),
  B_dilution = c(
    "Plate rows,Compound,Max conc,Units,Dilution,Block 1 cols,Block 2 cols",
    "A,Trametinib,1,\u00b5M,1:3,2\u201311,14\u201323",
    "B,,,,,,",
    "C,Cisplatin,100,uM,1:3,2\u201311,14\u201323",
    "D,,,,,,",
    "E,SN38,1000,nM,1:3,2\u201311,14\u201323",
    "F,,,,,,",
    "G,Alpelisib,10,\u00b5M,1:3,2\u201311,14\u201323",
    "H,,,,,,",
    "I,Palbociclib,10,\u00b5M,1:2,2\u201311,14\u201323",
    "J,,,,,,",
    "K,Docetaxel,100,nM,1:3,2\u201311,14\u201323",
    "L,,,,,,",
    "M,5-Fluorouracil,100,uM,1:3,2\u201311,14\u201323",
    "N,,,,,,",
    "O,Olaparib,30,uM,1:3,2\u201311,14\u201323",
    "P,,,,,,"
  )
)

# ---- DuckDB schema -------------------------------------------------------------------------
# 12 tables. Facts live in one place: plate-level QC is in plate_analysis only, IC50s are in
# response only, the instrument/technician exclusions are in well_action only.
SCHEMA_SQL <- r"---(CREATE TABLE model (                    -- one patient-derived organoid model
  model_id          VARCHAR PRIMARY KEY,
  tissue            VARCHAR NOT NULL,
  diagnosis         VARCHAR NOT NULL,
  established       DATE NOT NULL,
  status            VARCHAR NOT NULL
);

CREATE TABLE model_driver (             -- driver named in the registry diagnosis, e.g. KRAS G12C
  model_id          VARCHAR NOT NULL REFERENCES model (model_id),
  gene              VARCHAR NOT NULL,
  aa_change         VARCHAR,            -- NULL when the registry names only the gene (BRCA1)
  PRIMARY KEY (model_id, gene)
);

CREATE TABLE compound (
  compound          VARCHAR PRIMARY KEY,
  target_gene       VARCHAR,            -- NULL for compounds with no single gene target
  mechanism         VARCHAR NOT NULL
);

CREATE TABLE culture_event (            -- culture log of ORG-CR-031
  event_id          INTEGER PRIMARY KEY,
  model_id          VARCHAR NOT NULL REFERENCES model (model_id),
  event_date        DATE NOT NULL,
  passage           INTEGER NOT NULL,
  event             VARCHAR NOT NULL,   -- thaw, split, freeze, seed_plate, sample
  split_ratio       VARCHAR,
  days_since_split  INTEGER,
  seeding_cells     INTEGER,
  viability_pct     DOUBLE,
  media_lot         VARCHAR,
  supplement_lot    VARCHAR,
  operator          VARCHAR,
  notes             VARCHAR
);

CREATE TABLE sequencing_variant (
  sample_id         VARCHAR NOT NULL,
  model_id          VARCHAR NOT NULL REFERENCES model (model_id),
  passage           INTEGER NOT NULL,
  collection_date   DATE NOT NULL,
  gene              VARCHAR NOT NULL,
  protein_change    VARCHAR NOT NULL,   -- 'R273H' (the leading 'p.' is removed)
  variant_class     VARCHAR NOT NULL,
  vaf               DOUBLE NOT NULL,
  depth             INTEGER NOT NULL,
  alt_reads         INTEGER NOT NULL,
  PRIMARY KEY (sample_id, gene, protein_change)
);

CREATE TABLE plate (                    -- one physical plate (run sheet or run history), registration is recorded here
  plate_id          VARCHAR PRIMARY KEY,
  model_id          VARCHAR REFERENCES model (model_id),
  layout            VARCHAR,
  seeded            DATE, treated DATE, read_date DATE,
  operator          VARCHAR,
  plate_status      VARCHAR NOT NULL,   -- ok, myco_pending, discarded
  comments          VARCHAR,
  source            VARCHAR NOT NULL,   -- 'run_sheet' or 'run_history'
  registered_on     DATE,               -- date entered when the plate was registered in the app, NULL if never registered
  registered_by     VARCHAR             -- initials of the person who registered it
);

CREATE TABLE plate_analysis (           -- plate-level QC of one analysis of one plate
  analysis_source   VARCHAR NOT NULL,   -- 'run_history' (earlier analysis) or 'pipeline_v2' (this pipeline)
  plate_id          VARCHAR NOT NULL REFERENCES plate (plate_id),
  run_id            VARCHAR,
  screen            VARCHAR,
  analysis_version  VARCHAR,
  passage           INTEGER,
  seeding_cells     INTEGER,
  plate_zprime      DOUBLE,
  plate_qc          VARCHAR,            -- PASS / FAIL under that analysis' own rule
  qc_rule           VARCHAR,
  vehicle_mean_rlu  DOUBLE,
  kill_mean_rlu     DOUBLE,
  vehicle_cv_pct    DOUBLE,
  kill_cv_pct       DOUBLE,
  signal_to_background DOUBLE,
  chamber_temp_c    DOUBLE,
  rotated_180       BOOLEAN,
  n_unreadable_wells INTEGER,
  n_excluded_wells  INTEGER,
  PRIMARY KEY (analysis_source, plate_id)
);

CREATE TABLE response (                 -- one IC50/Emax/AUC per plate x compound x analysis
  analysis_source   VARCHAR NOT NULL,
  plate_id          VARCHAR NOT NULL,
  compound          VARCHAR NOT NULL REFERENCES compound (compound),
  ic50_uM           DOUBLE,             -- NULL when too few wells, at '>' this is the top dose, not an estimate
  ic50_qualifier    VARCHAR NOT NULL,   -- '=' measured, '>' above tested range, '<' below, 'n/a' not fitted
  emax_viability    DOUBLE,             -- mean % viability at the top dose
  auc               DOUBLE,             -- area under mean viability vs log10 dose, scaled 0-1 (1 = no effect)
  hill              DOUBLE,
  r_squared         DOUBLE,
  flags             VARCHAR,
  PRIMARY KEY (analysis_source, plate_id, compound),
  FOREIGN KEY (analysis_source, plate_id) REFERENCES plate_analysis (analysis_source, plate_id)
);

CREATE TABLE plate_well (               -- one row per well of every plate read analysed by this pipeline
  plate_id          VARCHAR NOT NULL REFERENCES plate (plate_id),
  well              VARCHAR NOT NULL,
  well_row          VARCHAR NOT NULL,
  well_col          INTEGER NOT NULL,
  role              VARCHAR NOT NULL,   -- treated, vehicle, kill, media, empty
  compound          VARCHAR,
  conc_uM           DOUBLE,
  rlu               DOUBLE,             -- raw signal, kept even for excluded wells
  viability_pct     DOUBLE,
  well_status       VARCHAR NOT NULL,   -- ok, unreadable, excluded, flagged
  status_reason     VARCHAR,
  PRIMARY KEY (plate_id, well)
);

CREATE TABLE well_action (              -- wells flagged or excluded by a technician, with the reason
  action_id         INTEGER PRIMARY KEY,
  plate_id          VARCHAR NOT NULL REFERENCES plate (plate_id),
  well              VARCHAR NOT NULL,
  action            VARCHAR NOT NULL,   -- flag or exclude
  reason            VARCHAR NOT NULL,
  entered_by        VARCHAR NOT NULL,
  entered_at        TIMESTAMP NOT NULL
);

CREATE TABLE data_correction (          -- every change, drop or inference the pipeline made, and why
  correction_id     INTEGER PRIMARY KEY,
  item              VARCHAR NOT NULL,
  source            VARCHAR NOT NULL,
  kind              VARCHAR NOT NULL,   -- correction, decision, exclusion, qc, note, problem, flag, info
  description       VARCHAR NOT NULL
);

CREATE TABLE audit_log (                -- every manual edit made in the app
  audit_id          INTEGER PRIMARY KEY,
  logged_at         TIMESTAMP NOT NULL,
  user_name         VARCHAR NOT NULL,
  action            VARCHAR NOT NULL,
  object            VARCHAR NOT NULL,
  detail            VARCHAR,
  reason            VARCHAR
);)---"

# R type of each column (c character, n number, i integer, d Date, t timestamp, l logical): write_db()
# coerces to these so the database never sees a stray logical NA column.
TABLE_TYPES <- list(
  model = c(model_id="c", tissue="c", diagnosis="c", established="d", status="c"),
  model_driver = c(model_id="c", gene="c", aa_change="c"),
  compound = c(compound="c", target_gene="c", mechanism="c"),
  culture_event = c(event_id="i", model_id="c", event_date="d", passage="i", event="c", split_ratio="c", days_since_split="i",
                    seeding_cells="i", viability_pct="n", media_lot="c", supplement_lot="c", operator="c", notes="c"),
  sequencing_variant = c(sample_id="c", model_id="c", passage="i", collection_date="d", gene="c", protein_change="c",
                         variant_class="c", vaf="n", depth="i", alt_reads="i"),
  plate = c(plate_id="c", model_id="c", layout="c", seeded="d", treated="d", read_date="d", operator="c", plate_status="c",
            comments="c", source="c", registered_on="d", registered_by="c"),
  plate_analysis = c(analysis_source="c", plate_id="c", run_id="c", screen="c", analysis_version="c", passage="i", seeding_cells="i",
                     plate_zprime="n", plate_qc="c", qc_rule="c", vehicle_mean_rlu="n", kill_mean_rlu="n", vehicle_cv_pct="n",
                     kill_cv_pct="n", signal_to_background="n", chamber_temp_c="n", rotated_180="l", n_unreadable_wells="i",
                     n_excluded_wells="i"),
  response = c(analysis_source="c", plate_id="c", compound="c", ic50_uM="n", ic50_qualifier="c", emax_viability="n", auc="n",
               hill="n", r_squared="n", flags="c"),
  plate_well = c(plate_id="c", well="c", well_row="c", well_col="i", role="c", compound="c", conc_uM="n", rlu="n",
                 viability_pct="n", well_status="c", status_reason="c"),
  well_action = c(action_id="i", plate_id="c", well="c", action="c", reason="c", entered_by="c", entered_at="t"),
  data_correction = c(correction_id="i", item="c", source="c", kind="c", description="c"),
  audit_log = c(audit_id="i", logged_at="t", user_name="c", action="c", object="c", detail="c", reason="c"))

# ---- SQL queries (DuckDB) -------------------------------------------------------------------
QUERIES_SQL <- r"---(-- name: q01_plate_inventory
-- Which plates exist, what happened to them, and did they pass QC under this pipeline?
SELECT p.plate_id, p.model_id, p.layout, p.plate_status, p.source, p.registered_on, p.registered_by,
       a.plate_zprime AS zprime, a.plate_qc AS qc, a.n_excluded_wells
FROM plate AS p
LEFT JOIN plate_analysis AS a ON a.plate_id = p.plate_id AND a.analysis_source = 'pipeline_v2'
ORDER BY p.plate_id;

-- name: q02_registry_drivers_confirmed_by_sequencing
-- ORG-CR-031 is the only model with sequencing. Is its registry driver (KRAS G12D) actually seen,
-- and in how many reads?
SELECT d.model_id, d.gene, d.aa_change, s.sample_id, s.passage, s.vaf, s.depth
FROM model_driver AS d
JOIN sequencing_variant AS s
  ON s.model_id = d.model_id AND s.gene = d.gene AND s.protein_change = d.aa_change
ORDER BY s.passage;

-- name: q03_clonal_change_between_passages
-- Same variant in the P8 and P17 samples: how did its allele fraction move? Germline SNPs are
-- excluded; a variant seen at only one time point appears with NULL in the other.
WITH p8 AS  (SELECT * FROM sequencing_variant WHERE sample_id = 'SEQ-031-P8'  AND variant_class <> 'germline_snp'),
     p17 AS (SELECT * FROM sequencing_variant WHERE sample_id = 'SEQ-031-P17' AND variant_class <> 'germline_snp')
SELECT COALESCE(p8.model_id, p17.model_id)                 AS model_id,
       COALESCE(p8.gene, p17.gene)                       AS gene,
       COALESCE(p8.protein_change, p17.protein_change)   AS change,
       p8.vaf AS vaf_p8, p17.vaf AS vaf_p17,
       ROUND(p17.vaf - p8.vaf, 2)                        AS vaf_change,
       ROUND(p17.vaf * 1.0 / p8.vaf, 1)                  AS fold_change,
       p17.alt_reads AS alt_reads_p17
FROM p8
LEFT JOIN p17 ON p17.gene = p8.gene AND p17.protein_change = p8.protein_change
UNION ALL
SELECT p17.model_id, p17.gene, p17.protein_change, NULL, p17.vaf, NULL, NULL, p17.alt_reads
FROM p17
LEFT JOIN p8 ON p8.gene = p17.gene AND p8.protein_change = p17.protein_change
WHERE p8.gene IS NULL
ORDER BY vaf_change DESC;

-- name: q04_confident_variant_calls
-- Calls with too little evidence (depth < 100 or < 10 supporting reads): the 3-read NOTCH1 call at
-- P8 and the 1-read ARID1A frameshift at P17 (depth 40).
SELECT sample_id, model_id, gene, protein_change, vaf, depth, alt_reads,
       CASE WHEN depth >= 100 AND alt_reads >= 10 THEN 'confident' ELSE 'low evidence' END AS call_quality
FROM sequencing_variant
WHERE variant_class <> 'germline_snp'
  AND NOT (depth >= 100 AND alt_reads >= 10)
ORDER BY sample_id, vaf DESC;

-- name: q05_trametinib_over_time_with_nearest_sequencing
-- Trametinib IC50 on ORG-CR-031 in every analysis, next to the MAP2K1 Q56P allele fraction of the
-- sequencing sample collected closest in time to that plate's read date.
WITH runs AS (
  SELECT r.plate_id, p.model_id, a.run_id, a.screen, r.analysis_source, a.passage, a.seeding_cells,
         r.ic50_qualifier, r.ic50_uM, r.emax_viability, p.read_date
  FROM response AS r
  JOIN plate_analysis AS a ON a.analysis_source = r.analysis_source AND a.plate_id = r.plate_id
  JOIN plate AS p ON p.plate_id = r.plate_id
  WHERE r.compound = 'trametinib' AND p.model_id = 'ORG-CR-031'
),
ranked AS (
  SELECT runs.*, s.sample_id, s.vaf AS q56p_vaf,
         ROW_NUMBER() OVER (PARTITION BY runs.plate_id, runs.analysis_source
                            ORDER BY ABS(runs.read_date - s.collection_date)) AS nearest
  FROM runs
  JOIN sequencing_variant AS s ON s.gene = 'MAP2K1' AND s.protein_change = 'Q56P'
)
SELECT read_date, plate_id, model_id, analysis_source, screen, passage, seeding_cells,
       ic50_qualifier || CAST(ic50_uM AS VARCHAR) AS trametinib_ic50_uM, ROUND(emax_viability, 1) AS emax_pct,
       sample_id AS nearest_seq_sample, q56p_vaf
FROM ranked
WHERE nearest = 1
ORDER BY read_date, analysis_source;

-- name: q06_confounders_across_runs
-- What else changed between the spring and autumn runs of ORG-CR-031? Density, vehicle signal,
-- QC threshold and reagent lots all moved at once, so the IC50 shift is not attributable to
-- one cause from these data alone.
WITH lots AS (
  SELECT a.plate_id,
         e.media_lot || ' / ' || e.supplement_lot AS lots_in_use,
         ROW_NUMBER() OVER (PARTITION BY a.plate_id ORDER BY e.event_date DESC, e.event_id DESC) AS rn
  FROM plate_analysis AS a
  JOIN plate AS p ON p.plate_id = a.plate_id
  JOIN culture_event AS e ON e.model_id = p.model_id AND e.event_date <= p.read_date
  WHERE a.analysis_source = 'run_history' AND p.model_id = 'ORG-CR-031'
)
SELECT p.read_date, a.plate_id, p.model_id, a.analysis_version, a.seeding_cells,
       ROUND(a.plate_zprime, 2) AS zprime, a.plate_qc, ROUND(a.vehicle_mean_rlu) AS vehicle_rlu, l.lots_in_use
FROM plate_analysis AS a
JOIN plate AS p ON p.plate_id = a.plate_id
LEFT JOIN lots AS l ON l.plate_id = a.plate_id AND l.rn = 1
WHERE a.analysis_source = 'run_history' AND p.model_id = 'ORG-CR-031'
ORDER BY p.read_date;

-- name: q07_qc_under_old_vs_current_threshold
-- Spring run R1 passed under v1.2 (Z' >= 0.3) but fails the current rule (Z' >= 0.5).
SELECT a.run_id, a.plate_id, p.model_id, a.analysis_version, a.plate_zprime, a.plate_qc AS qc_at_the_time,
       CASE WHEN a.plate_zprime >= 0.5 THEN 'PASS' ELSE 'FAIL' END AS qc_at_zprime_0_5
FROM plate_analysis AS a JOIN plate AS p ON p.plate_id = a.plate_id
WHERE a.analysis_source = 'run_history'
ORDER BY a.run_id;

-- name: q08_target_biomarker_concordance
-- For compounds with a single gene target: is the model carrying a registry driver in that gene
-- more sensitive than the other models? Ranks IC50 within each compound (1 = most sensitive).
-- Only plates that pass this pipeline's QC are used.
WITH usable AS (
  SELECT r.compound, r.plate_id, p.model_id, r.ic50_qualifier, r.ic50_uM, c.target_gene
  FROM response AS r
  JOIN plate_analysis AS a ON a.analysis_source = r.analysis_source AND a.plate_id = r.plate_id
  JOIN plate AS p ON p.plate_id = r.plate_id
  JOIN compound AS c ON c.compound = r.compound
  WHERE r.analysis_source = 'pipeline_v2' AND a.plate_qc = 'PASS' AND c.target_gene IS NOT NULL
)
SELECT u.compound, u.target_gene, u.model_id,
       COALESCE(d.gene || ' ' || COALESCE(d.aa_change, 'altered'), '-') AS registry_driver_in_target,
       u.ic50_qualifier || CAST(ROUND(u.ic50_uM, 4) AS VARCHAR) AS ic50_uM,
       RANK() OVER (PARTITION BY u.compound ORDER BY u.ic50_uM) AS sensitivity_rank,
       COUNT(*) OVER (PARTITION BY u.compound)                   AS n_models
FROM usable AS u
LEFT JOIN model_driver AS d ON d.model_id = u.model_id AND d.gene = u.target_gene
WHERE u.compound IN (SELECT compound FROM usable GROUP BY compound HAVING COUNT(*) >= 2)
ORDER BY u.compound, sensitivity_rank;

-- name: q09_olaparib_and_alpelisib_in_targeted_models
-- Sharper version of q08: olaparib against the BRCA1 model, alpelisib against the PIK3CA model. The
-- breast plate (MC384-10237) failed QC, so its alpelisib value is shown but flagged.
SELECT r.compound, p.model_id, d.gene AS driver_gene, a.plate_qc,
       r.ic50_qualifier || CAST(ROUND(r.ic50_uM, 3) AS VARCHAR) AS ic50_uM
FROM response AS r
JOIN plate_analysis AS a ON a.analysis_source = r.analysis_source AND a.plate_id = r.plate_id
JOIN plate AS p ON p.plate_id = r.plate_id
LEFT JOIN model_driver AS d ON d.model_id = p.model_id
                          AND d.gene = CASE r.compound WHEN 'olaparib' THEN 'BRCA1' ELSE 'PIK3CA' END
WHERE r.analysis_source = 'pipeline_v2' AND r.compound IN ('olaparib', 'alpelisib')
ORDER BY r.compound, r.ic50_uM;

-- name: q10_chemo_sensitivity_by_tissue
-- Cytotoxic compounds across tissues (QC-passing plates, measured IC50s only). Median IC50 per
-- tissue and compound, written with ROW_NUMBER so it needs no MEDIAN function.
WITH measured AS (
  SELECT m.tissue, r.compound, r.ic50_uM
  FROM response AS r
  JOIN plate_analysis AS a ON a.analysis_source = r.analysis_source AND a.plate_id = r.plate_id
  JOIN plate AS p ON p.plate_id = r.plate_id
  JOIN model AS m ON m.model_id = p.model_id
  JOIN compound AS c ON c.compound = r.compound
  WHERE r.analysis_source = 'pipeline_v2' AND a.plate_qc = 'PASS' AND r.ic50_qualifier = '='
    AND c.target_gene IS NULL
),
ranked AS (
  SELECT tissue, compound, ic50_uM,
         ROW_NUMBER() OVER (PARTITION BY tissue, compound ORDER BY ic50_uM) AS rn,
         COUNT(*)     OVER (PARTITION BY tissue, compound)                  AS n
  FROM measured
)
SELECT tissue, compound, MAX(n) AS n_plates, ROUND(AVG(ic50_uM), 4) AS median_ic50_uM
FROM ranked
WHERE rn IN (FLOOR((n + 1) / 2), FLOOR((n + 2) / 2))
GROUP BY tissue, compound
ORDER BY compound, median_ic50_uM;

-- name: q11_pipeline_vs_earlier_analysis_on_the_same_plate
-- A plate analysed twice (earlier analysis, this pipeline): how far apart are the IC50s?
SELECT p.model_id, a.plate_id, a.compound,
       a.ic50_qualifier || CAST(a.ic50_uM AS VARCHAR) AS earlier,
       b.ic50_qualifier || CAST(ROUND(b.ic50_uM, 4) AS VARCHAR) AS pipeline,
       CASE WHEN a.ic50_qualifier = b.ic50_qualifier
            THEN ROUND(GREATEST(a.ic50_uM, b.ic50_uM) / LEAST(a.ic50_uM, b.ic50_uM), 2) END AS fold_difference
FROM response AS a
JOIN response AS b ON b.plate_id = a.plate_id AND b.compound = a.compound
JOIN plate AS p ON p.plate_id = a.plate_id
WHERE a.analysis_source = 'run_history' AND b.analysis_source = 'pipeline_v2'
ORDER BY a.plate_id, a.compound;

-- name: q12_culture_cadence
-- Days between splits by phase of the culture.
SELECT model_id,
       CASE WHEN event_date < DATE '2026-04-14' THEN '1 early expansion (P4-P8)'
            WHEN event_date < DATE '2026-10-05' THEN '2 maintenance (P9-P15)'
            ELSE '3 active (P16-P18)' END AS phase,
       COUNT(*) AS n_splits, ROUND(AVG(days_since_split), 1) AS mean_days_between_splits,
       MIN(split_ratio) AS min_ratio, MAX(split_ratio) AS max_ratio
FROM culture_event
WHERE event = 'split'
GROUP BY model_id, phase
ORDER BY phase;

-- name: q13_data_coverage_by_model
-- One row per model: how much data of each kind reached the database (ORG-CR-031 included).
SELECT m.model_id, m.tissue, m.diagnosis,
       (SELECT COUNT(*) FROM plate AS p WHERE p.model_id = m.model_id) AS plates,
       (SELECT COUNT(*) FROM response AS r JOIN plate AS p ON p.plate_id = r.plate_id
         WHERE p.model_id = m.model_id AND r.analysis_source = 'pipeline_v2') AS ic50_this_pipeline,
       (SELECT COUNT(*) FROM response AS r JOIN plate AS p ON p.plate_id = r.plate_id
         WHERE p.model_id = m.model_id AND r.analysis_source = 'run_history') AS ic50_run_history,
       (SELECT COUNT(*) FROM sequencing_variant AS s WHERE s.model_id = m.model_id) AS variants,
       (SELECT COUNT(*) FROM culture_event AS e WHERE e.model_id = m.model_id) AS culture_events
FROM model AS m
ORDER BY m.model_id;

-- name: q14_corrections_and_well_actions
-- Everything the pipeline corrected, dropped or inferred, plus wells flagged/excluded by technicians.
SELECT 'pipeline' AS record_type, item, kind, description AS detail
FROM data_correction
WHERE kind IN ('correction', 'exclusion', 'qc', 'decision', 'problem')
UNION ALL
SELECT 'well_action', plate_id || ' ' || well, action, reason || ' (' || entered_by || ')'
FROM well_action
ORDER BY 1, 2;

-- name: q15_audit_trail
-- Every manual edit made in the app: who, what, when, why.
SELECT audit_id, logged_at, user_name, action, object, detail, reason
FROM audit_log
ORDER BY audit_id;)---"

# ====================================== PIPELINE FUNCTIONS ================================
# Organoid drug-screen pipeline: raw LumiScan exports -> QC -> normalized viability -> 4PL IC50s.
# Base R + minpack.lm. Every function is small enough to run and inspect on its own.

ROWS <- LETTERS[1:16]

# 1. Names and units: the dilution sheets contain typos and four spellings of micromolar
CANONICAL <- c("trametinib", "sotorasib", "gemcitabine", "oxaliplatin", "5-fluorouracil",
               "paclitaxel", "olaparib", "osimertinib", "cisplatin", "sn38", "alpelisib",
               "palbociclib", "docetaxel")
SYNONYMS <- c("5-fu" = "5-fluorouracil", "5fu" = "5-fluorouracil", "sn-38" = "sn38")
UNIT_TO_UM <- c(nm = 1e-3, um = 1, mm = 1e3)

canonical_compound <- function(name) {
  key <- tolower(trimws(name))
  if (key %in% names(SYNONYMS)) return(unname(SYNONYMS[key]))
  # similarity = 1 - edit distance / longer length; 0.8 or more counts as a typo of a known name
  sim <- 1 - drop(adist(key, CANONICAL)) / pmax(nchar(key), nchar(CANONICAL))
  if (max(sim) < 0.8) stop("Unrecognised compound name: ", name)
  CANONICAL[which.max(sim)]
}

to_micromolar <- function(value, unit) {
  u <- tolower(trimws(unit))
  # micro sign and Greek mu are both non-ASCII; any non-letter first character means "micro"
  if (grepl("^[^a-z]", u, useBytes = TRUE)) u <- paste0("u", gsub("^[^a-z]+", "", u, useBytes = TRUE))
  if (!u %in% names(UNIT_TO_UM)) stop("Unknown concentration unit: ", unit)
  value * UNIT_TO_UM[[u]]
}

parse_fold <- function(text) {            # "3-fold" -> 3 ; "1:3" -> 3 ; "1:2" -> 2
  t <- tolower(trimws(text))
  m <- regmatches(t, regexec("^([0-9.]+)-fold$", t))[[1]]
  if (length(m) == 0) m <- regmatches(t, regexec("^1:([0-9.]+)$", t))[[1]]
  if (length(m) == 0) stop("Unreadable dilution factor: ", text)
  as.numeric(m[2])
}

# 2. Layout, controls and dilution sheets
tsv_fields <- function(text) table_rows(text)       # comma, semicolon or tab separated
fld <- function(p, i) if (length(p) >= i) trimws(p[i]) else ""
ints_in <- function(x) as.integer(regmatches(x, gregexpr("[0-9]+", x))[[1]])

parse_layout <- function(text) {           # 16 x 24 grid of codes -> one row per well
  recs <- list()
  for (p in tsv_fields(text)) {
    if (fld(p, 1) %in% ROWS && length(p) >= 25)
      recs[[length(recs) + 1]] <- data.frame(row = fld(p, 1), col = 1:24, code = trimws(p[2:25]),
                                             stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, recs)
  if (is.null(df) || nrow(df) != 384) stop("Layout must have 384 wells")
  df$well <- sprintf("%s%02d", df$row, df$col)
  df$code <- toupper(df$code)
  for (ctl in c("DMSO", "STS", "MEDIA")) {            # "DMS0", "sts " and the like are read as the control they were meant to be
    near <- df$code != ctl & drop(adist(df$code, ctl)) <= 1 & nchar(df$code) >= 3
    df$code[near & !df$code %in% c("5FU", "OLA", "OSI", "OXA", "GEM", "SOT", "TRA", "PTX", "CIS", "ALP", "PAL", "DOC", "SN38")] <- ctl
  }
  df[, c("well", "row", "col", "code")]
}

parse_controls <- function(text) {         # Columns | Rows | Content | Conc | Units
  recs <- list()
  for (p in tsv_fields(text)) {
    f1 <- fld(p, 1)
    if (!nzchar(f1) || grepl("^controls", f1, ignore.case = TRUE) || tolower(f1) == "columns") next
    cols <- ints_in(f1)
    rows <- regmatches(fld(p, 2), gregexpr("[A-P]", fld(p, 2)))[[1]]
    content <- fld(p, 3); low <- tolower(content)
    role <- if (grepl("dmso|vehicle", low)) "vehicle" else if (grepl("stauro", low)) "kill" else
            if (grepl("media", low)) "media" else "other"
    recs[[length(recs) + 1]] <- data.frame(col_from = min(cols), col_to = max(cols),
      row_from = rows[1], row_to = rows[length(rows)], role = role, content = content,
      stringsAsFactors = FALSE)
  }
  do.call(rbind, recs)
}

parse_dilution <- function(text) {         # one row per compound
  recs <- list()
  for (p in tsv_fields(text)) {
    if (!(fld(p, 1) %in% ROWS) || length(p) < 7 || !nzchar(fld(p, 2))) next
    b1 <- ints_in(fld(p, 6)); b2 <- ints_in(fld(p, 7))
    recs[[length(recs) + 1]] <- data.frame(row = fld(p, 1), raw_name = fld(p, 2),
      compound = canonical_compound(fld(p, 2)),
      top_uM = to_micromolar(as.numeric(fld(p, 3)), fld(p, 4)), fold = parse_fold(fld(p, 5)),
      b1_from = b1[1], b1_to = b1[2], b2_from = b2[1], b2_to = b2[2], stringsAsFactors = FALSE)
  }
  do.call(rbind, recs)
}

make_layout <- function(name, layout_text, controls_text, dilution_text)
  list(name = name, codes = parse_layout(layout_text), controls = parse_controls(controls_text),
       dilution = parse_dilution(dilution_text))

# Role, compound and dose (uM) of every well. direction "desc": highest dose in the first
# column of each block; "asc": highest dose in the last column.
well_table <- function(layout, direction = "desc") {
  w <- layout$codes
  w$role <- "treated"; w$compound <- NA_character_; w$conc_uM <- NA_real_; w$block <- NA_integer_
  for (i in seq_len(nrow(layout$controls))) {
    cc <- layout$controls[i, ]
    m <- w$col >= cc$col_from & w$col <= cc$col_to & w$row >= cc$row_from & w$row <= cc$row_to
    w$role[m] <- cc$role
  }
  for (i in seq_len(nrow(layout$dilution))) {      # sheet row A covers layout rows A and B, C covers C and D ...
    d <- layout$dilution[i, ]
    r0 <- match(d$row, ROWS); rows <- ROWS[r0:(r0 + 1)]
    for (bi in 1:2) {
      b0 <- d[[paste0("b", bi, "_from")]]; b1 <- d[[paste0("b", bi, "_to")]]; ncol <- b1 - b0 + 1
      for (k in 0:(ncol - 1)) {
        idx <- if (direction == "desc") k else ncol - 1 - k
        m <- w$row %in% rows & w$col == b0 + k & w$role == "treated"
        w$compound[m] <- d$compound; w$conc_uM[m] <- d$top_uM / d$fold^idx; w$block[m] <- bi
      }
    }
  }
  w$role[w$role == "treated" & is.na(w$compound)] <- "empty"
  w
}

# The layout file and the CONTROLS table must agree about where the controls sit.
layout_problems <- function(layout) {
  w <- well_table(layout); probs <- character()
  for (pair in list(c("vehicle", "DMSO"), c("kill", "STS"), c("media", "MEDIA"))) {
    a <- w$well[w$role == pair[1]]; b <- layout$codes$well[layout$codes$code == pair[2]]
    if (!setequal(a, b)) probs <- c(probs, sprintf("Layout %s: %s wells differ between controls table and layout file",
                                                  layout$name, pair[1]))
  }
  probs
}

# 3. Raw reader exports
parse_lumiscan <- function(text, filename = "") {
  text <- gsub("\r", "", as_text(text), fixed = TRUE); sep <- sniff_sep(text)
  all_lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  key_of <- function(lines, key) {                  # "Plate ID: X"  or  "Plate ID,X,,,"  ->  "X"
    l <- sub("^[\" ]+", "", lines); hit <- l[startsWith(tolower(l), tolower(key))][1]
    if (is.na(hit)) return("")
    gsub("^[\"[:space:]:,;]+|[\"[:space:],;]+$", "", substring(hit, nchar(key) + 1))
  }
  operator <- key_of(all_lines, "Operator")
  blocks <- regmatches(text, gregexpr("(?s)\\[Plate [0-9]+ of [0-9]+\\].*?\\[End Plate [0-9]+\\]", text, perl = TRUE))[[1]]
  blocks <- strsplit(blocks, "\n", fixed = TRUE)
  if (!length(blocks)) {                              # no [Plate n of m] markers: start a plate at every "Plate ID" line
    st <- which(startsWith(tolower(sub("^[\" ]+", "", all_lines)), "plate id"))
    blocks <- lapply(seq_along(st), function(i) all_lines[st[i]:(if (i < length(st)) st[i + 1] - 1 else length(all_lines))])
  }
  if (!length(blocks)) stop("No plate data found. The file should hold LumiScan blocks with a 'Plate ID' line.", call. = FALSE)
  lapply(blocks, function(lines) {
    raw_id <- key_of(lines, "Plate ID")
    units <- key_of(lines, "Units")
    if (!grepl("RLU", units, ignore.case = TRUE)) stop("Unexpected units in plate ", raw_id, call. = FALSE)
    mat <- matrix(NA_real_, 16, 24); bad <- character()
    for (ln in lines) {
      p <- split_row(ln, sep)
      if (length(p) >= 25 && trimws(p[1]) %in% ROWS && !any(nzchar(trimws(p[-(1:25)])))) {
        rw <- trimws(p[1]); r <- match(rw, ROWS)
        for (c in 1:24) {
          tok <- trimws(p[c + 1]); if (grepl("^[0-9][0-9, ]*$", tok)) tok <- gsub("[, ]", "", tok)   # "251,791" -> 251791
          v <- suppressWarnings(as.numeric(tok))
          if (is.na(v)) bad[sprintf("%s%02d", rw, c)] <- tok else mat[r, c] <- v
        }
      }
    }
    rt <- key_of(lines, "Read Time"); read_time <- as.POSIXct(NA, tz = "UTC")
    for (f in c("%m/%d/%Y %H:%M:%S", "%Y-%m-%d %H:%M:%S", "%m/%d/%Y %H:%M", "%Y-%m-%d %H:%M", "%d/%m/%Y %H:%M:%S"))
      if (is.na(read_time)) read_time <- as.POSIXct(rt, format = f, tz = "UTC")
    list(plate_id = tidy_barcode(raw_id), raw_id = raw_id, read_time = read_time,
         temp_c = suppressWarnings(as.numeric(key_of(lines, "Chamber Temp (C)"))), file = filename, operator = operator,
         matrix = mat, bad_wells = bad)
  })
}

# One read per plate. Luciferase output depends on temperature, so a read outside the allowed
# chamber range loses to any in-range re-read; ties go to the latest read.
select_reads <- function(reads, temp_ok = c(22, 26)) {
  ids <- vapply(reads, function(r) r$plate_id, "")
  chosen <- list(); log <- list()
  for (pid in unique(ids)) {
    rs <- reads[ids == pid]
    rs <- rs[order(vapply(rs, function(r) as.numeric(r$read_time), 0))]
    ok <- vapply(rs, function(r) r$temp_c >= temp_ok[1] && r$temp_c <= temp_ok[2], TRUE)
    pick <- if (any(ok)) max(which(ok)) else length(rs)
    chosen[[length(chosen) + 1]] <- rs[[pick]]
    for (i in seq_along(rs)) {
      reason <- if (i == pick) { if (any(ok)) "used" else "used (no read in temperature range)" }
                else if (!ok[i]) sprintf("not used: chamber %.1f C outside %g-%g C", rs[[i]]$temp_c, temp_ok[1], temp_ok[2])
                else "not used: superseded by later read"
      log[[length(log) + 1]] <- data.frame(plate_id = pid, read_time = format(rs[[i]]$read_time),
        temp_c = rs[[i]]$temp_c, file = rs[[i]]$file, decision = reason, stringsAsFactors = FALSE)
    }
  }
  list(chosen = chosen, decisions = do.call(rbind, log))
}

# 4. Plate analysis: orientation, QC, normalization
rotate_well <- function(w) sprintf("%s%02d", ROWS[17 - match(substr(w, 1, 1), ROWS)], 25 - as.integer(substring(w, 2)))

plate_to_long <- function(read, wells, rotated = FALSE, excl = NULL, flags = NULL) {
  mat <- read$matrix; bad <- read$bad_wells
  if (rotated) { mat <- mat[16:1, 24:1]; if (length(bad)) names(bad) <- rotate_well(names(bad)) }
  sig <- data.frame(well = sprintf("%s%02d", rep(ROWS, each = 24), rep(1:24, times = 16)),
                    rlu = as.vector(t(mat)), stringsAsFactors = FALSE)
  d <- wells
  d$rlu <- sig$rlu[match(d$well, sig$well)]
  d$rlu_raw <- d$rlu                                    # raw signal is kept even when the well is later excluded
  d$bad_token <- unname(bad[d$well])
  excl <- if (is.null(excl)) character(0) else excl     # named: well -> reason (technician exclusions)
  flags <- if (is.null(flags)) character(0) else flags
  d$excluded <- d$well %in% names(excl); d$exclude_reason <- unname(excl[d$well])
  d$flag_reason <- unname(flags[d$well])
  d$rlu[d$excluded] <- NA_real_                         # excluded wells leave QC, normalization and fitting
  d
}

# The vehicle wells must read far above the kill wells. If they read below, try the plate turned
# 180 degrees. Layouts whose controls are symmetric under that turn (layout B) cannot show it.
detect_orientation <- function(read, wells) {
  contrast <- function(rot) {
    d <- plate_to_long(read, wells, rot)
    median(d$rlu[d$role == "vehicle"], na.rm = TRUE) / median(d$rlu[d$role == "kill"], na.rm = TRUE)
  }
  c0 <- contrast(FALSE); c1 <- contrast(TRUE)
  list(rotated = c1 > 2 * c0 && c0 < 3, contrast_as_labelled = round(c0, 2), contrast_rotated = round(c1, 2))
}

qc_plate <- function(d, z_min) {
  v <- d$rlu[d$role == "vehicle" & !is.na(d$rlu)]; k <- d$rlu[d$role == "kill" & !is.na(d$rlu)]
  media <- d$rlu[d$role == "media" & !is.na(d$rlu)]
  z <- 1 - 3 * (sd(v) + sd(k)) / abs(mean(v) - mean(k))
  vv <- d[d$role == "vehicle" & !is.na(d$rlu), ]
  half <- function(m1, m2) if (any(m1) && any(m2)) mean(vv$rlu[m1]) / mean(vv$rlu[m2]) else NA_real_
  list(zprime = round(z, 3), qc = if (z >= z_min) "PASS" else "FAIL",
       vehicle_mean = mean(v), vehicle_cv = sd(v) / mean(v) * 100,
       kill_mean = mean(k), kill_cv = sd(k) / mean(k) * 100, signal_to_background = mean(v) / mean(k),
       media_mean = if (length(media)) mean(media) else NA_real_, n_bad_wells = sum(!is.na(d$bad_token)),
       n_excluded = if ("excluded" %in% names(d)) sum(d$excluded, na.rm = TRUE) else 0L,
       n_flagged = if ("flag_reason" %in% names(d)) sum(!is.na(d$flag_reason)) else 0L,
       vehicle_top_vs_bottom = half(vv$row <= "H", vv$row > "H"),
       vehicle_left_vs_right = half(vv$col <= 12, vv$col > 12))
}

normalize <- function(d, qc) {
  d$viability <- (d$rlu - qc$kill_mean) / (qc$vehicle_mean - qc$kill_mean) * 100
  d
}

# 5. Curve fitting
four_pl <- function(logx, top, bottom, logic50, hill) bottom + (top - bottom) / (1 + 10^((logx - logic50) * hill))

fit_compound <- function(g) {            # g: treated wells of one compound
  g <- g[!is.na(g$viability), ]
  if (length(unique(g$conc_uM)) < 4)          # too few usable doses (e.g. wells excluded): do not invent an IC50
    return(data.frame(n_wells = nrow(g), top_dose_uM = NA_real_, emax_viability_pct = NA_real_, auc = NA_real_, top = NA_real_,
                      bottom = NA_real_, hill = NA_real_, rel_ic50_uM = NA_real_, r_squared = NA_real_, fit_ok = FALSE,
                      ic50_uM = NA_real_, ic50_qualifier = "n/a", flags = "too_few_wells", stringsAsFactors = FALSE))
  lx <- log10(g$conc_uM); y <- g$viability
  levels <- sort(unique(g$conc_uM)); lg <- log10(levels)
  means <- vapply(levels, function(l) mean(g$viability[g$conc_uM == l]), 0)
  top_dose <- max(levels); emax <- means[length(means)]
  auc <- sum(diff(lg) * (head(means, -1) + tail(means, -1)) / 2 / 100) / (max(lg) - min(lg))
  res <- list(n_wells = nrow(g), top_dose_uM = top_dose, emax_viability_pct = emax, auc = auc,
              top = NA_real_, bottom = NA_real_, hill = NA_real_, rel_ic50_uM = NA_real_,
              r_squared = NA_real_, fit_ok = FALSE)
  abs_ic50 <- NA_real_
  fit <- tryCatch(nlsLM(y ~ bottom + (top - bottom) / (1 + 10^((lx - logic50) * hill)),
                        data = data.frame(lx = lx, y = y),
                        start = list(top = 100, bottom = max(0, emax - 5), logic50 = log10(median(levels)), hill = 1),
                        lower = c(80, -10, min(lg) - 2, 0.3), upper = c(120, 100, max(lg) + 3, 5),
                        control = nls.lm.control(maxiter = 500)), error = function(e) NULL)
  if (!is.null(fit)) {
    p <- coef(fit)
    r2 <- 1 - sum(resid(fit)^2) / sum((y - mean(y))^2)
    # absolute IC50: dose where the fitted curve crosses 50 % viability
    if (p[["bottom"]] < 50 && 50 < p[["top"]])
      abs_ic50 <- 10^(p[["logic50"]] + log10((p[["top"]] - p[["bottom"]]) / (50 - p[["bottom"]]) - 1) / p[["hill"]])
    res[c("top", "bottom", "hill", "rel_ic50_uM", "r_squared", "fit_ok")] <-
      list(p[["top"]], p[["bottom"]], p[["hill"]], 10^p[["logic50"]], r2, TRUE)
  }
  if (emax > 50 || !is.finite(abs_ic50) || abs_ic50 > top_dose) {
    res$ic50_uM <- top_dose; res$ic50_qualifier <- ">"          # not reached within the tested range
  } else if (abs_ic50 < min(levels)) {
    res$ic50_uM <- min(levels); res$ic50_qualifier <- "<"
  } else {
    res$ic50_uM <- abs_ic50; res$ic50_qualifier <- "="
  }
  flags <- character()
  if (res$ic50_qualifier == ">") flags <- c(flags, "inactive_in_range")   # flat curve: R2 is meaningless
  else if (isTRUE(res$r_squared < 0.9)) flags <- c(flags, "poor_fit")
  if (res$fit_ok && res$bottom > 20 && emax < 50) flags <- c(flags, "plateau_above_20pct")
  res$flags <- paste(flags, collapse = ";")
  as.data.frame(res, stringsAsFactors = FALSE)
}

# 6. Whole-plate analysis and dose-direction inference
# Highest dose in the first or last column of a block? Pick the direction in which viability
# falls most consistently with dose across all responsive compounds of all supplied plates.
infer_direction <- function(plates_long, layout) {
  score <- c(desc = NA_real_, asc = NA_real_)
  for (direction in names(score)) {
    wells <- well_table(layout, direction)
    rhos <- c()
    for (d in plates_long) {
      t <- d[d$role == "treated" & !is.na(d$viability), c("well", "viability")]
      t$compound <- wells$compound[match(t$well, wells$well)]; t$conc_uM <- wells$conc_uM[match(t$well, wells$well)]
      for (g in split(t, t$compound)) {
        m <- tapply(g$viability, g$conc_uM, mean)
        if (length(m) > 3 && sd(m) > 5) rhos <- c(rhos, cor(as.numeric(names(m)), m, method = "spearman"))
      }
    }
    score[direction] <- mean(rhos)
  }
  list(direction = names(which.min(score)), score = score)
}

analyse_plate <- function(read, layout, direction, z_min, excl = NULL, flags = NULL) {
  wells <- well_table(layout, direction)
  o <- detect_orientation(read, wells)
  long <- plate_to_long(read, wells, o$rotated, excl, flags)
  qc <- qc_plate(long, z_min)
  qc <- c(list(plate_id = read$plate_id, layout = layout$name, temp_c = read$temp_c, rotated = o$rotated,
               contrast_as_labelled = o$contrast_as_labelled, contrast_rotated = o$contrast_rotated), qc)
  norm <- normalize(long, qc)
  norm$plate_id <- read$plate_id
  treated <- norm[norm$role == "treated", ]
  fits <- do.call(rbind, lapply(split(treated, treated$compound), function(g) {
    f <- fit_compound(g); cbind(plate_id = read$plate_id, compound = g$compound[1], f, stringsAsFactors = FALSE)
  }))
  rownames(fits) <- NULL
  list(qc = as.data.frame(qc, stringsAsFactors = FALSE), wells = norm, fits = fits)
}

# ---- plots and result tables ----

plot_plate_heatmap <- function(wells, plate_id, what = c("viability", "rlu")) {
  what <- match.arg(what)
  wells$value <- if (what == "viability") wells$viability else wells$rlu_raw
  p <- ggplot(wells, aes(col, factor(row, levels = rev(ROWS)), fill = value)) +
    geom_tile(colour = "white") +
    scale_x_continuous(breaks = 1:24, expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = sprintf("%s: %s", plate_id, if (what == "viability") "% viability (plate turned to match layout)" else "raw signal (RLU, log scale)"),
         caption = "x = excluded by a technician   ! = flagged   grey = no usable signal") +
    coord_fixed() + theme_minimal(base_size = 10)
  p <- if (what == "viability") p + scale_fill_viridis_c(limits = c(0, 110), oob = scales::squish, name = "% viability", na.value = "grey85")
       else p + scale_fill_viridis_c(trans = "log10", name = "RLU", na.value = "grey85")
  ex <- wells[wells$excluded %in% TRUE, ]; fl <- wells[!is.na(wells$flag_reason), ]
  if (nrow(ex)) p <- p + geom_text(data = ex, aes(label = "x"), colour = "red", size = 3)
  if (nrow(fl)) p <- p + geom_text(data = fl, aes(label = "!"), colour = "orange", size = 3)
  p
}

plot_curves <- function(wells, fits, plate_id) {
  t <- wells[wells$role == "treated" & !is.na(wells$viability), ]
  curve <- do.call(rbind, lapply(seq_len(nrow(fits)), function(i) {
    f <- fits[i, ]; g <- t[t$compound == f$compound, ]
    if (!isTRUE(f$fit_ok) || !nrow(g)) return(NULL)
    xs <- 10^seq(log10(min(g$conc_uM)), log10(max(g$conc_uM)), length.out = 100)
    data.frame(compound = f$compound, conc_uM = xs, fit = four_pl(log10(xs), f$top, f$bottom, log10(f$rel_ic50_uM), f$hill))
  }))
  lab <- setNames(sprintf("%s\nIC50 %s%.3g uM", fits$compound, fits$ic50_qualifier, fits$ic50_uM), fits$compound)
  p <- ggplot(t, aes(conc_uM, viability)) + geom_point(alpha = 0.6, size = 1) +
    geom_hline(yintercept = 50, linetype = "dotted", colour = "grey50") +
    scale_x_log10() + facet_wrap(~compound, scales = "free_x", ncol = 4, labeller = as_labeller(lab)) +
    labs(x = "dose (uM)", y = "% viability", title = plate_id) + theme_minimal(base_size = 9)
  if (!is.null(curve)) p <- p + geom_line(data = curve, aes(y = fit), colour = "firebrick")
  p
}

# Dose-response of ONE model x compound: points and fitted line for every analysed plate of that model.
plot_model_compound <- function(res, model_id, compound) {
  pl <- res$qc$plate_id[res$qc$model_id == model_id]
  w <- res$wells[res$wells$plate_id %in% pl & res$wells$role == "treated" & !is.na(res$wells$compound) &
                 res$wells$compound == compound & !is.na(res$wells$viability), ]
  f <- res$fits[res$fits$plate_id %in% pl & res$fits$compound == compound, ]
  if (!nrow(w)) return(ggplot() + annotate("text", x = 0, y = 0, label = "No usable wells for this model and compound") + theme_void())
  curves <- do.call(rbind, lapply(seq_len(nrow(f)), function(i) {
    fi <- f[i, ]; g <- w[w$plate_id == fi$plate_id, ]
    if (!isTRUE(fi$fit_ok) || !nrow(g)) return(NULL)
    xs <- 10^seq(log10(min(g$conc_uM)), log10(max(g$conc_uM)), length.out = 100)
    data.frame(plate_id = fi$plate_id, conc_uM = xs, fit = four_pl(log10(xs), fi$top, fi$bottom, log10(fi$rel_ic50_uM), fi$hill))
  }))
  sub <- paste(sprintf("%s: IC50 %s%s uM, Emax %.0f%%, AUC %.2f (plate QC %s)", f$plate_id, f$ic50_qualifier,
                       ifelse(is.na(f$ic50_uM), "NA", format(signif(f$ic50_uM, 3))), f$emax_viability_pct, f$auc, f$plate_qc), collapse = "\n")
  p <- ggplot(w, aes(conc_uM, viability, colour = plate_id)) + geom_point(alpha = 0.7) +
    geom_hline(yintercept = 50, linetype = "dotted", colour = "grey50") + scale_x_log10() +
    labs(x = "dose (uM, log scale)", y = "% viability", title = sprintf("%s: %s", model_id, compound), subtitle = sub, colour = "plate") +
    theme_minimal(base_size = 11)
  if (!is.null(curves)) p <- p + geom_line(data = curves, aes(y = fit))
  p
}

# IC50 / Emax / AUC per model x compound (one row per plate it was measured on).
results_table <- function(res) {
  f <- res$fits
  out <- data.frame(model_id = f$model_id, compound = f$compound, plate_id = f$plate_id, plate_qc = f$plate_qc,
                    plate_status = f$plate_status, ic50_qualifier = f$ic50_qualifier, ic50_uM = f$ic50_uM,
                    emax_viability_pct = f$emax_viability_pct, auc = f$auc, hill = f$hill, r_squared = f$r_squared,
                    flags = f$flags, stringsAsFactors = FALSE)
  out$note <- ifelse(out$plate_qc == "FAIL", "plate failed QC - not reliable",
              ifelse(out$plate_status == "myco_pending", "mycoplasma test pending - provisional", ""))
  out[order(out$model_id, out$compound, out$plate_id), ]
}

# ====================================== SCREEN DRIVER =====================================
ANALYSIS_VERSION <- "v2.0 (R; pass if Z' >= 0.5)"
Z_MIN <- 0.5

load_layouts <- function() {
  out <- list()
  for (n in c("A", "B"))
    out[[n]] <- make_layout(n, as_text(LAYOUT_TEXT[[n]]), CONTROLS_TEXT[[n]], as_text(LAYOUT_TEXT[[paste0(n, "_dilution")]]))
  out
}
# The run sheet as uploaded, with columns found by their headings (position is the fallback).
run_sheet_raw <- function() {
  d <- read_table(ref_text("run_sheet_text"), na_blank = FALSE)
  col <- function(pat, pos) { i <- grep(pat, names(d))[1]; if (is.na(i)) i <- pos; if (i > ncol(d)) rep("", nrow(d)) else d[[i]] }
  data.frame(plate_id = col("barcode|^plate", 1), model_id = col("^model", 2), layout = col("layout", 3), seeded = col("seed", 4),
             treated = col("treat", 5), read = col("^read", 6), operator = col("operator", 7), comments = col("comment|note", 8),
             stringsAsFactors = FALSE)
}
# Run sheet fixes: padded barcodes, day/month swapped dates, unknown model IDs, discarded plates.
clean_run_sheet <- function(rs, registry_ids, raw_read_dates, add_issue) {
  out <- list(); fmt0 <- "%m/%d/%Y"
  for (i in seq_len(nrow(rs))) {
    r <- rs[i, ]; pid <- tidy_barcode(r$plate_id)
    if (pid != r$plate_id) add_issue(pid, "run_sheet", if (trimws(r$plate_id) == pid) "barcode had trailing whitespace; trimmed"
                                     else sprintf("barcode '%s' was tidied to '%s'", r$plate_id, pid), "correction")
    if (!grepl(BARCODE_RE, pid)) add_issue(pid, "run_sheet", sprintf("barcode '%s' does not look like MC384-12345", pid), "problem", "ERROR")
    model <- tidy_model(r$model_id)
    if (model != trimws(r$model_id)) add_issue(pid, "run_sheet", sprintf("model '%s' was tidied to '%s'", trimws(r$model_id), model), "correction")
    if (!model %in% registry_ids) {
      d <- adist(model, registry_ids)[1, ]; near <- registry_ids[which.min(d)]
      add_issue(pid, "run_sheet", sprintf("model %s is not in the registry; closest is %s - corrected, please confirm", model, near), "correction")
      model <- near
    }
    lay <- canon_layout(r$layout)
    if (lay != trimws(r$layout)) add_issue(pid, "run_sheet", sprintf("layout '%s' was read as %s", trimws(r$layout), lay), "correction")
    d <- c(seeded = trimws(r$seeded), treated = trimws(r$treated), read = trimws(r$read))
    parse_d <- function(x, fmt) if (!nzchar(x)) as.Date(NA) else if (grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", x)) as.Date(substr(x, 1, 10)) else as.Date(x, fmt)
    fmt <- fmt0
    raw <- raw_read_dates[pid]
    if (nzchar(d[["read"]]) && !is.na(raw) && !is.na(parse_d(d[["read"]], fmt)) && parse_d(d[["read"]], fmt) != raw) {
      fmt <- "%d/%m/%Y"      # a spreadsheet swapped day and month in all three dates
      add_issue(pid, "run_sheet", sprintf("dates %s / %s / %s are day/month swapped; instrument read date is %s; corrected",
                                          d[["seeded"]], d[["treated"]], d[["read"]], format(raw)), "correction")
    }
    cm <- tolower(r$comments)
    status <- if (grepl("discard", cm)) "discarded" else if (grepl("myco", cm)) "myco_pending" else "ok"
    out[[i]] <- data.frame(plate_id = pid, model_id = model, layout = lay,
      seeded = format(parse_d(d[["seeded"]], fmt)), treated = format(parse_d(d[["treated"]], fmt)),
      read = format(parse_d(d[["read"]], fmt)), operator = trimws(r$operator),
      comments = trimws(r$comments), plate_status = status, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

run_screen <- function(reads, z_min = Z_MIN, temp_ok = c(22, 26), verbose = TRUE, registered = NULL, actions = NULL) {
  t0 <- Sys.time()
  issues <- list()
  add_issue <- function(item, source, issue, kind = "info", level = "WARN") {
    issues[[length(issues) + 1]] <<- data.frame(item = item, source = source, kind = kind, issue = issue, stringsAsFactors = FALSE)
    log_event(level, if (kind == "correction") "data_correction" else paste0("issue_", kind), item = item, source = source, message = issue)
  }
  log_event("INFO", "run_start", reads = length(reads), z_min = z_min, temp_min = temp_ok[1], temp_max = temp_ok[2],
            registered_plates = if (is.null(registered)) NA_integer_ else nrow(registered),
            well_actions = if (is.null(actions)) 0L else nrow(actions))
  layouts <- load_layouts()
  for (l in layouts) {
    log_event("INFO", "layout_loaded", layout = l$name, wells = nrow(l$codes), compounds = nrow(l$dilution))
    for (p in layout_problems(l)) add_issue(l$name, "layout", p, "problem", "ERROR")
    for (i in seq_len(nrow(l$dilution))) {           # misspelled compound names in the hard-coded sheet, and how they were read
      d <- l$dilution[i, ]
      if (tolower(trimws(d$raw_name)) != d$compound)
        add_issue(sprintf("layout %s row %s", l$name, d$row), "layout", sprintf("compound '%s' was read as %s", d$raw_name, d$compound), "correction", "INFO")
      else if (d$raw_name != trimws(d$raw_name))
        add_issue(sprintf("layout %s row %s", l$name, d$row), "layout", sprintf("compound '%s' had stray spaces; read as %s", d$raw_name, d$compound), "correction", "INFO")
    }
  }

  registry <- ref_table("model_registry"); registry_ids <- tidy_model(registry$model_id)
  rs_raw <- run_sheet_raw(); sheet_ids <- tidy_barcode(rs_raw$plate_id)
  reads <- map_read_ids(reads, sheet_ids)            # misspelled plate IDs in the reader files are matched to the run sheet
  seen <- character()
  for (r in reads) if (!identical(r$raw_id, r$plate_id)) {
    k <- paste(r$file, r$raw_id); if (k %in% seen) next; seen <- c(seen, k)
    msg <- if (r$id_fix == "fuzzy") sprintf("plate ID '%s' in %s is not in the run sheet; the closest run-sheet plate is %s - corrected, please confirm", r$raw_id, r$file, r$plate_id)
           else sprintf("plate ID '%s' in %s was tidied to '%s'", r$raw_id, r$file, r$plate_id)
    add_issue(r$plate_id, "reader", msg, "correction")
  }
  for (r in reads) if (identical(r$id_fix, "ambiguous")) {
    k <- paste(r$file, r$raw_id, "amb"); if (k %in% seen) next; seen <- c(seen, k)
    add_issue(r$raw_id, "reader", sprintf("plate ID '%s' in %s is close to several run-sheet plates (%s); not matched, correct the ID", r$raw_id, r$file, paste(r$id_candidates, collapse = ", ")), "problem", "ERROR")
  }
  sel <- select_reads(reads, temp_ok); chosen <- sel$chosen; decisions <- sel$decisions
  log_event("INFO", "reads_selected", reads_in = length(reads), plates_out = length(chosen))
  for (i in which(startsWith(decisions$decision, "not used")))
    add_issue(decisions$plate_id[i], "reader", sprintf("read at %s (%.1f C): %s", decisions$read_time[i], decisions$temp_c[i], decisions$decision[i]), "decision")

  raw_dates <- setNames(vapply(chosen, function(r) as.numeric(as.Date(r$read_time)), 0), vapply(chosen, function(r) r$plate_id, ""))
  raw_dates <- setNames(as.Date(raw_dates, origin = "1970-01-01"), names(raw_dates))
  rs <- clean_run_sheet(rs_raw, registry_ids, raw_dates, add_issue)
  rs$source <- "run_sheet"
  log_event("INFO", "run_sheet_cleaned", rows_in = nrow(rs), rows_out = nrow(rs))
  # Registration (plate ID + date + initials, made in the app) is what lets a plate be analysed.
  # registered = NULL (no app, e.g. a console run) means: analyse every plate that has a read.
  rs$registered_on <- NA_character_; rs$registered_by <- NA_character_
  if (!is.null(registered) && nrow(registered)) {
    k <- match(rs$plate_id, registered$plate_id)
    rs$registered_on <- registered$registered_on[k]; rs$registered_by <- registered$registered_by[k]
  }
  for (i in seq_len(nrow(rs))) {
    if (rs$plate_status[i] == "discarded") add_issue(rs$plate_id[i], "run_sheet", "plate discarded (dropped); no raw read exists, correctly absent", "note")
    if (rs$plate_status[i] == "myco_pending") add_issue(rs$plate_id[i], "run_sheet", "mycoplasma test pending: treat results as provisional", "note")
  }
  for (r in chosen) if (!r$plate_id %in% rs$plate_id)
    add_issue(r$plate_id, "reader", sprintf("read in %s has no run-sheet entry; plate not analysed", r$file), "problem", "ERROR")
  if (!is.null(registered))
    for (r in chosen) if (r$plate_id %in% rs$plate_id && !r$plate_id %in% registered$plate_id)
      add_issue(r$plate_id, "app", "plate has raw reader data but is not registered; not analysed", "problem", "ERROR")
  keep <- rs$plate_id[!is.na(rs$plate_id)]
  if (!is.null(registered)) keep <- intersect(keep, registered$plate_id)
  chosen <- Filter(function(r) r$plate_id %in% keep, chosen)
  if (!length(chosen)) stop("No registered plate has a matching read.", call. = FALSE)
  layout_of <- setNames(rs$layout, rs$plate_id)
  badlay <- names(layout_of)[!layout_of %in% names(layouts)]
  for (b in badlay) add_issue(b, "run_sheet", sprintf("layout '%s' is not a known layout (A or B); plate not analysed", layout_of[[b]]), "problem", "ERROR")
  chosen <- Filter(function(r) !r$plate_id %in% badlay, chosen)
  if (!length(chosen)) stop("No registered plate has a matching read.", call. = FALSE)

  # dose direction per layout, from the data themselves (rotation corrected first)
  direction <- list()
  for (n in names(layouts)) {
    longs <- list()
    for (r in chosen) if (layout_of[[r$plate_id]] == n) {
      w <- well_table(layouts[[n]], "desc"); o <- detect_orientation(r, w)
      d <- plate_to_long(r, w, o$rotated); longs[[length(longs) + 1]] <- normalize(d, qc_plate(d, z_min))
    }
    if (!length(longs)) { direction[[n]] <- "desc"; next }
    inf <- infer_direction(longs, layouts[[n]]); direction[[n]] <- inf$direction
    log_event("INFO", "dose_direction", layout = n, direction = inf$direction, score_desc = round(inf$score[["desc"]], 3), score_asc = round(inf$score[["asc"]], 3))
    if (verbose) cat(sprintf("layout %s: highest dose in the %s column of each block (score desc %.2f, asc %.2f)\n",
                             n, if (inf$direction == "desc") "first" else "last", inf$score[["desc"]], inf$score[["asc"]]))
  }

  qcs <- list(); fits <- list(); wells <- list()
  for (r in chosen) {
    lay <- layout_of[[r$plate_id]]
    ex <- if (is.null(actions)) NULL else actions[actions$plate_id == r$plate_id, , drop = FALSE]
    pick <- function(a) if (!is.null(ex) && any(ex$action == a)) setNames(ex$reason[ex$action == a], ex$well[ex$action == a]) else NULL
    excl <- pick("exclude"); flg <- pick("flag")
    res <- tryCatch(analyse_plate(r, layouts[[lay]], direction[[lay]], z_min, excl, flg), error = function(e) {
      log_event("ERROR", "plate_failed", plate_id = r$plate_id, file = r$file, message = conditionMessage(e)); stop(e) })
    q <- res$qc
    if (q$rotated) add_issue(r$plate_id, "reader", "plate was read turned 180 degrees relative to the layout (vehicle read below kill control); data rotated back before analysis", "correction")
    bad <- res$wells[!is.na(res$wells$bad_token), ]
    if (nrow(bad)) add_issue(r$plate_id, "reader", paste("unreadable wells excluded:", paste(sprintf("%s (%s)", bad$well, bad$bad_token), collapse = ", ")), "exclusion")
    for (w in names(excl)) add_issue(r$plate_id, "app", sprintf("well %s excluded by technician: %s", w, excl[[w]]), "exclusion", "INFO")
    for (w in names(flg))  add_issue(r$plate_id, "app", sprintf("well %s flagged by technician: %s", w, flg[[w]]), "flag", "INFO")
    log_event("INFO", "plate_wells", plate_id = r$plate_id, file = r$file, wells_in = nrow(res$wells),
              treated_wells = sum(res$wells$role == "treated"), unreadable = q$n_bad_wells, excluded = q$n_excluded,
              flagged = q$n_flagged, used_for_fit = sum(res$wells$role == "treated" & !is.na(res$wells$viability)))
    if (q$qc == "FAIL") add_issue(r$plate_id, "qc", sprintf("Z' %.3f < %g; vehicle CV %.0f %%, kill CV %.0f %%; IC50s are not reliable", q$zprime, z_min, q$vehicle_cv, q$kill_cv), "qc", "WARN")
    log_event(if (q$qc == "FAIL") "WARN" else "INFO", "qc_decision", plate_id = r$plate_id, zprime = q$zprime, qc = q$qc,
              rule = sprintf("Z' >= %g", z_min), vehicle_cv_pct = round(q$vehicle_cv, 1), kill_cv_pct = round(q$kill_cv, 1))
    qcs[[length(qcs) + 1]] <- q
    fits[[length(fits) + 1]] <- cbind(res$fits, layout = lay, plate_qc = q$qc)
    wells[[length(wells) + 1]] <- res$wells
  }
  qc <- merge(do.call(rbind, qcs), rs[, setdiff(names(rs), "layout")], by = "plate_id", all.x = TRUE)
  fit <- merge(do.call(rbind, fits), rs[, c("plate_id", "model_id", "plate_status")], by = "plate_id", all.x = TRUE)
  fit$analysis_version <- ANALYSIS_VERSION
  well <- do.call(rbind, wells)
  issues_df <- if (length(issues)) do.call(rbind, issues) else data.frame(item = character(), source = character(), kind = character(), issue = character())
  log_event("INFO", "run_end", plates = nrow(qc), fits = nrow(fit), issues = nrow(issues_df), seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
  invisible(list(qc = qc, fits = fit, wells = well, issues = issues_df, decisions = decisions, run_sheet = rs, direction = direction,
                 actions = actions, params = list(z_min = z_min, temp_ok = temp_ok)))
}


# ====================================== DATABASE (DuckDB) =================================
iso <- function(x) {                                  # 11/6/2026 or 2026-11-06
  d <- as.Date(x, "%m/%d/%Y"); i <- is.na(d) & grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", x)
  d[i] <- as.Date(substr(x[i], 1, 10)); d }
rd  <- function(key) ref_table(key)            # one of the 5 uploaded reference files, as a table of text

COMPOUNDS <- data.frame(
  compound = c("trametinib", "sotorasib", "osimertinib", "olaparib", "alpelisib", "palbociclib", "sn38",
               "gemcitabine", "oxaliplatin", "cisplatin", "5-fluorouracil", "paclitaxel", "docetaxel"),
  target_gene = c("MAP2K1", "KRAS", "EGFR", "PARP1", "PIK3CA", "CDK4", "TOP1", rep(NA, 6)),
  mechanism = c("MEK1/2 inhibitor", "KRAS G12C inhibitor", "EGFR inhibitor (activating and T790M mutants)",
                "PARP inhibitor", "PI3K alpha inhibitor", "CDK4/6 inhibitor",
                "topoisomerase I inhibitor (active metabolite of irinotecan)", "nucleoside analogue",
                "platinum agent", "platinum agent", "antimetabolite", "taxane", "taxane"),
  stringsAsFactors = FALSE)

TABLE_ORDER <- c("model", "model_driver", "compound", "culture_event", "sequencing_variant", "plate",
                 "plate_analysis", "response", "plate_well", "well_action", "data_correction", "audit_log")

# res = list from run_screen(); returns the 12 tables as plain data frames (no database needed)
build_tables <- function(res, audit = NULL) {
  tb <- list()
  reg <- rd("model_registry"); reg$model_id <- tidy_model(reg$model_id)
  tb$model <- data.frame(model_id = reg$model_id, tissue = reg$tissue, diagnosis = reg$diagnosis,
                         established = iso(reg$date_established), status = reg$status, stringsAsFactors = FALSE)
  br <- regmatches(reg$diagnosis, regexec("\\(([^)]+)\\)", reg$diagnosis))     # driver in brackets, e.g. "(KRAS G12C)"
  has <- vapply(br, length, 0L) > 1
  parts <- strsplit(vapply(br[has], `[`, "", 2), " ")
  tb$model_driver <- data.frame(model_id = reg$model_id[has], gene = vapply(parts, `[`, "", 1),
                                aa_change = vapply(parts, function(p) if (length(p) > 1) p[2] else NA_character_, ""), stringsAsFactors = FALSE)
  tb$compound <- COMPOUNDS

  cl <- rd("culture_log")      # no model column, but passages, dates and sample IDs match ORG-CR-031
  tb$culture_event <- data.frame(event_id = seq_len(nrow(cl)), model_id = "ORG-CR-031", event_date = iso(cl$date),
    passage = as.integer(cl$passage), event = cl$event,
    split_ratio = ifelse(is.na(cl$split_ratio), NA, paste0("1:", as.integer(sub("^1:0*([0-9]+)(:00)?$", "\\1", trimws(cl$split_ratio))))),   # also survives a spreadsheet turning 1:04 into a time
    days_since_split = as.integer(cl$days_since_last_split), seeding_cells = as.integer(cl$seeding_cells_per_well),
    viability_pct = as.numeric(cl$viability_at_harvest_pct), media_lot = cl$basal_media_lot,
    supplement_lot = cl$supplement_lot, operator = cl$operator, notes = cl$notes, stringsAsFactors = FALSE)

  sq <- rd("sequencing_snapshot")
  tb$sequencing_variant <- data.frame(sample_id = sq$sample_id, model_id = tidy_model(sq$model_id), passage = as.integer(sq$passage),
    collection_date = iso(sq$collection_date), gene = sq$gene, protein_change = sub("^p\\.", "", sq$protein_change),
    variant_class = sq$variant_class, vaf = as.numeric(sq$vaf), depth = as.integer(sq$depth), alt_reads = as.integer(sq$alt_reads),
    stringsAsFactors = FALSE)

  rs <- res$run_sheet                 # plates: the cleaned run sheet (with who registered each and when) and the spring plates only in run history
  plates <- data.frame(plate_id = rs$plate_id, model_id = rs$model_id, layout = rs$layout, seeded = as.Date(rs$seeded),
    treated = as.Date(rs$treated), read_date = as.Date(rs$read), operator = rs$operator, plate_status = rs$plate_status,
    comments = rs$comments, source = rs$source, registered_on = as.Date(rs$registered_on), registered_by = rs$registered_by, stringsAsFactors = FALSE)
  hist <- rd("run_history"); hist$plate_barcode <- tidy_barcode(hist$plate_barcode); hist$model_id <- tidy_model(hist$model_id)
  h1 <- hist[!duplicated(hist$plate_barcode) & !hist$plate_barcode %in% plates$plate_id, ]
  if (nrow(h1)) plates <- rbind(plates, data.frame(plate_id = h1$plate_barcode, model_id = h1$model_id,
    layout = canon_layout(h1$layout_id), seeded = as.Date(NA), treated = as.Date(NA), read_date = iso(h1$read_date),
    operator = NA_character_, plate_status = "ok", comments = NA_character_, source = "run_history",
    registered_on = as.Date(NA), registered_by = NA_character_, stringsAsFactors = FALSE))
  tb$plate <- plates

  hp <- hist[!duplicated(hist$plate_barcode), ]            # plate-level QC: earlier analysis + this pipeline
  pa_h <- data.frame(analysis_source = "run_history", plate_id = hp$plate_barcode, run_id = hp$run_id, screen = hp$screen,
    analysis_version = hp$analysis_version, passage = as.integer(hp$passage), seeding_cells = as.integer(hp$seeding_cells_per_well),
    plate_zprime = as.numeric(hp$plate_zprime), plate_qc = hp$plate_qc, qc_rule = hp$analysis_version,
    vehicle_mean_rlu = as.numeric(hp$vehicle_mean_rlu), stringsAsFactors = FALSE)
  qc <- res$qc; fit <- res$fits
  seeds <- tb$culture_event[tb$culture_event$event == "seed_plate", ]
  si <- match(as.Date(qc$seeded), seeds$event_date)
  is31 <- qc$model_id == "ORG-CR-031" & !is.na(si)
  pa_n <- data.frame(analysis_source = "pipeline_v2", plate_id = qc$plate_id, run_id = NA_character_, screen = "Autumn 2026",
    analysis_version = ANALYSIS_VERSION, passage = ifelse(is31, seeds$passage[si], NA), seeding_cells = ifelse(is31, seeds$seeding_cells[si], NA),
    plate_zprime = qc$zprime, plate_qc = qc$qc, qc_rule = sprintf("Z' >= %g", res$params$z_min), vehicle_mean_rlu = qc$vehicle_mean,
    kill_mean_rlu = qc$kill_mean, vehicle_cv_pct = qc$vehicle_cv, kill_cv_pct = qc$kill_cv, signal_to_background = qc$signal_to_background,
    chamber_temp_c = qc$temp_c, rotated_180 = qc$rotated, n_unreadable_wells = qc$n_bad_wells, n_excluded_wells = qc$n_excluded,
    stringsAsFactors = FALSE)
  tb$plate_analysis <- rbind(cbind(pa_h, kill_mean_rlu = NA_real_, vehicle_cv_pct = NA_real_, kill_cv_pct = NA_real_,
                                   signal_to_background = NA_real_, chamber_temp_c = NA_real_, rotated_180 = NA,
                                   n_unreadable_wells = NA_integer_, n_excluded_wells = NA_integer_)[, names(pa_n)], pa_n)

  h <- data.frame(analysis_source = "run_history", plate_id = hist$plate_barcode, compound = tolower(hist$compound),
    ic50_uM = as.numeric(hist$ic50_um), ic50_qualifier = hist$ic50_qualifier, emax_viability = as.numeric(hist$emax_viability_pct),
    auc = as.numeric(hist$auc), hill = NA_real_, r_squared = NA_real_, flags = NA_character_, stringsAsFactors = FALSE)
  n <- data.frame(analysis_source = "pipeline_v2", plate_id = fit$plate_id, compound = fit$compound, ic50_uM = fit$ic50_uM,
    ic50_qualifier = fit$ic50_qualifier, emax_viability = fit$emax_viability_pct, auc = fit$auc, hill = fit$hill,
    r_squared = fit$r_squared, flags = fit$flags, stringsAsFactors = FALSE)
  tb$response <- rbind(h, n)

  w <- res$wells
  status <- ifelse(!is.na(w$bad_token), "unreadable", ifelse(w$excluded %in% TRUE, "excluded", ifelse(!is.na(w$flag_reason), "flagged", "ok")))
  reason <- ifelse(!is.na(w$bad_token), w$bad_token, ifelse(w$excluded %in% TRUE, w$exclude_reason, w$flag_reason))
  tb$plate_well <- data.frame(plate_id = w$plate_id, well = w$well, well_row = w$row, well_col = w$col, role = w$role,
    compound = w$compound, conc_uM = w$conc_uM, rlu = w$rlu_raw, viability_pct = w$viability, well_status = status,
    status_reason = reason, stringsAsFactors = FALSE)

  a <- res$actions
  tb$well_action <- if (is.null(a) || !nrow(a)) data.frame(action_id = integer(), plate_id = character(), well = character(), action = character(),
                                                           reason = character(), entered_by = character(), entered_at = as.POSIXct(character()))
                    else data.frame(action_id = seq_len(nrow(a)), plate_id = a$plate_id, well = a$well, action = a$action, reason = a$reason,
                                    entered_by = a$entered_by, entered_at = a$entered_at, stringsAsFactors = FALSE)
  iss <- res$issues
  tb$data_correction <- data.frame(correction_id = seq_len(nrow(iss)), item = iss$item, source = iss$source, kind = iss$kind,
                                   description = iss$issue, stringsAsFactors = FALSE)
  tb$audit_log <- if (is.null(audit)) audit_empty() else audit
  tb
}

DB_DRIVER <- function() getOption("organoid.db_driver", "duckdb")     # "sqlite" is only a hook for offline tests
db_connect <- function(path = ":memory:") {
  if (DB_DRIVER() == "sqlite") return(dbConnect(RSQLite::SQLite(), path))
  if (!requireNamespace("duckdb", quietly = TRUE)) stop("Install the duckdb package first: install.packages('duckdb')", call. = FALSE)
  dbConnect(duckdb::duckdb(), dbdir = path)
}

cast_table <- function(d, types) {
  d <- d[, names(types), drop = FALSE]
  for (nm in names(types)) d[[nm]] <- switch(types[[nm]], c = as.character(d[[nm]]), n = as.numeric(d[[nm]]), i = as.integer(d[[nm]]),
                                             d = as.Date(d[[nm]]), t = as.POSIXct(d[[nm]]), l = as.logical(d[[nm]]))
  d
}

write_db <- function(con, tables) {
  for (stmt in strsplit(SCHEMA_SQL, ";", fixed = TRUE)[[1]]) if (nzchar(trimws(stmt))) dbExecute(con, stmt)
  for (nm in TABLE_ORDER) {
    d <- cast_table(tables[[nm]], TABLE_TYPES[[nm]])
    if (nrow(d)) dbAppendTable(con, nm, d)
    log_event("INFO", "table_loaded", table = nm, rows = nrow(d))
  }
  invisible(con)
}
build_db <- function(res, audit = NULL, path = ":memory:") { con <- db_connect(path); write_db(con, build_tables(res, audit)); con }


# ====================================== QUERIES ===========================================
run_all_queries <- function(con) {
  lines  <- strsplit(QUERIES_SQL, "\n", fixed = TRUE)[[1]]
  starts <- grep("^-- name: ", lines)
  ends   <- c(starts[-1] - 1, length(lines))
  out <- list()
  for (n in seq_along(starts)) {
    title <- sub("^-- name: ", "", lines[starts[n]])
    sql   <- paste(lines[(starts[n] + 1):ends[n]], collapse = "\n")
    out[[title]] <- tryCatch(dbGetQuery(con, sql), error = function(e) {       # one broken query must not stop the others
      log_event("ERROR", "query_failed", query = title, message = conditionMessage(e)); NULL })
  }
  out
}


# ====================================== CHECK THE SHEETS ==================================
LAYOUTS <- load_layouts()          # the hard-coded layout sheets and CONTROLS tables above
for (n in names(LAYOUTS)) {
  cat(sprintf("\nLayout %s: %d wells; compounds, top dose (uM) and dilution factor:\n", n, nrow(LAYOUTS[[n]]$codes)))
  print(LAYOUTS[[n]]$dilution[, c("row", "raw_name", "compound", "top_uM", "fold")], row.names = FALSE)
  for (msg in layout_problems(LAYOUTS[[n]])) cat("PROBLEM:", msg, "\n")
}
cat("\nLayouts parsed (hard-coded, nothing to load). Now run Script 2 (the web app): upload the 5 reference CSV files, then register each plate with its raw reader CSV. Script 3 holds the tests.\n")
