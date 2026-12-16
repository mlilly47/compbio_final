# =====================================================================================
# run_pipeline.R -- the whole pipeline from raw files to database in ONE command:
#       Rscript run_pipeline.R [raw_dir] [database_file]
# Defaults:  raw_dir = data/raw     database_file = outputs/organoid.duckdb
#
# Reads    every .csv/.txt under raw_dir, classified by content: LumiScan reader exports (Plate ID + RLU)
#          and the 5 reference files (found by their column headings). Other files are logged and ignored.
# Writes   outputs/organoid.duckdb        the curated database (12 tables)
#          outputs/results.csv, outputs/plate_qc.csv, outputs/data_issues.csv
#          outputs/queries/*.csv          the 15 example SQL queries run on the database
#          logs/pipeline.jsonl            structured log (also printed to the console)
# Every plate that has a reader export is analysed. Plates registered in the web app additionally
# carry who registered them and when; plates run from here have no registration record.
# Re-running it replaces the database and the outputs. Exit status is non-zero if it fails.
# =====================================================================================
args   <- commandArgs(trailingOnly = TRUE)
raw    <- if (length(args) >= 1) args[1] else "data/raw"
dbfile <- if (length(args) >= 2) args[2] else "outputs/organoid.duckdb"
source("01_pipeline.R")
dir.create("logs", showWarnings = FALSE); dir.create(dirname(dbfile), recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/queries", recursive = TRUE, showWarnings = FALSE)
unlink(file.path("logs", "pipeline.jsonl")); set_log_dir("logs")           # a fresh log for each run
fail <- function(msg) { log_event("ERROR", "pipeline_failed", message = msg); cat("\nFAILED:", msg, "\n"); quit(status = 1) }

files <- list.files(raw, pattern = "[.](csv|txt)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
if (!length(files)) fail(sprintf("no CSV files found in '%s'", raw))
txt_of <- function(f) as_text(readLines(f, warn = FALSE, encoding = "UTF-8"))
is_reader <- function(txt) grepl("(^|\n)[\" ]*Plate ID", txt, perl = TRUE) && grepl("RLU", txt, fixed = TRUE)   # LumiScan export (has Plate ID and RLU)
reads <- list(); seen_ref <- character()
for (f in files) {                                  # every file is classified by its CONTENT, wherever it sits under raw_dir
  txt <- txt_of(f)
  if (is_reader(txt)) {
    r <- tryCatch(parse_lumiscan(txt, basename(f)),
                  error = function(e) { log_event("ERROR", "reader_file_failed", file = basename(f), message = conditionMessage(e)); list() })
    log_event("INFO", "input_file", file = basename(f), kind = "reader_export", plates = length(r),
              plate_ids = paste(vapply(r, function(x) x$raw_id, ""), collapse = ","),
              unreadable_tokens = sum(vapply(r, function(x) length(x$bad_wells), 0L)))
    reads <- c(reads, r)
  } else {
    k <- identify_reference(txt, basename(f))
    if (!is.na(k) && !k %in% seen_ref) { assign(k, txt, envir = UPLOADS); seen_ref <- c(seen_ref, k) }
    log_event(if (is.na(k)) "WARN" else "INFO", "input_file", file = basename(f), kind = if (is.na(k)) "not_used" else "reference", as = k)
  }
}
missing <- setdiff(REF_KEYS, seen_ref)
if (length(missing)) fail(paste("missing reference file(s):", paste(missing, collapse = ", ")))
if (!length(reads)) fail("no plate reads could be parsed from any reader export")

res <- tryCatch(run_screen(reads, verbose = FALSE), error = function(e) fail(conditionMessage(e)))
if (file.exists(dbfile)) unlink(dbfile)
con <- build_db(res, audit = NULL, path = dbfile)
log_event("INFO", "database_written", file = dbfile, tables = paste(dbListTables(con), collapse = ","))
qs <- run_all_queries(con)
for (n in names(qs)[!vapply(qs, is.null, TRUE)]) write.csv(qs[[n]], file.path("outputs/queries", paste0(n, ".csv")), row.names = FALSE, na = "")
dbDisconnect(con, shutdown = TRUE)
write.csv(results_table(res), "outputs/results.csv", row.names = FALSE, na = "")
write.csv(res$qc, "outputs/plate_qc.csv", row.names = FALSE, na = "")
write.csv(res$issues, "outputs/data_issues.csv", row.names = FALSE, na = "")
cat(sprintf("\nDone: %d plates, %d fits, %d data issues/corrections.\nDatabase: %s\nLog: logs/pipeline.jsonl\n",
            nrow(res$qc), nrow(res$fits), nrow(res$issues), dbfile))
