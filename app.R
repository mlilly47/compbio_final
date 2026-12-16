# Entry point of the web app (Docker, shiny::runApp, Shiny Server). Logs go to logs/pipeline.jsonl as well as the console.
source("01_pipeline.R")     # functions, hard-coded layouts and controls, schema, queries
dir.create("logs", showWarnings = FALSE); set_log_dir("logs")
# Reference files found in data/raw are pre-loaded, so the app starts with the same inputs as the pipeline.
# (Uploading reference files in the left panel replaces them.)
PRELOADED <- character()
if (dir.exists("data/raw")) for (f in list.files("data/raw", pattern = "[.](csv|txt)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)) {
  txt <- tryCatch(as_text(readLines(f, warn = FALSE, encoding = "UTF-8")), error = function(e) "")
  k <- tryCatch(identify_reference(txt, basename(f)), error = function(e) NA_character_)
  if (!is.na(k) && !have_ref(k)) { assign(k, txt, envir = UPLOADS); PRELOADED <- c(PRELOADED, k)
    log_event("INFO", "input_file", file = basename(f), kind = "reference_preloaded", as = k) }
}
source("02_app.R")$value    # the last line of Script 2 is shinyApp(ui, server)
