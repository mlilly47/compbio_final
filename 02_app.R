# =====================================================================================
# 02_app.R -- Script 2: web app.   Run Script 1 first, in this same R session.
# Needs (once): install.packages(c("shiny", "DT"))
# All input files are CSV (a tab-separated .txt is also accepted).
#
# Order of work (results stay LOCKED until steps 1 and 2 are done):
# 1. Left panel: upload the 5 reference CSV files ONCE (model registry, run history, run sheet,
#    sequencing snapshot, culture log). Files are recognised by their column headings, so any file
#    name works. They guide the output and supply each plate's model, layout and dates.
# 2. Tab 1, Register a plate: upload the ONE raw plate-reader CSV that holds that plate, then enter
#    three things: plate ID, the date you register it, and your initials. Repeat for each plate
#    (a different file, or the same file with another plate ID). A misspelled plate ID (in the file,
#    the run sheet or your typing) is corrected and reported.
# 3. Click Analyse. Then flag/exclude wells (tab 2) and read the results (tabs 3-9).
# The plate layouts, dilution sheets and control tables are built into Script 1. Nothing is written
# to disk unless you press a download button.
# =====================================================================================
library(shiny); library(DT)
if (!exists("run_screen") || !exists("LAYOUTS"))
  stop("Run Script 1 (01_pipeline.R) first, in this same R session.")

NEW_REG     <- data.frame(plate_id = character(), registered_on = character(), registered_by = character(), stringsAsFactors = FALSE)
NEW_ACTIONS <- data.frame(plate_id = character(), well = character(), action = character(), reason = character(),
                          entered_by = character(), entered_at = as.POSIXct(character()), stringsAsFactors = FALSE)
REF_FILES   <- REF_KEYS
REF_LABELS  <- c(model_registry = "model registry", run_history = "run history", run_sheet_text = "run sheet", sequencing_snapshot = "sequencing snapshot", culture_log = "culture log")

ui <- fluidPage(
  titlePanel("Organoid drug-screen analysis"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Reference files"),
      helpText("If the files are in data/raw they are pre-loaded when the app starts; upload here to replace them. These guide the output: the run sheet gives each plate's model, layout and dates; the model registry checks model IDs;",
               "run history gives earlier results; the sequencing snapshot and culture log feed the SQL queries."),
      fileInput("ref_in", "The 5 reference CSV files (model registry, run history, run sheet, sequencing snapshot, culture log). Select all together.",
                multiple = TRUE, accept = c(".csv", ".txt")),
      tableOutput("ref_status"),
      hr(),
      numericInput("z_min", "Minimum Z' for a plate to pass QC", 0.5, min = 0, max = 1, step = 0.05),
      sliderInput("temp", "Allowed reader chamber temperature (C)", 15, 30, c(22, 26), step = 0.5),
      actionButton("run", "Analyse", class = "btn-primary"),
      hr(),
      downloadButton("dl_db", "Download database (DuckDB)"), br(), br(),
      downloadButton("dl_audit", "Download audit trail (CSV)"), br(), br(),
      downloadButton("dl_log", "Download logs (JSON lines)"), br(), br(),
      actionButton("to_console", "Send results to the R console"),
      helpText("Creates `res` (QC, IC50s, issues) and `con` (the database) in your R session.")),
    mainPanel(uiOutput("gate"), tabsetPanel(
      tabPanel("1. Register a plate", br(),
        h4("Step 1. Upload the raw plate-reader file for this plate"),
        div(class = "alert alert-warning", "Upload ONE LumiScan export (LS9_*.csv) that holds the plate you are registering.",
            "Upload the 5 reference files in the left panel first (once). To register another plate, upload its file here and repeat."),
        fileInput("reads_in", "Raw plate-reader file (one LS9_*.csv)", multiple = FALSE, accept = c(".csv", ".txt")),
        uiOutput("reads_summary"),
        conditionalPanel("output.have_staged",
          h4("Plates in this file"), DTOutput("found"), br(),
          h4("Step 2. Register the plate"),
          p("Three entries only: the plate ID, the date you are registering it, and your initials."),
          fluidRow(
            column(4, textInput("reg_plate", "Plate ID", placeholder = "MC384-10233")),
            column(4, dateInput("reg_date", "Registration date", value = Sys.Date())),
            column(4, textInput("reg_initials", "Your initials", placeholder = "e.g. JK"))),
          actionButton("reg_go", "Register plate", class = "btn-primary")),
        uiOutput("reg_msg"), h4("Plates registered in this session"), DTOutput("reg_table")),
      tabPanel("Pipeline database", br(),
        p("Plates already processed by the command-line pipeline (outputs/organoid.duckdb, built with: docker compose run --rm pipeline)."),
        uiOutput("pipe_note"), DTOutput("pipe_tbl")),
      tabPanel("2. Flag or exclude wells", br(),
        p("Needs an analysis (click Analyse first). Exclude removes the well from QC, normalization and curve fitting. Flag keeps it but marks it. A reason and your initials are required."),
        fluidRow(
          column(3, selectInput("wa_plate", "Plate", choices = NULL), textInput("wa_well", "Well", placeholder = "e.g. F17"),
                    textInput("wa_initials", "Your initials", placeholder = "e.g. JK")),
          column(3, radioButtons("wa_action", "Action", c("exclude", "flag"))),
          column(6, textAreaInput("wa_reason", "Reason (required)", rows = 3, placeholder = "e.g. visible bubble in well"),
                    actionButton("wa_go", "Apply", class = "btn-primary"))),
        uiOutput("wa_msg"), h4("Wells flagged or excluded in this session"), DTOutput("wa_table")),
      tabPanel("3. Data issues", br(), h4("Reads found"), DTOutput("decisions"),
               h4("Data issues, corrections and decisions"), DTOutput("issues")),
      tabPanel("4. Plate QC", br(), DTOutput("qc_table"), uiOutput("qc_messages")),
      tabPanel("5. Plate heatmap", br(),
        fluidRow(column(4, selectInput("hm_plate", "Plate", choices = NULL)),
                 column(4, radioButtons("hm_what", "Signal", c("normalized (% viability)" = "viability", "raw (RLU)" = "rlu"), inline = TRUE))),
        plotOutput("heatmap", height = "560px")),
      tabPanel("6. Dose-response", br(),
        fluidRow(column(4, selectInput("dr_model", "Model", choices = NULL)), column(4, selectInput("dr_compound", "Compound", choices = NULL))),
        plotOutput("curve", height = "460px")),
      tabPanel("7. IC50 / Emax / AUC", br(), downloadButton("dl_results", "Download results (CSV)"), br(), br(), DTOutput("results"),
               p("IC50 shown with '>' means it was not reached within the tested range: the top dose is shown, not an estimate.",
                 "AUC = area under mean % viability vs log10 dose, scaled to 0-1 (1 = no effect). Emax = mean % viability at the top dose.")),
      tabPanel("8. SQL queries", br(), uiOutput("query_picker"), verbatimTextOutput("query_text"), DTOutput("query_result")),
      tabPanel("9. Audit trail and logs", br(), h4("Audit trail (who, what, when, why)"), DTOutput("audit_table"),
               h4("Run log"), actionButton("refresh_log", "Refresh log"), DTOutput("log_table"))))))

server <- function(input, output, session) {
  rv <- reactiveValues(reads = NULL, staged = NULL, ref_version = 0, params = NULL, version = 0, registered = NEW_REG, actions = NEW_ACTIONS, audit = audit_empty())
  msg <- reactiveValues(reg = NULL, wa = NULL)
  st <- new.env()                                  # holds the open database connection
  rd_lines <- function(path) as_text(readLines(path, warn = FALSE, encoding = "UTF-8"))
  staged   <- reactive(if (is.null(rv$staged)) NULL else map_read_ids(rv$staged, sheet_ids()))    # IDs matched to the run sheet (typos fixed)
  read_ids <- reactive(if (length(staged())) vapply(staged(), function(x) x$plate_id, "") else character())   # plates in the file just uploaded

  # ---- ONE raw reader file is parsed the moment it is uploaded; its plates are only registered one at a time ----
  observeEvent(input$reads_in, {
    f <- input$reads_in
    r <- tryCatch(parse_lumiscan(rd_lines(f$datapath[1]), f$name[1]), error = function(e) {
      log_event("ERROR", "reader_file_failed", file = f$name[1], message = conditionMessage(e))
      showNotification(paste(f$name[1], "could not be read:", conditionMessage(e)), type = "error", duration = 10); list() })
    log_event("INFO", "input_file", file = f$name[1], kind = "reader_export", plates = length(r),
              plate_ids = paste(vapply(r, function(x) x$plate_id, ""), collapse = ","),
              unreadable_tokens = sum(vapply(r, function(x) length(x$bad_wells), 0L)))
    rv$staged <- r; msg$reg <- NULL
  })
  output$have_staged <- reactive(length(staged()) > 0); outputOptions(output, "have_staged", suspendWhenHidden = FALSE)
  output$reads_summary <- renderUI({
    r <- staged()
    if (is.null(r)) return(div(class = "alert alert-danger", "No reader file uploaded yet."))
    if (!length(r)) return(div(class = "alert alert-danger", "No plate reads could be found in that file."))
    div(class = "alert alert-success", sprintf("%s: %d plate read(s): %s.", r[[1]]$file, length(r), paste(unique(read_ids()), collapse = ", ")))
  })

  # ---- Reference files are recognised by their column headings (file name is the fallback) and stored as text ----
  observeEvent(input$ref_in, {
    f <- input$ref_in
    rm(list = intersect(REF_FILES, ls(UPLOADS)), envir = UPLOADS)
    for (i in seq_len(nrow(f))) {
      txt <- tryCatch(rd_lines(f$datapath[i]), error = function(e) NULL)
      hit <- if (is.null(txt)) NA_character_ else identify_reference(txt, f$name[i])
      if (!is.na(hit) && !have_ref(hit)) {
        assign(hit, txt, envir = UPLOADS)
        log_event("INFO", "input_file", file = f$name[i], kind = "reference", as = hit, characters = nchar(txt))
      } else {
        why <- if (is.na(hit)) "its column headings do not match any of the 5 reference files" else paste("another file was already recognised as the", REF_LABELS[[hit]])
        log_event("WARN", "input_file_ignored", file = f$name[i], message = why)
        showNotification(paste(f$name[i], "was ignored:", why), type = "warning", duration = 10)
      }
    }
    rv$ref_version <- rv$ref_version + 1; rv$version <- rv$version + 1
  })
  output$ref_status <- renderTable({
    rv$ref_version
    data.frame(file = unname(REF_LABELS[REF_FILES]), found = ifelse(vapply(REF_FILES, have_ref, TRUE), "yes", "MISSING"))
  })
  sheet_ids <- reactive({                          # plates listed in the uploaded run sheet
    rv$ref_version
    if (!have_ref("run_sheet_text")) return(character())
    tryCatch(tidy_barcode(run_sheet_raw()$plate_id), error = function(e) character())
  })

  # ---- The lock: results are shown only when every criterion is met ----
  gate <- reactive({
    rv$version
    c1 <- all(vapply(REF_FILES, have_ref, TRUE))
    c2 <- nrow(rv$registered) > 0 && length(rv$reads) > 0
    list(ok = c1 && c2, c1 = c1, c2 = c2)
  })
  lock_text <- function(g) paste("Results are locked until:", paste(c(
    if (!g$c1) "the 5 reference files are uploaded (left panel)",
    if (!g$c2) "at least one plate is registered with its raw plate-reader file (tab 1)"), collapse = "; "))
  output$gate <- renderUI({
    g <- gate(); mark <- function(ok, text) div(if (ok) "\u2714 " else "\u2718 ", text, style = paste0("color:", if (ok) "#2e7d32" else "#c62828"))
    div(class = if (g$ok) "alert alert-success" else "alert alert-danger",
        strong(if (g$ok) (if (is.null(rv$params)) "Everything is in place. Click Analyse." else "Results unlocked.") else "Results are locked."),
        mark(g$c1, "Reference files uploaded (5 of 5)"),
        mark(g$c2, if (nrow(rv$registered)) paste("Registered with raw data:", paste(rv$registered$plate_id, collapse = ", ")) else "At least one plate registered, with its raw plate-reader file"))
  })

  # ---- Analysis ----
  observeEvent(input$run, {
    g <- gate()
    if (!g$ok) { log_event("ERROR", "analyse_blocked", message = lock_text(g)); showNotification(lock_text(g), type = "error", duration = 10); return() }
    rv$params <- list(z = input$z_min, temp = input$temp); rv$version <- rv$version + 1
  })
  result <- reactive({
    shiny::validate(shiny::need(gate()$ok, lock_text(gate())))
    req(rv$params); rv$version
    tryCatch(run_screen(rv$reads, z_min = rv$params$z, temp_ok = rv$params$temp, verbose = FALSE,
                        registered = rv$registered, actions = rv$actions),
             error = function(e) { log_event("ERROR", "run_failed", message = conditionMessage(e))
               shiny::validate(shiny::need(FALSE, paste("Analysis stopped:", conditionMessage(e)))) })
  })
  db <- reactive({
    res <- result(); a <- rv$audit
    if (!is.null(st$con)) try(dbDisconnect(st$con, shutdown = TRUE), silent = TRUE)
    st$con <- build_db(res, a); st$con })
  queries <- reactive(run_all_queries(db()))
  session$onSessionEnded(function() if (!is.null(st$con)) try(dbDisconnect(st$con, shutdown = TRUE), silent = TRUE))

  observe({
    res <- result(); ids <- res$qc$plate_id
    updateSelectInput(session, "wa_plate", choices = ids); updateSelectInput(session, "hm_plate", choices = ids)
    updateSelectInput(session, "dr_model", choices = sort(unique(res$qc$model_id)))
  })
  observe({
    req(input$dr_model); res <- result()
    pl <- res$qc$plate_id[res$qc$model_id == input$dr_model]
    updateSelectInput(session, "dr_compound", choices = sort(unique(res$fits$compound[res$fits$plate_id %in% pl])))
  })
  tbl <- function(d, ...) datatable(d, rownames = FALSE, options = list(pageLength = 20, ...))
  show_msg <- function(m) if (!is.null(m)) tagList(
    lapply(m$errors, function(x) div(class = "alert alert-danger", x)),
    lapply(m$warnings, function(x) div(class = "alert alert-warning", x)),
    lapply(m$notes, function(x) div(class = "alert alert-info", x)),
    if (isTRUE(m$ok)) div(class = "alert alert-success", m$done))
  clean_initials <- function(x) toupper(gsub("\\s", "", s1(x)))

  # ---- Tab 1: plates in the uploaded file, and registration ----
  output$found <- renderDT({
    r <- staged(); req(length(r)); ids <- read_ids(); rv$version
    d <- data.frame(plate_id = ids, id_in_file = vapply(r, function(x) x$raw_id, ""), read_time = vapply(r, function(x) format(x$read_time, "%Y-%m-%d %H:%M"), ""),
                    chamber_temp_c = vapply(r, function(x) x$temp_c, 0), file = vapply(r, function(x) x$file, ""),
                    status = ifelse(ids %in% rv$registered$plate_id, "registered",
                             ifelse(ids %in% sheet_ids(), "not yet registered", "not in run sheet")), stringsAsFactors = FALSE)
    tbl(d, dom = "t") |> formatStyle("status", backgroundColor = styleEqual(c("not yet registered", "registered"), c("#fff3cd", "#d9f0d3")))
  })
  observeEvent(input$reg_go, {
    pid <- match_barcode(input$reg_plate, read_ids())$id; already <- pid %in% rv$registered$plate_id
    v <- validate_registration(input$reg_plate, input$reg_date, input$reg_initials, read_ids(), sheet_ids(),
                               setdiff(rv$registered$plate_id, pid))     # a further read of a registered plate is allowed
    if (!length(staged())) v$errors <- c("Upload the raw plate-reader file for this plate first (Step 1).", v$errors)
    if (!have_ref("run_sheet_text")) v$errors <- c(v$errors, "Upload the 5 reference files (left panel) first: the run sheet supplies each plate's model, layout and dates.")
    mine <- Filter(function(x) x$plate_id == pid, staged())
    if (already && length(mine) && any(vapply(rv$reads, function(x) x$plate_id == pid && x$file == mine[[1]]$file, TRUE)))
      v$errors <- c(v$errors, sprintf("Plate %s is already registered from this file. To add a re-read, upload the other file.", pid))
    v$ok <- !length(v$errors)
    if (!v$ok) { log_event("WARN", "validation_rejected", form = "register_plate", errors = paste(v$errors, collapse = " | ")); msg$reg <- v; return() }
    rv$reads <- c(rv$reads, mine)                                    # only registered plates' reads are kept and analysed
    if (!already) rv$registered <- rbind(rv$registered, v$row)
    rv$audit <- audit_add(rv$audit, v$row$registered_by, if (already) "add_read" else "register_plate", v$row$plate_id,
                          sprintf("%s on %s, from %s", if (already) "additional read added" else "registered", v$row$registered_on, mine[[1]]$file),
                          if (already) "another read of an already registered plate" else "plate registered in the app")
    log_event("INFO", if (already) "read_added" else "plate_registered", plate_id = v$row$plate_id, registered_on = v$row$registered_on,
              user = v$row$registered_by, file = mine[[1]]$file, reads = length(mine))
    v$done <- if (already) sprintf("Another read of %s was added from %s.", pid, mine[[1]]$file)
              else if (is.null(rv$params)) sprintf("Plate %s registered from %s. Register more plates, or click Analyse.", pid, mine[[1]]$file)
              else sprintf("Plate %s registered. All tables and figures were recalculated.", pid)
    msg$reg <- v; rv$version <- rv$version + 1
    updateTextInput(session, "reg_plate", value = ""); updateTextInput(session, "wa_initials", value = v$row$registered_by)
  })
  # ---- Pipeline database (read-only view of the file built by run_pipeline.R) ----
  pipe_data <- reactive({
    f <- "outputs/organoid.duckdb"; if (!file.exists(f)) return(NULL)
    con <- tryCatch(if (DB_DRIVER() == "sqlite") dbConnect(RSQLite::SQLite(), f, flags = RSQLite::SQLITE_RO)
                    else dbConnect(duckdb::duckdb(), dbdir = f, read_only = TRUE), error = function(e) NULL)
    if (is.null(con)) return(NULL); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
    tryCatch(dbGetQuery(con, "SELECT p.plate_id, p.model_id, p.layout, p.read_date, a.plate_zprime, a.plate_qc,
                                     (SELECT COUNT(*) FROM response r WHERE r.plate_id = p.plate_id AND r.analysis_source = a.analysis_source) AS compounds_fitted
                              FROM plate p JOIN plate_analysis a ON a.plate_id = p.plate_id AND a.analysis_source = 'pipeline_v2'
                              ORDER BY p.plate_id"), error = function(e) NULL)
  })
  output$pipe_note <- renderUI(if (is.null(pipe_data())) div(class = "alert alert-warning", "No pipeline database found yet. Run the pipeline first (it writes outputs/organoid.duckdb).")
                               else div(class = "alert alert-success", sprintf("%d plates in the pipeline database.", nrow(pipe_data()))))
  output$pipe_tbl <- renderDT(tbl(pipe_data(), dom = "t"))
  output$reg_msg <- renderUI(show_msg(msg$reg))
  output$reg_table <- renderDT(tbl(rv$registered, dom = "t"))

  # ---- Tab 2: flag / exclude wells ----
  observeEvent(input$wa_go, {
    if (is.null(rv$params)) { msg$wa <- list(ok = FALSE, errors = "Results are locked, or Analyse has not been clicked yet: wells can only be flagged on an analysed plate."); return() }
    ini <- clean_initials(input$wa_initials)
    v <- validate_well_action(input$wa_plate, input$wa_well, input$wa_action, input$wa_reason, result()$qc$plate_id, rv$actions)
    if (!grepl("^[A-Z]{2,5}$", ini)) { v$errors <- c("Your initials (2 to 5 letters) are required.", v$errors); v$ok <- FALSE }
    if (!v$ok) { log_event("WARN", "validation_rejected", form = "well_action", user = ini, errors = paste(v$errors, collapse = " | ")); msg$wa <- v; return() }
    rv$actions <- rbind(rv$actions, cbind(v$row, entered_by = ini, entered_at = Sys.time()))
    rv$audit <- audit_add(rv$audit, ini, paste0(v$row$action, "_well"), paste(v$row$plate_id, v$row$well), v$row$action, v$row$reason)
    log_event("INFO", "well_action", plate_id = v$row$plate_id, well = v$row$well, action = v$row$action, reason = v$row$reason, user = ini)
    v$done <- sprintf("Well %s on %s: %s recorded. All tables and figures were recalculated.", v$row$well, v$row$plate_id, v$row$action)
    msg$wa <- v; rv$version <- rv$version + 1
  })
  output$wa_msg <- renderUI(show_msg(msg$wa))
  output$wa_table <- renderDT(tbl(rv$actions, dom = "t"))

  # ---- Tabs 3-9: tables and figures (all behind the lock) ----
  output$decisions <- renderDT(tbl(result()$decisions, dom = "t"))
  output$issues    <- renderDT(tbl(result()$issues))
  qc_show <- reactive({
    q <- result()$qc[, c("plate_id", "model_id", "layout", "plate_status", "temp_c", "zprime", "qc", "vehicle_mean", "vehicle_cv",
                         "kill_mean", "kill_cv", "signal_to_background", "n_bad_wells", "n_excluded", "n_flagged", "rotated")]
    q[] <- lapply(q, function(x) if (is.numeric(x)) round(x, 2) else x); q })
  output$qc_table <- renderDT(tbl(qc_show(), dom = "t") |>
    formatStyle("qc", backgroundColor = styleEqual(c("PASS", "FAIL"), c("#d9f0d3", "#f4c7c3"))))
  output$qc_messages <- renderUI({
    q <- result()$qc; z <- rv$params$z
    tagList(lapply(seq_len(nrow(q)), function(i) tagList(
      if (q$qc[i] == "FAIL") div(class = "alert alert-danger", sprintf("%s: Z' %.2f is below %g. IC50s from this plate are not reliable.", q$plate_id[i], q$zprime[i], z)),
      if (q$rotated[i]) div(class = "alert alert-warning", sprintf("%s: the plate reads as turned 180 degrees from its layout; it was turned back before analysis.", q$plate_id[i])),
      if (q$n_bad_wells[i] > 0) div(class = "alert alert-info", sprintf("%s: %d unreadable well(s) (e.g. OVRFLW) were excluded.", q$plate_id[i], q$n_bad_wells[i])),
      if (q$n_excluded[i] > 0) div(class = "alert alert-info", sprintf("%s: %d well(s) excluded by a technician.", q$plate_id[i], q$n_excluded[i])),
      if (identical(q$plate_status[i], "myco_pending")) div(class = "alert alert-warning", sprintf("%s: mycoplasma test pending; treat results as provisional.", q$plate_id[i])))))
  })
  output$heatmap <- renderPlot({ req(input$hm_plate); w <- result()$wells; plot_plate_heatmap(w[w$plate_id == input$hm_plate, ], input$hm_plate, input$hm_what) })
  output$curve   <- renderPlot({ req(input$dr_model, input$dr_compound); plot_model_compound(result(), input$dr_model, input$dr_compound) })
  results_df <- reactive({ r <- results_table(result()); r[sapply(r, is.numeric)] <- lapply(r[sapply(r, is.numeric)], signif, 4); r })
  output$results <- renderDT(tbl(results_df()))

  output$query_picker <- renderUI(selectInput("query", "Query", names(queries()), width = "100%"))
  output$query_text <- renderText({ req(input$query)
    lines <- strsplit(QUERIES_SQL, "\n", fixed = TRUE)[[1]]
    s <- grep(paste0("^-- name: ", input$query, "$"), lines); e <- grep("^-- name: ", lines)
    e <- c(e[e > s], length(lines) + 1)[1] - 1
    paste(lines[(s + 1):e], collapse = "\n") })
  output$query_result <- renderDT({ req(input$query); tbl(queries()[[input$query]]) })

  output$audit_table <- renderDT(tbl(rv$audit))
  output$log_table <- renderDT({ input$refresh_log; rv$version; tbl(log_table()[rev(seq_len(nrow(log_table()))), ]) })

  # ---- downloads (locked as well) ----
  output$dl_db <- downloadHandler("organoid_screen.duckdb", function(file) {
    unlink(file); con <- build_db(result(), rv$audit, path = file); dbDisconnect(con, shutdown = TRUE)
    log_event("INFO", "database_downloaded", file = "organoid_screen.duckdb") })
  output$dl_audit   <- downloadHandler("audit_trail.csv", function(file) write.csv(rv$audit, file, row.names = FALSE))
  output$dl_log     <- downloadHandler("pipeline_log.jsonl", function(file) writeLines(LOG_ENV$lines, file))
  output$dl_results <- downloadHandler("ic50_emax_auc_results.csv", function(file) {
    r <- results_table(result()); r[sapply(r, is.numeric)] <- lapply(r[sapply(r, is.numeric)], signif, 6); write.csv(r, file, row.names = FALSE) })

  observeEvent(input$to_console, {
    assign("res", result(), envir = globalenv()); assign("con", db(), envir = globalenv())
    showNotification("Done: `res` and `con` are now in your R session.", type = "message")
  })
}

shinyApp(ui, server)
