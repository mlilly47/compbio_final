# run_challenge2.R -- runs sql/q1.sql ... sql/q4.sql against data/genomics.duckdb (read-only)
# and writes outputs/sql/q1.csv ... q4.csv.   Needs: install.packages(c("DBI", "duckdb"))
# Run it from the project folder that holds data/ and sql/.
library(DBI)
db  <- "data/genomics.duckdb"
if (!file.exists(db)) stop("Put genomics.duckdb in the data/ folder first: ", normalizePath(".", mustWork = FALSE))
con <- dbConnect(duckdb::duckdb(), dbdir = db, read_only = TRUE)
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
dir.create("outputs/sql", recursive = TRUE, showWarnings = FALSE)
for (i in 1:4) {
  sql <- paste(readLines(sprintf("sql/q%d.sql", i), warn = FALSE), collapse = "\n")
  res <- dbGetQuery(con, sql)
  write.csv(res, sprintf("outputs/sql/q%d.csv", i), row.names = FALSE, na = "")
  cat(sprintf("q%d: %d rows -> outputs/sql/q%d.csv\n", i, nrow(res), i))
}
