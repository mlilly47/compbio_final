# AI usage

**Tool:** Claude (Anthropic), used in a chat session with code execution, over one working day.

**What the AI did**
* Wrote the first drafts of the R pipeline, the Shiny app, the test suite, the SQL queries (`sql/q1.sql` to `q4.sql`), the DuckDB schema, the Dockerfile and `docker-compose.yml`
* Ran the code in its own Linux sandbox against the supplied files: unit tests, simulated app sessions with `shiny::testServer`, and the SQL queries against `genomics.duckdb` (Python DuckDB).
* Found and fixed bugs when I reported errors from RStudio (for example a `validate()` name clash between `shiny` and `jsonlite`).

**What I did**
* Supplied the data and the assignment text, set the requirements and changed them as I looked at the results (registration fields, one raw file per plate, CSV inputs, hard-coded layouts, handling of misspelled IDs).
* Ran the code in RStudio and reported the errors and behaviour I saw.
* Chose what to keep, reviewed the results and the written decisions, and submitted them.

**What was and was not verified**
* The unit tests and simulated sessions passed in the AI's sandbox. The `duckdb` R package could not be installed there, so the database write path was tested through a SQLite stand-in and the queries through Python DuckDB.
* The Docker images and compose commands were not run by the AI. The app was not opened in a browser by the AI.

