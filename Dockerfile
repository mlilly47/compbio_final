# One image for all four services (pipeline, sql, tests, app). Multi-architecture: builds on arm64 and amd64.
FROM rocker/r-ver:4.4.1

# system libraries needed by ggplot2 / shiny / duckdb at install time
RUN apt-get update && apt-get install -y --no-install-recommends \
      libcurl4-openssl-dev libssl-dev libxml2-dev zlib1g-dev libicu-dev \
      libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
      libpng-dev libjpeg-dev libtiff5-dev \
    && rm -rf /var/lib/apt/lists/*

# R packages. On Apple Silicon (arm64) some of these (duckdb) compile from source: the first build takes
# 15 to 30 minutes. -j4 speeds it up; later builds use the Docker cache.
ENV MAKEFLAGS="-j4"
RUN install2.r --error --skipinstalled --ncpus 4 \
      minpack.lm ggplot2 DBI duckdb jsonlite shiny DT testthat \
    && rm -rf /tmp/downloaded_packages

WORKDIR /app
COPY 01_pipeline.R 02_app.R 03_tests.R app.R run_pipeline.R run_tests.R run_challenge2.R ./
COPY sql ./sql
# data/ , outputs/ and logs/ are NOT copied into the image: docker-compose.yml mounts them from the host.
RUN mkdir -p data outputs/sql logs
EXPOSE 8080
CMD ["Rscript", "run_pipeline.R"]
