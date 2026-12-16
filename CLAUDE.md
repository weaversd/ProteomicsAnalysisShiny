# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

R Shiny app ("Proteomics Explorer Dashboard") for quantitative proteomics: ingest search-engine output → normalize/impute → limma differential expression → Volcano/MA/Scatter plots → KEGG/GSEA enrichment (clusterProfiler, mouse & human) → exports. No package structure (no DESCRIPTION/NAMESPACE); it is plain scripts sourced in order. R >= 4.2 required. End-user docs live in `USER_MANUAL.md` (PDF/HTML are generated from it by the gitignored `generate_manual.R`).

## Commands

```bash
# Run the app (from repo root)
Rscript -e 'shiny::runApp(".", launch.browser = TRUE)'
# or: Rscript launch.R   (also installs missing deps into app_lib/ when R_LIBS_USER is unset)
# Windows end users: launch_app.bat (locates Rscript, sets R_LIBS_USER=app_lib, runs launch.R --vanilla)

# All tests (from repo root)
Rscript tests/testthat.R

# Single test file
Rscript -e 'testthat::test_file("tests/testthat/test-parsers.R")'
```

Test files `source("../../global.R")` etc. with paths relative to `tests/testthat/`, so they rely on testthat setting the working directory to the test folder. Running them via plain `source()` from the repo root will fail. Sourcing `global.R` auto-installs any missing CRAN/Bioconductor packages, so the first run can be slow and needs network access.

There is no linter or build step configured.

## Architecture

**Load order** (`app.R`): `global.R` → `R/parsers.R` → `ui.R` → `server.R`.
- `global.R`: package lists + auto-install/attach logic, `my_palette`, `readQFeatures2()` (builds a QFeatures object from a wide table), normalization QC plot helper, `assign_custom_protein_groups()`, environment audit, and `APP_VERSION` (from `git describe --tags`, fallback hard-coded string).
- Dependencies are declared in **two places**: `global.R` (the full set, authoritative) and a smaller list in `launch.R`. When adding a package, add it to `global.R` (and `launch.R` if it should be pre-installed by the launcher).

**Parsers** (`R/parsers.R`): one `parse_<format>(path)` per input (Spectronaut, MSFragger, DIA-NN, PEAKS, generic long/wide). Each must return `list(data = <long df>, geneDict = <df>)` where `data` has columns `Protein.ID, ID, Intensity, condition, BR, LogInt` (log2, zeros → NA) and `geneDict` is keyed by `Accession`. Dispatch is by the `input$data_source` string in `server.R`'s `observeEvent(input$file_upload, ...)`; adding a format means adding a parser, a `selectInput` choice in `ui.R`, and a branch there.

**Server** (`server.R`, one large `server()` function, sections numbered to match the 5 UI tabs in `ui.R`). Central state is `rv <- reactiveValues(raw_data, geneDict, sample_map, Qprot, norm_data, de_results, audit_log, impute_stats)`; the pipeline is button-driven (`observeEvent`) and each stage writes the next `rv` slot:
1. Upload → `rv$raw_data`/`rv$geneDict`. Sample-mapping UI is generated dynamically with input IDs `cond_<ID>`, `br_<ID>`, `tr_<ID>` (tech rep); `btn_process_import` builds `rv$sample_map` (incl. `new_ID`, `user_condition`) and optionally averages technical replicates.
2. `btn_apply_norm` → optional reference-protein pre-normalization, global normalization (median/mean/quantile/VSN), hybrid imputation (KNN for MAR / MinDet for MNAR, decided per condition by valid-value counts) → `rv$norm_data` (wide matrix, rownames = accessions).
3. `run_limma_analysis()` fits `~0 + group`, builds **all pairwise contrasts**, and stores `rv$de_results` as a named list (`"A-B"`) of topTables joined with per-condition means (`ExpQuant`, `RefQuant`, `Exp_Valid`, `Ref_Valid`) and `geneDict`; `exp_cond`/`ref_cond` are stored as attributes. In "No Imputation" mode, single-condition dropouts are appended with `logFC = ±Inf` and NA stats, and plots must handle these (drawn on margins).
4. Plots: `base_ggplot()` → `final_ggplot_object()` (ggplot, also converted with plotly). Contrast inversion is a display-time transform via `is_flipped()` (negates logFC, swaps Exp/Ref means); it is not baked into `rv$de_results`. Enrichment uses separate state `rv_enrich` and can take contrasts either from `rv$de_results` (respecting `is_flipped()`) or from an uploaded Excel workbook previously exported by the app (one sheet per contrast).
5. Exports: Excel, PNG/PDF, JSON audit (`rv$audit_log` + environment), RDS state, and a generated standalone R script.

**Coupling to watch for:**
- **RDS state schema**: `download_state` saves `raw_data, geneDict, norm_data, de_results, audit_log, sample_map`; the "Re-import Exported RDS/State" branch of the upload observer restores the same names, and the generated script also `readRDS`es it. Change all three together.
- **Reproducible script export** (section 5 of `server.R`) builds R code as `glue::glue()` string templates that **duplicate** parser, `readQFeatures2`, normalization and limma logic (e.g. the `parse_spectronaut` around line ~1550 is template text, not live code). Changes to pipeline logic should be mirrored there, and literal `{`/`}` inside templates must be doubled (`{{`/`}}`).
- **Excel export column/sheet layout** is consumed by the enrichment tab's Excel input path.
