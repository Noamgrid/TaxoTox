# =============================================================================
# TaxoTox — Taxonomic Toxicity Assessment Tool
# =============================================================================
#
# PURPOSE:
#   TaxoTox assesses the potential mixture toxicity of environmental pollutant
#   assemblages at monitoring stations using the Toxic Unit (TU) framework and
#   the Pollution Toxicity Index (PTI). For each sample and each taxonomic
#   group (algae, crustaceans, fish), it computes per-compound TUs by dividing
#   the measured concentration by the median acute effect concentration
#   (LC50/EC50) retrieved from the pre-processed US EPA ECOTOX database.
#   The PTI is the dimensionless sum of all TUs for a sample and taxonomic
#   group — a value ≥ 1 indicates that the mixture may cause acute effects,
#   while ≥ 0.1 indicates potential chronic risk.
#
# METHODOLOGY:
#   Toxic Unit (TU) for compound i in sample j, taxonomic group g:
#       TU_ijg = C_ij / median_LC50_ig
#   where C_ij  = measured concentration of compound i in sample j (ng/L)
#         median_LC50_ig = median of all LC50/EC50 values in ECOTOX for
#                          compound i and group g (ng/L).
#
#   Pollution Toxicity Index (PTI) for sample j and group g:
#       PTI_jg = Σ TU_ijg   (sum over all detected compounds i)
#
# CASRN RESOLUTION PIPELINE:
#   Compound names from the user's file are mapped to CAS Registry Numbers
#   (CASRNs) in two sequential layers:
#     Layer 1 — Known_CAS (exact, instant): curated internal table of
#               commonly monitored compounds. Confirmed automatically.
#     Layer 2 — PubChem REST API (optional, requires internet): queries
#               the PubChem compound database via the webchem R package.
#               Candidates are presented for user review in the
#               step 2 (CASRN matching) card. Enabled by the "Web search" checkbox.
#   Compounds still unresolved after all layers can be assigned CASRNs
#   manually in step 2 (Manual rows / manual-entry form).
#
# ECOTOX DATA PREPARATION:
#   final_ecotox_data.fst is built once by running taxotox_install.R.
#   That script queries the local ECOTOXr SQLite cache, retains only
#   LC50/EC50/IC50 endpoints for fish, algae, and crustaceans, restricted to
#   one toxicological effect per taxon matching its standard OECD acute test
#   (fish: mortality; crustacean: mortality or immobilisation; algae:
#   population growth/GRO, EC50/IC50 only, plus a 48-120h duration window),
#   applies unit conversions to ng/L, and back-transforms (log)-reported values.
#   The resulting flat table is stored as an fst file for fast session
#   loading. taxotox_install.R's Step 0a offers to refresh the underlying
#   ECOTOX database (~3 months) before rebuilding, when run interactively.
#
# OUTPUT:
#   - Interactive per-sample and per-pollutant bar/box plots (ggplot2).
#   - Searchable DataTables with PTI colour-coded by risk threshold.
#   - Multi-sheet Excel workbook: original data, three toxicity sheets
#     (algae, crustacean, fish), CASRN report, toxicity coverage matrix.
#
# FILES:
#   Code/app.R               — this file (Shiny application)
#   Code/taxotox_install.R   — builds final_ecotox_data.fst from ECOTOX
#   Code/TaxoToxInstall_AFB.R— builds final_ecotox_data.fst from EPA
#                              Aquatic Life Benchmarks (validation only)
#   Code/install_dependencies.R — installs all required R packages
#   Data/Known_CAS.fst           — curated CASRN lookup table
#   Data/taxotox_reference.fst   — pre-aggregated denominators (median LC50, HC5,
#                                  predicted LC50, benchmarks, MoA) per compound × group
#   Data/final_ecotox_data.fst   — raw ECOTOX test results (install only, not deployed)
#
# AUTHORS: Noam Gridish, Yair Suari
#          School of Marine Sciences, Ruppin Academic Center, Israel
# LICENSE: MIT
# =============================================================================

# ── Dependencies ──────────────────────────────────────────────────────────────
# Core Shiny framework
library(shiny)
library(shinyjs)
# Excel import / export
library(openxlsx)
library(readxl)
# Tidy data manipulation
library(tidyr)
library(dplyr)
library(tidyverse)
library(purrr)
library(stringr)
# Fast columnar data storage (data.table and fst)
library(data.table)
library(bit64)
library(fst)
# Visualisation
library(ggplot2)
library(scales)
library(ggthemes)
library(ggpattern)
library(ggpubr)
library(ggpmisc)
library(hrbrthemes)
# Interactive tables in the UI
library(DT)
# Bootstrap 5 theming (colours, Google fonts)
library(bslib)
# webchem provides access to cheminformatics web databases (PubChem, CTS,
# ChemSpider, etc.) from R. Used here to query the PubChem REST API for
# CAS Registry Numbers when a compound is not found in Known_CAS.
# No API key is required for PubChem queries.
library(webchem)
# Miscellaneous
library(remotes)

# Allow uploads up to 500 MB (default is 5 MB)
options(shiny.maxRequestSize = 500 * 1024^2)

# =============================================================================
# USER INTERFACE
# =============================================================================
# Layout: a single column of cards, read top to bottom.
#   Header      — logo drop, TaxoTox wordmark, tagline, link to the User Guide.
#   Quick start — one-paragraph orientation + the three steps at a glance.
#   1 Upload    — file-format example, data layout, PubChem option, units note.
#   2 Match     — CASRN review table, manual entry, Advanced assessment option,
#                 and the "Submit selected lines and calculate toxicity" button.
#   3 Results   — how to read PTI, contribution plots, tables, Excel download.
# Steps 2 and 3 show a short "locked" placeholder until the previous step is
# done (driven by the tt_has_data / tt_has_results outputs in the server), so
# each step explains itself when the user reaches it.
# Styling: Bootstrap 5 via bslib (colours/fonts below) plus www/taxotox.css.
# Static assets (logo, favicon, CSS) live in Code/www/, which Shiny serves at
# the site root.
# =============================================================================

USER_GUIDE_URL <- "https://github.com/Noamgrid/TaxoTox/blob/main/Docs/User_Guide.md"

taxotox_theme <- bslib::bs_theme(
    version      = 5,
    primary      = "#1A6FC4",   # logo bright blue
    secondary    = "#5B6F86",
    info         = "#2A9BD8",
    success      = "#1E7A43",
    warning      = "#F0A202",
    danger       = "#C62828",
    bg           = "#FFFFFF",
    fg           = "#1F2D3D",
    base_font    = bslib::font_google("Inter",     wght = "400;500;600"),
    heading_font = bslib::font_google("Quicksand", wght = "500;600;700"),
    "border-radius" = "0.6rem"
)

# Card wrapper. `step` is a number (or NULL for unnumbered cards).
# `summary` (optional) is a one-line recap shown instead of the card body once
# the step is done (the server adds class "tt-done"); "Change" re-opens it.
.tt_card <- function(title, ..., step = NULL, id = NULL, class = NULL, summary = NULL) {
    div(class = paste("tt-card", class), id = id,
        div(class = "tt-card-title",
            if (!is.null(step)) span(class = "tt-step-num", span(class = "n", step), span(class = "ok", icon("check"))),
            span(title)),
        if (!is.null(summary))
            div(class = "tt-card-summary",
                summary,
                tags$a(href = "#", class = "tt-change",
                       onclick = sprintf("ttOpen('%s'); return false;", id), "Change")),
        if (is.null(summary)) tagList(...) else div(class = "tt-card-body", ...))
}

# Small client-side helpers: open a collapsed step card, jump to a step from
# the progress bar, and jump from a results tile to that taxon's plot.
.tt_js <- "
function ttOpen(id){var c=document.getElementById(id); if(!c) return;
  c.classList.add('tt-open'); $(c).trigger('shown');
  setTimeout(function(){c.scrollIntoView({behavior:'smooth',block:'start'});},50);}
function ttGo(n){var id=['card-upload','card-match','card-results'][n-1];
  var c=document.getElementById(id); if(!c || c.classList.contains('is-locked')) return;
  if(c.classList.contains('is-done')) ttOpen(id); else c.scrollIntoView({behavior:'smooth',block:'start'});}
function ttPlot(taxon){var t=document.querySelector('#results_tabs a[data-value=\"Plots\"]'); if(t) t.click();
  setTimeout(function(){var e=document.getElementById(taxon+'_contrib_plot');
    if(e) e.scrollIntoView({behavior:'smooth',block:'start'});},200);}
"

# Placeholder shown inside a step card until the previous step is done.
.tt_locked <- function(text) div(class = "tt-locked", icon("lock"), span(text))

# Small example table for the upload card (mirrors the User Guide).
.tt_example <- function(header, rows) {
    tags$table(class = "tt-example",
        tags$tr(lapply(header, tags$th)),
        lapply(rows, function(r) tags$tr(lapply(r, tags$td))))
}

ui <- fluidPage(
    theme = taxotox_theme,
    title = "TaxoTox — aquatic mixture toxicity screening",

    tags$head(
        tags$link(rel = "icon", type = "image/png", href = "favicon.png"),
        tags$link(rel = "stylesheet", type = "text/css", href = "taxotox.css"),
        tags$script(HTML(.tt_js))
    ),

    useShinyjs(),

    # ── Header ───────────────────────────────────────────────────────────────
    # The header has a slowly drifting light "ribbon" and two wave layers
    # (pure CSS animation, see taxotox.css; switched off for users who ask
    # their system for reduced motion).
    div(class = "tt-header",
        div(class = "tt-ribbon", `aria-hidden` = "true"),
        div(class = "tt-header-inner",
            div(class = "tt-drop-badge",
                tags$img(src = "taxotox-drop.png", class = "tt-drop", alt = "TaxoTox logo")),
            div(
                div(class = "tt-brand",
                    HTML('<span class="taxo">Taxo</span><span class="tox">Tox</span>')),
                div(class = "tt-tagline",
                    "Mixture toxicity assessment for aquatic ecosystems")
            ),
            div(class = "tt-header-links",
                tags$a(href = USER_GUIDE_URL, target = "_blank", "\U0001F4D6 User Guide"))
        ),
        # decorative waves along the bottom edge of the header. Each path's
        # wave period (720 units) divides the 1440-unit loop distance, so the
        # -50% translate ends exactly where it started and the restart of the
        # animation is invisible. Keep this true if the paths are edited.
        div(class = "tt-waves", `aria-hidden` = "true",
            HTML('<svg class="tt-wave w1" viewBox="0 0 2880 60" preserveAspectRatio="none">
                    <path d="M0,30 Q180,8 360,30 T720,30 T1080,30 T1440,30 T1800,30 T2160,30 T2520,30 T2880,30 L2880,60 L0,60 Z" fill="#F3F8FC" opacity="0.45"/></svg>'),
            HTML('<svg class="tt-wave w2" viewBox="0 0 2880 60" preserveAspectRatio="none">
                    <path d="M0,40 Q180,22 360,40 T720,40 T1080,40 T1440,40 T1800,40 T2160,40 T2520,40 T2880,40 L2880,60 L0,60 Z" fill="#F3F8FC"/></svg>'))
    ),

    # ── Progress bar (sticky) ───────────────────────────────────────────────
    # Classes is-active / is-done / is-locked are set by the server.
    div(class = "tt-stepper",
        div(class = "tt-stepper-inner",
            lapply(1:3, function(i) {
                lab <- c("Upload your data", "Match & calculate", "Results")[i]
                tagList(
                    if (i > 1) div(class = "tt-stepper-line", id = paste0("line-", i)),
                    tags$a(href = "#", id = paste0("ind-", i), class = "tt-stepper-item",
                           onclick = sprintf("ttGo(%d); return false;", i),
                           span(class = "tt-step-num", span(class = "n", i), span(class = "ok", icon("check"))),
                           span(class = "lab", lab)))
            }))),

    div(class = "tt-flow",

        # ── Quick start ──────────────────────────────────────────────────────
        # Kept deliberately short; detail lives in the User Guide so the two
        # don't drift out of sync.
        .tt_card("Quick start", id = "card-start", class = "tt-intro",
            p(HTML(paste0(
                "Three steps, following the cards below. For file formats, CASRN matching, ",
                "formulas, advanced methods and screencasts, see the ",
                "<a href='", USER_GUIDE_URL, "' target='_blank'><strong>TaxoTox User Guide</strong></a>.")))
        ),

        # ── Step 1: Upload ───────────────────────────────────────────────────
        .tt_card("Upload your data", step = 1, id = "card-upload",
                 summary = uiOutput("step1_summary", inline = TRUE),
            p(class = "tt-hint", HTML(
                "A CSV, Excel (.xlsx / .xls) or tab-delimited text file with one value per ",
                "pollutant per sample. Pick the layout that matches your file:")),

            # ── Data layout selector ─────────────────────────────────────────
            # "col" (default): rows = compounds, columns = stations.
            # "row"          : rows = stations, columns = compounds.
            # "row" is transposed after loading so the rest of the pipeline
            # always works on the (compounds × stations) layout. Must be set
            # before uploading.
            fluidRow(
                column(6,
                    radioButtons("data_orientation", "Data layout",
                                 choices = c("Pollutant names in first column (default)" = "col",
                                             "Station names in first column (pollutants in header row)" = "row"),
                                 selected = "col", width = "100%")),
                column(6,
                    div(class = "tt-example-wrap",
                        div(class = "tt-example-label", "Example of this layout"),
                        conditionalPanel("input.data_orientation == 'col'",
                            .tt_example(c("Compound", "Station1", "Station2", "…"),
                                        list(c("Caffeine",    "10.5", "18.2", "…"),
                                             c("Atrazine",    "2.1",  "0.5",  "…"),
                                             c("Bisphenol A", "2.1",  "0.3",  "…")))),
                        conditionalPanel("input.data_orientation == 'row'",
                            .tt_example(c("Station", "Caffeine", "Atrazine", "Bisphenol A", "…"),
                                        list(c("Station1", "10.5", "2.1", "2.1", "…"),
                                             c("Station2", "18.2", "0.5", "0.3", "…"))))))
            ),

            div(class = "tt-note units", HTML(
                "<strong>⚠ Units:</strong> all uploaded concentrations must be in <span class='tt-unit'>ng/L</span> ",
                "(nanograms per litre). TaxoTox does not convert units; other units will be ",
                "silently misread and give incorrect results.",
                "<div class='tt-note-line'><strong>⚠ Clean data:</strong> the table must contain only ",
                "pollutant names, sample names and <strong>numeric values</strong>. Remove any metadata ",
                "(units, notes, detection limits, extra header rows) and any signs such as ",
                "<span class='tt-unit'>&lt;</span> <span class='tt-unit'>&gt;</span> ",
                "<span class='tt-unit'>-</span> before uploading.</div>")),

            checkboxInput("use_pubchem",
                          "Search PubChem for unrecognised pollutant names",
                          value = TRUE, width = "100%"),

            fileInput("user_file", label = NULL,
                      buttonLabel = "Upload samples",
                      placeholder = "No file selected",
                      accept = c(
                          "text/csv",
                          "text/comma-separated-values,text/plain",
                          ".csv", ".xlsx", ".xls", ".txt", ".tsv"
                      ),
                      width = "100%"),
            uiOutput("step1_status")
        ),

        # ── Step 2: CASRN matching + calculate ───────────────────────────────
        .tt_card("Check CASRN matches & calculate", step = 2, id = "card-match",
                 summary = uiOutput("step2_summary", inline = TRUE),
            conditionalPanel("!output.tt_has_data",
                .tt_locked("Upload a file in step 1 to continue.")),
            conditionalPanel("output.tt_has_data",
                p(class = "tt-hint", HTML(
                    "Each pollutant name needs a CAS Registry Number (CASRN). Most are matched ",
                    "automatically; the table shows only the names that need you. ",
                    "<strong>PubChem</strong> suggestions are pre-ticked (untick any that are wrong), and ",
                    "<strong>Manual</strong> rows need a CASRN typed in and ticked. ",
                    "Rows left without a CASRN are left out of the calculation.")),
                uiOutput("duplicate_casrn_warning"),
                conditionalPanel("output.tt_has_review",
                    DTOutput("fuzzy_match_table")),
                conditionalPanel("!output.tt_has_review && !output.tt_has_results",
                    div(class = "tt-note ok", icon("check"),
                        " Every name was matched automatically — nothing to review.")),
                uiOutput("auto_matched_ui"),
                uiOutput("manual_entry_tab_ui"),
                tags$details(class = "tt-log",
                    tags$summary("Matching log"),
                    verbatimTextOutput("cas_search_summary")),

                # ── Advanced Assessment (A-4) ────────────────────────────────
                div(class = "tt-advanced",
                    checkboxInput("show_advanced",
                                  "Advanced assessment (additional mixture-toxicity methods)",
                                  value = FALSE, width = "100%"),
                    conditionalPanel(
                        condition = "input.show_advanced == true",
                        p(class = "tt-hint",
                          "Select the methods to add to the results and the Excel download. ",
                          "See the User Guide for what each one does."),
                        div(class = "tt-method-grid",
                            checkboxInput("method_hc5",       "HC5 PTI + msPAF EC50",    value = FALSE),
                            checkboxInput("method_benchmark", "Benchmark Hazard Index",  value = FALSE),
                            checkboxInput("method_ia",        "Independent Action (IA)", value = FALSE),
                            checkboxInput("method_cama",      "CAMA",                    value = FALSE),
                            checkboxInput("method_nowell",    "Nowell PTI — Sensitive & Median (Nowell et al. 2014)", value = FALSE)),
                        # Benchmark Hazard Index always uses US EPA (A-6); other
                        # frameworks were removed for low coverage (<3% each).
                        # Coverage warning (A-8) — rendered by server when coverage is low
                        uiOutput("advanced_coverage_warning")
                    )
                ),

                div(class = "tt-action-row",
                    uiOutput("calc_button_ui"),
                    uiOutput("step2_status"))
            )
        ),

        # ── Step 3: Results ──────────────────────────────────────────────────
        .tt_card("Results", step = 3, id = "card-results",
            conditionalPanel("!output.tt_has_results",
                .tt_locked("Results appear here after you calculate toxicity in step 2.")),
            conditionalPanel("output.tt_has_results",
                uiOutput("taxon_tiles"),
                h4("Reading the results"),
                p(class = "tt-hint", HTML(
                    "For each sample and taxonomic group, each pollutant's concentration is divided by its ",
                    "median LC50/EC50 (its <em>toxic unit</em>), and the toxic units are summed into the ",
                    "<strong>PTI</strong> (also shown as RQ<sub>tg</sub> in the plots).")),
                tags$table(class = "tt-risk-table",
                    tags$tr(tags$th("PTI"), tags$th("Interpretation")),
                    tags$tr(tags$td(class = "acute", "≥ 1.0"),
                            tags$td("Acute risk: the mixture may cause lethal or immobilisation effects")),
                    tags$tr(tags$td(class = "chronic", "0.1 – 1.0"),
                            tags$td("Chronic risk: sub-lethal effects on sensitive species are possible")),
                    tags$tr(tags$td(class = "low", "< 0.1"),
                            tags$td("Low risk: the mixture is unlikely to cause measurable toxicity"))
                ),

                tabsetPanel(id = "results_tabs", type = "pills",
                    tabPanel("Plots",
                        p(class = "tt-hint", style = "margin-top:14px;",
                          "Samples ranked by PTI for each taxonomic group. Each bar is split by the ",
                          "contribution of that group's five most toxic compounds."),
                        radioButtons("plot_n_samples", "Samples shown per taxon:",
                                     choices = c("Top 5" = "5", "Top 10" = "10", "All samples" = "all"),
                                     selected = "10", inline = TRUE, width = "100%"),
                        plotOutput("algae_contrib_plot",      height = "auto"),
                        br(),
                        plotOutput("crustacean_contrib_plot", height = "auto"),
                        br(),
                        plotOutput("fish_contrib_plot",       height = "auto")
                    ),
                    tabPanel("Tables",
                        p(class = "tt-hint", style = "margin-top:14px;",
                          "Toxic unit per compound and PTI per sample. PTI values ≥ 0.1 are highlighted ",
                          "orange and ≥ 1.0 red."),
                        h5("Algae"),
                        DTOutput("tox_table_algae"),
                        h5("Crustaceans", style = "margin-top:22px;"),
                        DTOutput("tox_table_crustacean"),
                        h5("Fish", style = "margin-top:22px;"),
                        DTOutput("tox_table_fish")
                    )
                ),

                div(class = "tt-download",
                    div(
                        h4("Download"),
                        p(class = "tt-hint", style = "margin:0;",
                          "A multi-sheet Excel workbook: legend, plots, your data, one sheet per ",
                          "taxonomic group, the CASRN report and data coverage.")),
                    uiOutput("download_button_ui")),

                div(class = "tt-note info",
                    strong("Disclaimer: "),
                    "TaxoTox is a research screening tool. Outputs are indicative only and should not be used as the sole basis for regulatory decisions or risk management actions. ",
                    "Predicted LC50 values (marked ~) carry additional uncertainty. ",
                    "Benchmark values reflect the listed jurisdiction and may not apply to all study contexts; regulatory benchmarks are periodically revised and users should verify currency with the issuing authority. ",
                    "Results depend on the ECOTOX database version installed.")
            )
        )

        # Reference data downloads (LC50/HC5 table, Known CASRN table) are
        # hidden for now. The download handlers are still defined in the
        # server (download_taxotox_reference, download_known_cas), so they can
        # be brought back by re-adding two downloadButton()s here.
    ),

    # ── Partner logos ────────────────────────────────────────────────────────
    div(class = "tt-partners",
        div(class = "tt-partners-label", "Developed in collaboration with"),
        div(class = "tt-partners-logos",
            tags$img(src = "partners/estuarine-research-center.png",
                     alt = "The Israeli Estuarine Research Center"),
            tags$img(src = "partners/ruppin.webp",
                     alt = "Ruppin Academic Center"),
            tags$img(src = "partners/huji.webp", class = "wide",
                     alt = "The Hebrew University of Jerusalem"))),

    div(class = "tt-footer",
        "TaxoTox · toxicity data from the US EPA ECOTOX Knowledgebase · ",
        tags$a(href = USER_GUIDE_URL, target = "_blank", "User Guide"), " · ",
        tags$a(href = "https://github.com/Noamgrid/TaxoTox", target = "_blank", "GitHub"))
)

# =============================================================================
# SERVER
# =============================================================================

# ID of the Google Sheet used to log new compounds from app sessions.
# The Sheet must be shared with the service account in taxotox-service.json.
# Set TAXOTOX_SHEET_ID as an env var to override (e.g. for testing).
TAXOTOX_SHEET_ID <- "1pftfWQNfIStasPqH1CvpDSAH3yHxYmjhggvAwlBaxDA"
LOG_SHEET_NAME   <- "app_log"

# Hard cap on how many unresolved compound names a single upload will send to
# the PubChem API (two blocking HTTP calls each, ~1-2s/compound). Without this
# cap, a large file with many unresolved names (e.g. uploaded with the wrong
# data-orientation setting) triggers an unbounded serial network loop that
# freezes the whole session for hours. Names beyond the cap are routed
# straight to Manual CASRN Entry instead. Override via env var for tuning.
PUBCHEM_MAX_AUTO <- as.integer(Sys.getenv("TAXOTOX_PUBCHEM_MAX_AUTO", unset = 200))

server <- function(input, output, session) {

    # ── Reactive state ────────────────────────────────────────────────────────
    # All mutable application state is stored in a single reactiveValues object
    # to avoid scattered reactive dependencies and simplify reasoning about
    # data flow.
    v <- reactiveValues(
        user_data            = NULL,     # data.table: PREFERRED_NAME + one column per station (ng/L)
        p_vector             = NULL,     # character vector of compound names from the uploaded file
        summary_log          = c("Welcome to TaxoTox! Please upload a file to begin."),
        casrn_results        = NULL,     # (reserved for future use)
        fuzzy_to_review      = NULL,     # data.table of fuzzy matches awaiting user confirmation
        manual_to_fill       = NULL,     # data.table of compounds with no CASRN yet
        final_search_results = data.table(),  # accumulates confirmed PREFERRED_NAME / CASRN pairs
        tox_results          = NULL,     # named list of result data.tables (one per taxonomic group)
        hc5_results          = NULL,     # named list: HC5-based TU tables per group (advanced Excel)
        benchmark_results    = NULL,     # named list: one HI table per selected benchmark framework
        ia_results           = NULL,     # named list: IA effect-fraction tables per group
        cama_results         = NULL,     # data.frame: CAMA E_mix per sample
        manual_additions     = data.table(PREFERRED_NAME = character(), CASRN = character(), source = character()),
        pending_unfound      = NULL       # saved when orientation-check modal is shown
    )

    # ── Static reference data (loaded once at session start) ─────────────────
    # Known_CAS        : Curated table of compound name → CASRN mappings.
    # final_ecotox_data: Pre-processed ECOTOX data containing median acute
    #                    LC50/EC50 (conc_ng_L) per compound (cas_number) and
    #                    taxonomic group (ecotox_group).
    .data_dir          <- if (dir.exists("../Data")) "../Data" else "Data"
    Known_CAS          <- read.fst(file.path(.data_dir, "Known_CAS.fst"),         as.data.table = TRUE)
    taxotox_reference  <- read.fst(file.path(.data_dir, "taxotox_reference.fst"), as.data.table = FALSE) %>%
        mutate(cas_number = as.character(cas_number))

    # msPAF_EC50 (de Zwart & Posthuma, 2005, Environ. Toxicol. Chem.
    # 24(11):2665-2679; see Docs/TaxoTox_Technical_Methods.md Section 5.5)
    # needs sigma_ec50, added to taxotox_reference.fst's schema by
    # Code/taxotox_install.R steps 7b/7c. If the deployed .fst predates that
    # change, degrade gracefully (msPAF_EC50 = NA) instead of crashing the
    # HC5 tab.
    if (!"sigma_ec50" %in% names(taxotox_reference)) {
        taxotox_reference$sigma_ec50 <- NA_real_
        message("taxotox_reference.fst has no sigma_ec50 column (pre-msPAF_EC50 build) -- ",
                "msPAF_EC50 will be NA until Code/taxotox_install.R is re-run.")
    }

    # ── Reference Data download handlers ──────────────────────────────────────
    # Let users download the same reference tables the app uses internally,
    # as Excel workbooks, for transparency / offline reference.
    output$download_taxotox_reference <- downloadHandler(
        filename = function() "taxotox_reference_data.xlsx",
        content  = function(file) openxlsx::write.xlsx(taxotox_reference, file)
    )

    output$download_known_cas <- downloadHandler(
        filename = function() "taxotox_known_cas.xlsx",
        content  = function(file) openxlsx::write.xlsx(as.data.frame(Known_CAS), file)
    )

    # ── Step visibility flags (drive the locked placeholders in the UI) ──────
    # has_review: the review table has rows that need the user (PubChem or
    # Manual). Known_CAS rows are auto-confirmed and listed separately.
    has_review <- reactive(!is.null(v$fuzzy_to_review) &&
                           any(v$fuzzy_to_review$source != "Known_CAS"))
    output$tt_has_data    <- reactive(!is.null(v$p_vector))
    output$tt_has_review  <- reactive(has_review())
    output$tt_has_results <- reactive(!is.null(v$tox_results))
    for (.o in c("tt_has_data", "tt_has_review", "tt_has_results"))
        outputOptions(output, .o, suspendWhenHidden = FALSE)

    # ── Step states: progress bar + card colours + collapsing ────────────────
    # Each step is "done", "active" or "locked". Done cards 1 and 2 collapse to
    # a one-line summary (their "Change" link re-opens them). Any change of
    # state closes cards the user had re-opened.
    observe({
        has_data <- !is.null(v$p_vector)
        has_res  <- !is.null(v$tox_results)
        st <- c(if (has_data) "done" else "active",
                if (has_res) "done" else if (has_data) "active" else "locked",
                if (has_res) "active" else "locked")
        cards <- c("card-upload", "card-match", "card-results")
        for (i in 1:3) for (cls in c("done", "active", "locked")) {
            shinyjs::toggleClass(cards[i],             paste0("is-", cls), condition = st[i] == cls)
            shinyjs::toggleClass(paste0("ind-", i),    paste0("is-", cls), condition = st[i] == cls)
        }
        for (i in 2:3) shinyjs::toggleClass(paste0("line-", i), "is-done", condition = st[i] != "locked")
        shinyjs::removeClass(selector = ".tt-card.tt-open", class = "tt-open")
    })

    output$step1_summary <- renderUI({
        req(v$p_vector)
        tagList(span(class = "tt-status ok", icon("check"), " ", input$user_file$name),
                span(class = "tt-sum-text",
                     paste0(length(v$p_vector), " compounds · ",
                            ncol(v$user_data) - 1L, " samples")))
    })

    output$step2_summary <- renderUI({
        req(v$tox_results)
        n_cas  <- length(unique(v$final_search_results$PREFERRED_NAME))
        n_left <- length(v$p_vector) - n_cas
        tagList(span(class = "tt-status ok", icon("check"), " ", n_cas, " compounds with a CASRN"),
                if (n_left > 0) span(class = "tt-status warn", n_left, " left out (no CASRN)"),
                if (any_advanced()) span(class = "tt-sum-text", "+ advanced methods"))
    })

    # Names confirmed automatically from Known_CAS (no `source`), listed in a
    # folded section under the review table so the table stays short.
    output$auto_matched_ui <- renderUI({
        fs <- v$final_search_results
        req(nrow(fs) > 0)
        auto <- if ("source" %in% names(fs)) fs[is.na(fs$source) | fs$source == "Known_CAS"] else fs
        if (nrow(auto) == 0) return(NULL)
        tags$details(class = "tt-log",
            tags$summary(sprintf("✓ %d compound%s matched automatically — show list",
                                 nrow(auto), if (nrow(auto) == 1) "" else "s")),
            div(class = "tt-auto-list",
                tags$table(class = "tt-example",
                    tags$tr(tags$th("Compound"), tags$th("CASRN")),
                    lapply(seq_len(nrow(auto)), function(i)
                        tags$tr(tags$td(auto$PREFERRED_NAME[i]), tags$td(auto$CASRN[i]))))))
    })

    # Results summary: one tile per taxonomic group in its plot colour.
    output$taxon_tiles <- renderUI({
        req(v$tox_results)
        div(class = "tt-tiles",
            lapply(names(.PLOT_TAXA), function(k) {
                tx  <- .PLOT_TAXA[[k]]
                df  <- v$tox_results[[tx$sheet]]
                pti <- if (!is.null(df) && "PTI" %in% names(df)) df$PTI else numeric(0)
                pti <- pti[!is.na(pti)]
                top <- if (length(pti)) max(pti) else NA
                n_ac <- sum(pti >= 1); n_ch <- sum(pti >= 0.1 & pti < 1)
                lvl <- if (is.na(top)) "none" else if (top >= 1) "acute" else if (top >= 0.1) "chronic" else "low"
                tags$a(href = "#", class = paste("tt-tile", lvl),
                       style = sprintf("--tile:%s;", tx$colour),
                       onclick = sprintf("ttPlot('%s'); return false;", k),
                       div(class = "tt-tile-name", tx$label),
                       div(class = "tt-tile-value",
                           if (is.na(top)) "—" else formatC(top, digits = 2, format = "fg", flag = "#")),
                       div(class = "tt-tile-label", "highest PTI"),
                       div(class = "tt-tile-counts",
                           span(class = "acute",   n_ac, " acute"), " · ",
                           span(class = "chronic", n_ch, " chronic"), " · ",
                           paste0(length(pti), " samples")))
            }))
    })

    # Scroll a step card into view (replaces the old tab switching).
    .scroll_to <- function(id)
        shinyjs::runjs(sprintf(
            "setTimeout(function(){var e=document.getElementById('%s'); if(e) e.scrollIntoView({behavior:'smooth', block:'start'});}, 150);", id))

    # ── Button state management (D) ───────────────────────────────────────────
    # The calculate button is usable once there is either something confirmed
    # or a review table to submit (submitting and calculating is one click).
    calc_ready <- reactive({
        !is.null(v$p_vector) && (nrow(v$final_search_results) > 0 || has_review())
    })

    observe({
        if (calc_ready()) shinyjs::enable("start_toxicity_calc")
        else              shinyjs::disable("start_toxicity_calc")
    })

    observe({
        if (!is.null(v$tox_results)) shinyjs::enable("download_results")
        else                         shinyjs::disable("download_results")
    })

    # ── Advanced panel reactive helpers ──────────────────────────────────────────

    # Any advanced method selected?
    any_advanced <- reactive({
        input$show_advanced &&
            (input$method_hc5 || input$method_benchmark || input$method_ia || input$method_cama ||
             input$method_nowell)
    })

    # Dynamic button labels
    # Buttons are rendered already disabled when their prerequisites aren't
    # met; the observers above only fire on state changes, so without this a
    # freshly rendered button (page load, or toggling Advanced) starts enabled.
    .maybe_disabled <- function(tag, ready) if (ready) tag else shinyjs::disabled(tag)

    output$calc_button_ui <- renderUI({
        label <- paste0(
            if (has_review()) "Submit selected lines and calculate toxicity"
            else if (!is.null(v$tox_results)) "Recalculate toxicity"
            else "Calculate toxicity",
            if (any_advanced()) " (basic & advanced)" else "")
        btn <- actionButton("start_toxicity_calc", label,
                            icon  = icon("flask"),
                            class = "btn-primary btn-lg btn-tt-wrap")
        .maybe_disabled(btn, calc_ready())
    })

    output$download_button_ui <- renderUI({
        label <- if (any_advanced()) "Download basic & advanced results" else "Download results (Excel)"
        btn <- downloadButton("download_results", label, class = "btn-primary btn-tt-wrap")
        .maybe_disabled(btn, !is.null(v$tox_results))
    })

    # Coverage warning: fraction of matched compounds that have the required column
    output$advanced_coverage_warning <- renderUI({
        req(any_advanced(), v$tox_results)
        msgs <- character(0)

        matched_cas <- unique(gsub("-", "", v$final_search_results$CASRN))
        ref_matched <- taxotox_reference %>% filter(cas_number %in% matched_cas)
        n <- length(matched_cas)

        if (input$method_hc5) {
            n_covered <- ref_matched %>%
                filter(!is.na(hc5_ssd_ng_L) | !is.na(hc5_model_ng_L)) %>%
                distinct(cas_number) %>% nrow()
            pct <- round(100 * n_covered / max(n, 1))
            if (pct < 80) msgs <- c(msgs, sprintf("HC5: %d%% compound coverage", pct))
        }
        if (input$method_benchmark) {
            bm_cols <- c("benchmark_usepa_fish_acute_ng_L")
            for (col in bm_cols) {
                if (!col %in% names(ref_matched)) next
                n_covered <- ref_matched %>% filter(!is.na(.data[[col]])) %>%
                    distinct(cas_number) %>% nrow()
                pct <- round(100 * n_covered / max(n, 1))
                label <- switch(col,
                    benchmark_usepa_fish_acute_ng_L  = "US EPA")
                if (pct < 80) msgs <- c(msgs, sprintf("%s: %d%% compound coverage", label, pct))
            }
        }
        if (input$method_nowell) {
            n_covered <- ref_matched %>%
                filter(!is.na(stc_nowell_ng_L)) %>%
                distinct(cas_number) %>% nrow()
            pct <- round(100 * n_covered / max(n, 1))
            if (pct < 80) msgs <- c(msgs, sprintf("Nowell PTI: %d%% compound coverage", pct))
        }

        if (length(msgs) == 0) return(NULL)
        tags$div(
            style = "background:#fff3cd; border:1px solid #ffc107; border-radius:4px; padding:6px 8px; margin-top:6px; font-size:0.82em;",
            tags$strong("\u26a0 Low coverage:"),
            tags$ul(style = "margin:4px 0 0 0; padding-left:16px;",
                    lapply(msgs, tags$li))
        )
    })

    # ── Sidebar status badges (E) ─────────────────────────────────────────────
    output$step1_status <- renderUI({
        req(v$p_vector)
        n_total   <- length(v$p_vector)
        n_matched <- nrow(v$final_search_results)
        cls <- if (n_matched == n_total) "tt-status ok" else "tt-status warn"
        span(class = cls,
             paste0("\u2713 ", n_matched, " / ", n_total, " compounds matched"))
    })

    output$step2_status <- renderUI({
        req(v$tox_results)
        div(style = "margin-top:8px;",
            span(class = "tt-status ok", "\u2713 Toxicity calculated"))
    })

    # =========================================================================
    # HELPER FUNCTIONS
    # =========================================================================

    # ── load_user_file ────────────────────────────────────────────────────────
    # Reads the user-uploaded concentration file into a data.table, dispatching
    # on file extension. Supported: CSV, TXT (tab-delimited), TSV, XLS, XLSX.
    load_user_file <- function(file_path) {
        ext <- tools::file_ext(file_path)
        df <- switch(tolower(ext),
                     "csv"  = read.csv(file_path, stringsAsFactors = FALSE),
                     "txt"  = read.delim(file_path, stringsAsFactors = FALSE),
                     "tsv"  = read.delim(file_path, sep = "\t", stringsAsFactors = FALSE),
                     "xls"  = readxl::read_excel(file_path),
                     "xlsx" = readxl::read_excel(file_path),
                     stop("Unsupported file type: ", ext)
        )
        return(as.data.table(df))
    }

    # ── .canon_casrn ─────────────────────────────────────────────────────────
    # Normalises a CASRN to the standard dashed form (e.g. "52645531" or
    # "52645-53-1" -> "52645-53-1") regardless of how it was typed/pasted.
    # CAS Registry Numbers always split into (leading digits)-(2 digits)-(1
    # check digit) counting from the right, so this is purely mechanical.
    # Keeping CASRN dashed matters beyond cosmetics: the CompTox API's DTXSID
    # search only reliably resolves dashed CASRNs (~99% dashed vs. ~22%
    # dash-free, confirmed against Data/dtxsid_map.csv), so any dash-free
    # CASRN entering Known_CAS.fst quietly loses CompTox gap-fill coverage.
    .canon_casrn <- function(x) {
        d <- gsub("[^0-9]", "", trimws(x))
        vapply(d, function(di) {
            if (nchar(di) < 4) return(di)
            n <- nchar(di)
            paste0(substr(di, 1, n - 3), "-", substr(di, n - 2, n - 1), "-", substr(di, n, n))
        }, character(1), USE.NAMES = FALSE)
    }

    # ── .gs4_auth_auto ────────────────────────────────────────────────────────
    # Authenticates with Google Sheets using the service account JSON bundled
    # alongside app.R (gitignored, uploaded to shinyapps.io with the app).
    # Falls back to interactive OAuth if the file is absent (dev machines that
    # haven't downloaded the key yet).
    .GS4_KEY_PATH <- "taxotox-service.json"
    .gs4_auth_auto <- function() {
        if (file.exists(.GS4_KEY_PATH)) {
            googlesheets4::gs4_auth(path = .GS4_KEY_PATH)
        } else {
            googlesheets4::gs4_auth()   # interactive OAuth — browser prompt
        }
    }

    # ── .ensure_log_tab / log_event ──────────────────────────────────────────
    # Creates the app_log tab in the Google Sheet if it does not already exist,
    # then appends one structured row per event. Both functions are fire-and-
    # forget: they wrap every Google Sheets call in tryCatch and never throw,
    # so a logging failure can never crash the app.
    .ensure_log_tab <- function(sheet_id) {
        tryCatch({
            .gs4_auth_auto()
            existing <- googlesheets4::sheet_names(sheet_id)
            if (!LOG_SHEET_NAME %in% existing) {
                googlesheets4::sheet_add(ss = sheet_id, sheet = LOG_SHEET_NAME)
                header <- data.frame(
                    timestamp   = character(), level       = character(),
                    event       = character(), message     = character(),
                    session_id  = character(), file_name   = character(),
                    n_compounds = integer(),   n_samples   = integer(),
                    stringsAsFactors = FALSE
                )
                googlesheets4::sheet_write(data = header, ss = sheet_id,
                                           sheet = LOG_SHEET_NAME)
            }
        }, error = function(e) invisible(NULL))
    }

    log_event <- function(level, event, message,
                          session_id  = NA_character_,
                          file_name   = NA_character_,
                          n_compounds = NA_integer_,
                          n_samples   = NA_integer_) {
        sheet_id <- Sys.getenv("TAXOTOX_SHEET_ID", unset = TAXOTOX_SHEET_ID)
        if (!nzchar(sheet_id)) return(invisible(NULL))
        row <- data.frame(
            timestamp   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
            level       = level,
            event       = event,
            message     = as.character(message)[1],
            session_id  = as.character(session_id),
            file_name   = as.character(file_name),
            n_compounds = as.integer(n_compounds),
            n_samples   = as.integer(n_samples),
            stringsAsFactors = FALSE
        )
        tryCatch({
            .gs4_auth_auto()
            googlesheets4::sheet_append(ss = sheet_id, data = row,
                                        sheet = LOG_SHEET_NAME)
        }, error = function(e) invisible(NULL))
    }

    # ── Session logging init ──────────────────────────────────────────────────
    .session_id <- substr(session$token, 1, 8)
    local({
        sid <- Sys.getenv("TAXOTOX_SHEET_ID", unset = TAXOTOX_SHEET_ID)
        if (nzchar(sid)) .ensure_log_tab(sid)
    })
    log_event("INFO", "session_start", "New session", session_id = .session_id)

    # ── append_to_temp_cas ────────────────────────────────────────────────────
    # Appends newly confirmed PREFERRED_NAME / CASRN / source rows to the
    # curation Google Sheet, so data persists across shinyapps.io server
    # restarts and curation always has one authoritative source. Curation is
    # Sheets-only now (no local temp_CAS.fst fallback) -- TAXOTOX_SHEET_ID has
    # a real default (see top of file), so a genuinely empty sheet_id only
    # happens if that default is deliberately overridden to "".
    #
    # CASRN is kept in its standard dashed form (NOT stripped) -- the CompTox
    # API's DTXSID search only reliably resolves dashed CASRNs (empirically:
    # ~99% resolution dashed vs. ~22% dash-free), so writing dash-free here
    # would silently sabotage taxotox_install.R's CompTox gap-fill for every
    # compound curated through this path.
    #
    # `source` records how each row was obtained ("Manual" or "API") so
    # taxotox_curate.R can show reviewers where a candidate came from.
    #
    # Before appending, filters out rows whose normalized (dash/case
    # insensitive) PREFERRED_NAME or CASRN already exists in Known_CAS.fst or
    # in the sheet's current pending rows -- previously every call appended
    # unconditionally, which is why the pending sheet accumulated hundreds of
    # duplicate entries for the same handful of compounds.
    append_to_temp_cas <- function(new_data) {
        if (!all(c("PREFERRED_NAME", "CASRN") %in% names(new_data)))
            stop("New data must contain PREFERRED_NAME and CASRN columns.")
        if (!"source" %in% names(new_data)) new_data$source <- NA_character_
        new_data <- new_data %>%
            mutate(CASRN = .canon_casrn(CASRN)) %>%
            select(PREFERRED_NAME, CASRN, source)

        sheet_id <- Sys.getenv("TAXOTOX_SHEET_ID", unset = TAXOTOX_SHEET_ID)

        if (!nzchar(sheet_id)) {
            warning("TAXOTOX_SHEET_ID is empty — compound not logged (curation is Sheets-only).")
            return(invisible(NULL))
        }

        .norm_cas  <- function(x) gsub("[^0-9]", "", x)
        .norm_name <- function(x) tolower(trimws(x))

        tryCatch({
            library(googlesheets4)
            .gs4_auth_auto()

            existing <- tryCatch(
                googlesheets4::read_sheet(sheet_id, col_types = "ccc") %>% as.data.frame(),
                error = function(e) data.frame(PREFERRED_NAME = character(), CASRN = character())
            )
            already_seen_name <- c(.norm_name(existing$PREFERRED_NAME), .norm_name(Known_CAS$PREFERRED_NAME))
            already_seen_cas  <- c(.norm_cas(existing$CASRN),  .norm_cas(Known_CAS$CASRN))

            new_data <- new_data %>%
                filter(!.norm_name(PREFERRED_NAME) %in% already_seen_name,
                       !(.norm_cas(CASRN) %in% already_seen_cas & nzchar(.norm_cas(CASRN))))

            if (nrow(new_data) == 0) return(invisible(NULL))

            googlesheets4::sheet_append(ss = sheet_id, data = new_data)
        }, error = function(e) {
            warning("Google Sheets write failed — compound not logged: ", conditionMessage(e))
        })
    }

    # ── pubchem_lookup ────────────────────────────────────────────────────────
    # Queries the PubChem REST API (via the webchem package) for CAS Registry
    # Numbers for compound names that could not be resolved by Known_CAS.
    #
    # For each name the function:
    #   1. Calls webchem::get_cid() to search PubChem by compound name and
    #      retrieve the best-matching PubChem Compound ID (CID).
    #   2. Calls webchem::pc_synonyms() to fetch all synonyms registered for
    #      that CID in PubChem. PubChem stores CAS Registry Numbers as synonyms
    #      in the canonical format: digits-digits-digit (e.g. "107-13-1").
    #   3. Extracts the first synonym that matches the CASRN regex pattern.
    #
    # Design notes:
    #   - No API key is required; PubChem's PUG REST endpoint is openly
    #     accessible.
    #   - The function wraps each compound query in tryCatch so a network
    #     failure or missing entry for one compound does not abort the loop.
    #   - 'match = "first"' in get_cid() retrieves only the highest-confidence
    #     PubChem hit, minimising false positives.
    #   - verbose = FALSE suppresses per-compound progress messages.
    #
    # Returns a data.table with columns:
    #   source_name  — the original compound name as supplied by the user.
    #   matched_name — same as source_name (PubChem was queried by exact name).
    #   CASRN        — the CAS Registry Number extracted from PubChem synonyms.
    #   source       — always "PubChem" (used to label rows in the review table).
    #
    # Returns an empty (0-row) data.table with the same column schema if no
    # names are resolved (preserves rbindlist compatibility).
    pubchem_lookup <- function(compound_names) {
        cas_pattern <- "^\\d{2,7}-\\d{2}-\\d$"   # canonical CASRN regex
        results <- list()
        for (name in compound_names) {
            tryCatch({
                # Step 1: name → PubChem CID
                cid_res <- webchem::get_cid(name, from = "name",
                                            domain = "compound",
                                            match  = "first",
                                            verbose = FALSE)
                if (is.null(cid_res) || all(is.na(cid_res$cid))) next
                cid <- cid_res$cid[!is.na(cid_res$cid)][1]

                # Step 2: CID → synonym list
                syns <- webchem::pc_synonyms(cid, from = "cid", verbose = FALSE)
                if (is.null(syns) || is.null(syns[[as.character(cid)]])) next
                syn_vec <- syns[[as.character(cid)]]

                # Step 3: extract first CASRN-pattern synonym
                cas_hits <- grep(cas_pattern, syn_vec, value = TRUE)
                if (length(cas_hits) == 0) next

                results[[length(results) + 1]] <- data.table(
                    source_name  = name,
                    matched_name = name,
                    CASRN        = cas_hits[1],
                    source       = "PubChem"
                )
            }, error = function(e) NULL)  # silently skip on network/parse errors
        }
        if (length(results) > 0) return(rbindlist(results))
        # Return empty table with correct schema for safe rbindlist() downstream
        data.table(source_name  = character(),
                   matched_name = character(),
                   CASRN        = character(),
                   source       = character())
    }

    # ── run_casrn_layers2to4 ──────────────────────────────────────────────────
    # Runs layer 2 (PubChem) of the CASRN pipeline on `unfound` (compounds not
    # matched in Layer 1 / Known_CAS). Builds the review table and updates
    # v$summary_log. Closes any open modal before starting.
    # Accesses v, input, session via closure.
    run_casrn_layers2to4 <- function(unfound) {
        removeModal()

        # ── Cap: bound the PubChem loop regardless of how it was reached ────
        # A large `unfound` count (e.g. from a file uploaded with the wrong
        # data-orientation setting) would otherwise trigger an unbounded
        # serial network loop in pubchem_lookup() below, freezing the app for
        # hours. Anything beyond the cap is simply skipped (not analysed) —
        # the user is notified clearly and the rest of the pipeline proceeds
        # normally with the capped subset.
        if (length(unfound) > PUBCHEM_MAX_AUTO) {
            n_skipped <- length(unfound) - PUBCHEM_MAX_AUTO
            unfound   <- unfound[seq_len(PUBCHEM_MAX_AUTO)]
            v$summary_log <- c(v$summary_log,
                paste0("Note: ", n_skipped, " unresolved compound name(s) exceeded the automatic ",
                       "lookup limit (", PUBCHEM_MAX_AUTO, " per upload) and were skipped — not ",
                       "matched or included in the toxicity calculation. If this count looks ",
                       "unexpectedly large, check that the data-layout radio button is set correctly."))
            showNotification(
                paste0("⚠ ", n_skipped, " compound(s) exceeded the automatic lookup limit (",
                       PUBCHEM_MAX_AUTO, ") and were skipped. Check your data-layout setting if this ",
                       "seems too high."),
                type = "warning", duration = 15)
        }

        withProgress(message = "Searching for CASRNs (layer 2)", value = 0, {
        tryCatch({

            # ── Layer 2: PubChem via webchem ─────────────────────────────────
            pubchem_rows <- data.table()
            if (length(unfound) > 0) {
                if (!isTRUE(input$use_pubchem)) {
                    v$summary_log <- c(v$summary_log, "Layer 2 (PubChem): skipped (web search is off).")
                } else {
                    setProgress(0.40, detail = paste("Layer 2: PubChem query (",
                                                     length(unfound), "compounds)..."))
                    v$summary_log <- c(v$summary_log,
                                       paste("Layer 2 (PubChem): querying",
                                             length(unfound), "compounds (may take a moment)..."))
                    wc <- pubchem_lookup(unfound)
                    if (nrow(wc) > 0) {
                        pubchem_rows <- data.table(
                            source_name  = wc$source_name,
                            matched_name = wc$matched_name,
                            distance     = NA_real_,
                            CASRN        = wc$CASRN,
                            source       = "PubChem"
                        )
                        unfound <- unfound[!unfound %in% wc$source_name]
                        v$summary_log <- c(v$summary_log,
                                           paste("Layer 2 (PubChem):", nrow(pubchem_rows),
                                                 "matches;", length(unfound), "remaining."))
                    } else {
                        v$summary_log <- c(v$summary_log,
                                           paste("Layer 2 (PubChem): no matches;",
                                                 length(unfound), "remaining."))
                    }
                }
            }

            # ── Build review table ───────────────────────────────────────────
            setProgress(0.90, detail = "Building review table...")

            known_cas_rows <- if (nrow(v$final_search_results) > 0) {
                data.table(
                    source_name  = v$final_search_results$PREFERRED_NAME,
                    matched_name = v$final_search_results$PREFERRED_NAME,
                    distance     = 0,
                    CASRN        = v$final_search_results$CASRN,
                    source       = "Known_CAS"
                )
            } else { data.table() }

            manual_rows <- if (length(unfound) > 0) {
                data.table(
                    source_name  = unfound,
                    matched_name = NA_character_,
                    distance     = NA_real_,
                    CASRN        = NA_character_,
                    source       = "Manual"
                )
            } else { data.table() }

            if (length(unfound) > 0)
                v$summary_log <- c(v$summary_log,
                                   paste(length(unfound),
                                         "compound(s) need manual CASRN entry."))

            review_rows <- rbindlist(
                list(manual_rows, pubchem_rows, known_cas_rows),
                use.names = TRUE, fill = TRUE
            )

            v$manual_to_fill <- data.table(PREFERRED_NAME = character())

            if (nrow(review_rows) > 0) {
                v$fuzzy_to_review <- review_rows
                n_need_action <- nrow(manual_rows)
                v$summary_log <- c(v$summary_log,
                                   paste("Done. Review table:", nrow(review_rows),
                                         "rows total;", n_need_action,
                                         "need attention (Manual)."),
                                   if (n_need_action == 0)
                                       ">> Ready! Check the table, then click 'Submit selected lines and calculate toxicity'."
                                   else
                                       ">> Review the table, then click 'Submit selected lines and calculate toxicity'.")
            } else {
                v$fuzzy_to_review <- NULL
                v$summary_log <- c(v$summary_log,
                                   "Done. All compounds auto-confirmed.",
                                   ">> Ready! Click 'Calculate toxicity' to proceed.")
            }

            setProgress(1.0, detail = "Complete.")
            log_event("INFO", "casrn_match",
                      paste0(nrow(v$final_search_results), " matched, ",
                             length(unfound), " unresolved"),
                      session_id  = .session_id,
                      file_name   = if (!is.null(input$user_file)) input$user_file$name else NA_character_,
                      n_compounds = length(v$p_vector))

            n_action <- nrow(manual_rows)
            if (n_action == 0) {
                showNotification("Matching complete \u2014 continue in step 2",
                                 type = "message", duration = 6)
            } else {
                showNotification(
                    paste0("Matching complete \u2014 ", n_action, " compound(s) need review"),
                    type = "warning", duration = 6)
            }

        }, error = function(e) {
            v$summary_log <- c(v$summary_log,
                               paste("ERROR:", e$message),
                               "See the matching log in step 2 for details.")
            showNotification(paste("Error:", e$message), type = "error", duration = 10)
            log_event("ERROR", "casrn_match", e$message,
                      session_id = .session_id,
                      file_name  = if (!is.null(input$user_file)) input$user_file$name else NA_character_)
        })
        }) # end withProgress
    }

    # ── Contribution plots (one per taxonomic group) ──────────────────────────
    # Horizontal stacked bars: the top-N samples by RQtg (sum of TUs) for a
    # taxon (N = 5, 10 or all), each bar split into the TU contribution of that
    # taxon's 5 most toxic compounds (ranked by summed TU across the samples
    # shown) plus a grey "Other" segment for all remaining compounds. Colours
    # are assigned once across all three taxa so a compound keeps the same
    # colour in every panel. Samples are keyed by row, not by name, so two
    # input columns with the same label are never merged into one bar.
    # Styling follows the app theme (www/taxotox.css): navy text, soft grid,
    # and a per-taxon accent colour taken from the logo for the title.
    .PLOT_TOP_COMPOUNDS <- 5
    .PLOT_OTHER         <- "Other"
    .PLOT_PALETTE <- c("#2E7BD6", "#E8663A", "#1BAA7E", "#F0A202", "#4B3FA6",
                       "#E04B4B", "#8B5A2B", "#17A2A8", "#7B4FA0", "#7EC636",
                       "#FF9A4D", "#5A7A99", "#C8164B", "#B8860B", "#2F4F4F")
    .PLOT_TAXA <- list(   # display label + accent colour (logo: plant, shrimp, fish)
        algae      = list(label = "Algae",       colour = "#2E9E4F", sheet = "Algae toxicity"),
        crustacean = list(label = "Crustaceans", colour = "#D93B30", sheet = "Crustacean toxicity"),
        fish       = list(label = "Fish",        colour = "#4A6E96", sheet = "Fish toxicity")
    )
    .PLOT_NAVY  <- "#0B2A5B"
    .PLOT_SOFT  <- "#5B6F86"
    .PLOT_THRESHOLDS <- data.frame(   # same colours as the risk table in the app
        x   = c(0.1, 1.0),
        lab = c("Chronic effect (0.1)", "Acute effect (1.0)"),
        col = c("#E07B00", "#C62828"),
        stringsAsFactors = FALSE
    )

    # "5" / "10" / "all" (radio button value) -> number of samples (Inf = all)
    .plot_n <- function(x) if (identical(x, "all")) Inf else as.integer(x %||% 10)

    # tox_df: a "<Taxon> toxicity" table from v$tox_results
    # (columns Sample, PTI, one numeric TU column per compound).
    .contribution_data <- function(tox_df, n_samples) {
        if (is.null(tox_df) || nrow(tox_df) == 0) return(NULL)
        top <- as.data.frame(tox_df) %>%
            mutate(.row = row_number()) %>%
            filter(!is.na(PTI), PTI > 0) %>%
            arrange(desc(PTI))
        if (is.finite(n_samples)) top <- slice_head(top, n = n_samples)
        if (nrow(top) == 0) return(NULL)
        long <- top %>%
            select(-PTI) %>%
            pivot_longer(cols = -c(Sample, .row), names_to = "Compound", values_to = "TU") %>%
            filter(!is.na(TU), TU > 0)
        top_cmp <- long %>%
            group_by(Compound) %>%
            summarise(total = sum(TU), .groups = "drop") %>%
            arrange(desc(total)) %>%
            slice_head(n = .PLOT_TOP_COMPOUNDS) %>%
            pull(Compound)
        long <- long %>%
            mutate(Compound = if_else(Compound %in% top_cmp, Compound, .PLOT_OTHER)) %>%
            group_by(.row, Compound) %>%
            summarise(TU = sum(TU), .groups = "drop")
        list(top = top, long = long, top_cmp = top_cmp,
             n_total = sum(!is.na(tox_df$PTI) & tox_df$PTI > 0))
    }

    .plot_theme <- function(accent) {
        theme_minimal(base_size = 13, base_family = "sans") +
            theme(text               = element_text(colour = .PLOT_NAVY),
                  axis.text          = element_text(colour = .PLOT_SOFT),
                  axis.title         = element_text(colour = .PLOT_SOFT, size = 12),
                  axis.title.y       = element_text(margin = margin(r = 8)),
                  panel.grid.major.y = element_blank(),
                  panel.grid.minor   = element_blank(),
                  panel.grid.major.x = element_line(colour = "#E3ECF5", linewidth = 0.5),
                  axis.line.x        = element_line(colour = "#C9D8E6"),
                  plot.title         = element_text(colour = accent, face = "bold", size = 17),
                  plot.subtitle      = element_text(colour = .PLOT_SOFT, size = 11,
                                                    margin = margin(b = 10)),
                  plot.title.position = "plot",
                  legend.text        = element_text(colour = .PLOT_NAVY, size = 11),
                  legend.key.size    = unit(0.95, "lines"),
                  legend.spacing.y   = unit(10, "pt"),
                  plot.background    = element_rect(fill = "white", colour = NA),
                  plot.margin        = margin(10, 14, 10, 10))
    }

    make_contribution_plot <- function(d, taxon, colours) {
        if (is.null(d))
            return(ggplot() + theme_void() + .plot_theme(taxon$colour) +
                       labs(title = taxon$label, subtitle = "No toxicity data available for this group"))
        max_val <- max(d$top$PTI)
        # Always show the chronic line; extend to the acute line only when the
        # data come reasonably close to it, so low-toxicity panels stay readable.
        x_max <- max(max_val * 1.05, 0.11)
        if (max_val >= 0.5) x_max <- max(x_max, 1.05)
        thr <- .PLOT_THRESHOLDS[.PLOT_THRESHOLDS$x <= x_max, ]

        cmp_levels <- c(d$top_cmp, if (.PLOT_OTHER %in% d$long$Compound) .PLOT_OTHER)
        long <- d$long %>%
            mutate(Compound = factor(Compound, levels = cmp_levels),
                   .row     = factor(.row, levels = rev(d$top$.row)))
        y_labels <- setNames(d$top$Sample, d$top$.row)
        n_shown  <- nrow(d$top)
        subtitle <- if (n_shown >= d$n_total)
            sprintf("All %d samples, ranked by RQtg", n_shown)
        else
            sprintf("Top %d of %d samples, ranked by RQtg", n_shown, d$n_total)

        ggplot(long, aes(x = TU, y = .row, fill = Compound)) +
            geom_col(width = if (n_shown > 25) 0.8 else 0.68,
                     colour = "white", linewidth = 0.25) +
            geom_vline(data = thr, aes(xintercept = x, colour = lab),
                       linetype = "dashed", linewidth = 0.7, key_glyph = "path") +
            scale_fill_manual(values = colours[cmp_levels], name = NULL,
                              guide = guide_legend(order = 1)) +
            scale_colour_manual(values = setNames(thr$col, thr$lab),
                                breaks = thr$lab, name = NULL,
                                guide  = guide_legend(order = 2,
                                                      override.aes = list(linetype = "dashed"))) +
            scale_y_discrete(labels = y_labels) +
            scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0, 0.02))) +
            labs(title = taxon$label, subtitle = subtitle, x = "RQtg", y = NULL) +
            .plot_theme(taxon$colour)
    }

    # Builds all three panels with one shared compound -> colour mapping.
    make_contribution_plots <- function(tox_results, n_samples) {
        data <- lapply(.PLOT_TAXA, function(t)
            .contribution_data(tox_results[[t$sheet]], n_samples))
        all_cmp <- unique(unlist(lapply(data, function(d) d$top_cmp)))
        colours <- setNames(rep_len(.PLOT_PALETTE, length(all_cmp)), all_cmp)
        colours[.PLOT_OTHER] <- "#CBD3DC"
        mapply(make_contribution_plot, data, .PLOT_TAXA,
               MoreArgs = list(colours = colours), SIMPLIFY = FALSE)
    }

    # Adds a "Plots" sheet with the three contribution charts, using the
    # sample count currently selected in the Toxicity Plots tab.
    .add_plots_sheet <- function(wb, tox_results, n_samples) {
        plots <- make_contribution_plots(tox_results, n_samples)
        addWorksheet(wb, "Plots", gridLines = FALSE)
        what <- if (is.finite(n_samples)) sprintf("top %d samples per taxonomic group", n_samples)
                else "all samples per taxonomic group"
        writeData(wb, "Plots", paste0("Most toxic samples, by contribution of the top 5 compounds (",
                                      what, ", as selected in the app)"), startRow = 1)
        addStyle(wb, "Plots", createStyle(fontSize = 14, textDecoration = "bold",
                                          fontColour = "#0B2A5B"), rows = 1, cols = 1)
        writeData(wb, "Plots", paste0("Dashed lines: chronic effect (RQtg 0.1) and acute effect (RQtg 1.0). ",
                                      "Values are in the Algae / Crustacean / Fish toxicity sheets."),
                  startRow = 2)
        width_in <- 9.5
        row <- 4
        for (p in plots) {
            h_in <- .contrib_panel_height(p) / 96
            f <- tempfile(fileext = ".png")   # kept until saveWorkbook() copies it
            ggsave(f, p, width = width_in, height = h_in, dpi = 150, bg = "white")
            insertImage(wb, "Plots", f, startRow = row, startCol = 1,
                        width = width_in, height = h_in, units = "in", dpi = 150)
            row <- row + ceiling(h_in / 0.208) + 2   # default row height = 15 pt
        }
    }

    # Pixel height for one panel: room for title/axis plus a row per bar
    # (rows get a little thinner once there are many samples).
    .contrib_panel_height <- function(p) {
        n <- if (is.null(p$data) || !nrow(p$data)) 0 else length(unique(p$data$.row))
        if (n == 0) return(140)
        130 + n * (if (n > 25) 22 else 34)
    }

    # =========================================================================
    # EVENT: File upload
    # =========================================================================
    # Triggered when the user selects a file. Performs:
    #   1. File parsing and optional matrix transposition (layout B → layout A).
    #   2. Two-layer CASRN resolution pipeline:
    #        Layer 1 — exact match in Known_CAS (auto-confirmed, no review).
    #        Layer 2 — PubChem live API query via webchem (pre-checked).
    #   3. Scrolls to the step 2 card,
    #      or directly to 'Manual Entry' if no matches were found at all.
    observeEvent(input$user_file, {
        v$summary_log <- c(paste0("File selected: ", input$user_file$name,
                                  " — searching for CASRNs..."))
        # A new file starts a new analysis: clear the previous results so
        # steps 2-3 don't show results that belong to the old file.
        v$tox_results <- NULL; v$hc5_results <- NULL; v$benchmark_results <- NULL
        v$ia_results  <- NULL; v$cama_results <- NULL; v$nowell_results <- NULL
        v$manual_additions <- v$manual_additions[0]
        v$fuzzy_to_review  <- NULL; v$manual_to_fill <- NULL
        # Bring step 2 into view so the user sees the matching as it runs
        .scroll_to("card-match")

        withProgress(message = "Searching for CASRNs", value = 0, {

        tryCatch({
            # ── Load & normalise ─────────────────────────────────────────────
            setProgress(0.05, detail = "Loading file...")
            v$user_data <- load_user_file(input$user_file$datapath)

            setProgress(0.10, detail = "Normalising layout...")
            if (input$data_orientation == "row") {
                station_names  <- as.character(v$user_data[[1]])
                compound_names <- names(v$user_data)[-1]
                transposed     <- as.data.table(t(v$user_data[, -1, with = FALSE]))
                names(transposed) <- station_names
                v$user_data <- cbind(data.table(PREFERRED_NAME = compound_names), transposed)
            } else {
                names(v$user_data)[1] <- "PREFERRED_NAME"
            }

            v$p_vector <- v$user_data[[1]]
            v$summary_log <- c(v$summary_log,
                               paste("Loaded", length(v$p_vector), "compounds from file."))
            log_event("INFO", "file_upload",
                      paste0(input$user_file$name, " — ", length(v$p_vector),
                             " compounds, ", ncol(v$user_data) - 1, " samples"),
                      session_id  = .session_id,
                      file_name   = input$user_file$name,
                      n_compounds = length(v$p_vector),
                      n_samples   = ncol(v$user_data) - 1L)

            # ── Unit plausibility check ──────────────────────────────────────
            numeric_vals <- unlist(v$user_data[, -1, with = FALSE])
            numeric_vals <- suppressWarnings(as.numeric(numeric_vals))
            numeric_vals <- numeric_vals[!is.na(numeric_vals) & is.finite(numeric_vals)]
            if (length(numeric_vals) > 0) {
                med_val <- median(numeric_vals)
                if (med_val > 1e6) {
                    showNotification(
                        paste0("Warning: median concentration is ", signif(med_val, 3),
                               " ng/L \u2014 this is unusually high. ",
                               "Check that units are ng/L, not \u00b5g/L or mg/L."),
                        type = "warning", duration = 15
                    )
                } else if (med_val > 0 && med_val < 0.001) {
                    showNotification(
                        paste0("Warning: median concentration is ", signif(med_val, 3),
                               " ng/L \u2014 this is unusually low. ",
                               "Check that units are ng/L, not pg/L."),
                        type = "warning", duration = 15
                    )
                }
            }

            # ── Layer 1: Known_CAS exact ─────────────────────────────────────
            setProgress(0.20, detail = paste("Layer 1: Known_CAS lookup (",
                                             length(v$p_vector), "compounds)..."))
            internal_list  <- Known_CAS[Known_CAS$PREFERRED_NAME %in% v$p_vector, ]
            # Deduplicate: Known_CAS may have multiple CASRNs per name; keep first.
            internal_list  <- unique(internal_list, by = "PREFERRED_NAME")
            p_vector_found <- internal_list$PREFERRED_NAME
            unfound        <- v$p_vector[!v$p_vector %in% p_vector_found]
            v$pending_unfound      <- unfound   # persisted so the modal buttons can use it
            v$final_search_results <- internal_list[, .(PREFERRED_NAME, CASRN)]
            v$summary_log <- c(v$summary_log,
                               paste("Layer 1 (Known_CAS):", length(p_vector_found),
                                     "exact matches;", length(unfound), "remaining."))

            # ── Orientation / structure check ────────────────────────────────
            # If >50 % of compound names were not found in Known_CAS, ask the
            # user to confirm the file is structured correctly before proceeding.
            pct_unfound <- length(unfound) / max(length(v$p_vector), 1)
            if (pct_unfound > 0.50) {
                v$pending_unfound <- unfound
                pct_label <- paste0(round(pct_unfound * 100), "%")
                showModal(modalDialog(
                    title = "\u26a0\ufe0f Low compound name recognition",
                    p(strong(paste0(length(unfound), " of ", length(v$p_vector),
                                   " (", pct_label, ") compound names were not recognised",
                                   " in the internal database."))),
                    p("Please confirm the file is structured correctly:"),
                    tags$ul(
                        tags$li("The ", strong("first column"), " should contain ",
                                strong("compound / pollutant names")),
                        tags$li("Remaining columns should each be a ",
                                strong("sample or station")),
                        tags$li("All concentration values should be in ", strong("ng/L"))
                    ),
                    p("If the layout is transposed (stations in first column), click ",
                      strong("'Transpose & Retry'")),
                    footer = tagList(
                        actionButton("orientation_transpose_btn",
                                     "Transpose & Retry", class = "btn-warning"),
                        actionButton("orientation_continue_btn",
                                     "Continue Anyway",   class = "btn-outline-secondary")
                    ),
                    easyClose = FALSE
                ))
                setProgress(1.0)   # close the progress bar
                return()
            }

        }, error = function(e) {
            v$summary_log <- c(v$summary_log,
                               paste("ERROR:", e$message),
                               "See the matching log in step 2 for details.")
            showNotification(paste("Error:", e$message), type = "error", duration = 10)
            log_event("ERROR", "file_upload", e$message,
                      session_id = .session_id,
                      file_name  = input$user_file$name)
        })

        }) # end withProgress

        # Continue to layers 2–4, or auto-start if all compounds were found in Known_CAS
        if (length(v$pending_unfound) == 0) {
            v$summary_log <- c(v$summary_log,
                               "All compounds found in Known_CAS — starting calculation automatically.")
            shinyjs::enable("start_toxicity_calc")
            shinyjs::click("start_toxicity_calc")
        } else {
            run_casrn_layers2to4(v$pending_unfound)
        }
    })


    # ── Orientation modal: Transpose & Retry ─────────────────────────────────
    observeEvent(input$orientation_transpose_btn, {
        req(v$user_data)
        # Transpose: swap rows ↔ columns (compound names become header, stations become first col)
        station_names  <- as.character(v$user_data[[1]])
        compound_names <- names(v$user_data)[-1]
        transposed     <- as.data.table(t(v$user_data[, -1, with = FALSE]))
        names(transposed) <- station_names
        v$user_data <- cbind(data.table(PREFERRED_NAME = compound_names), transposed)
        v$p_vector  <- v$user_data[[1]]

        # Re-run Layer 1 on the transposed data
        internal_list  <- Known_CAS[Known_CAS$PREFERRED_NAME %in% v$p_vector, ]
        internal_list  <- unique(internal_list, by = "PREFERRED_NAME")
        p_vector_found <- internal_list$PREFERRED_NAME
        unfound        <- v$p_vector[!v$p_vector %in% p_vector_found]
        v$final_search_results <- internal_list[, .(PREFERRED_NAME, CASRN)]
        v$summary_log <- c(v$summary_log,
                           "Transposed data. Re-running CASRN search...",
                           paste("Layer 1 (Known_CAS):", length(p_vector_found),
                                 "exact matches;", length(unfound), "remaining."))
        run_casrn_layers2to4(unfound)
    })

    # ── Orientation modal: Continue Anyway ───────────────────────────────────
    observeEvent(input$orientation_continue_btn, {
        req(v$pending_unfound)
        v$summary_log <- c(v$summary_log, "Continuing with original orientation...")
        run_casrn_layers2to4(v$pending_unfound)
    })


    # ── Step 2: matching log ────────────────────────────────────────
    output$cas_search_summary <- renderPrint({ cat(v$summary_log, sep = "\n") })
    # Lives in a collapsed <details>; keep it updating while closed.
    outputOptions(output, "cas_search_summary", suspendWhenHidden = FALSE)

    # ── Duplicate CASRN warning ───────────────────────────────────────────────
    # If two input compound names resolved to the same CASRN, their TUs will be
    # summed independently — effectively double-counting. Warn the user.
    output$duplicate_casrn_warning <- renderUI({
        req(nrow(v$final_search_results) > 0)
        dupes <- v$final_search_results %>%
            as.data.frame() %>%
            mutate(cas_nodash = gsub("-", "", CASRN)) %>%
            group_by(cas_nodash) %>%
            filter(n() > 1, nzchar(cas_nodash)) %>%
            arrange(cas_nodash)
        if (nrow(dupes) == 0) return(NULL)
        rows <- dupes %>%
            group_by(cas_nodash) %>%
            summarise(names = paste(PREFERRED_NAME, collapse = " / "),
                      casrn = first(CASRN), .groups = "drop")
        items <- lapply(seq_len(nrow(rows)), function(i)
            tags$li(sprintf('"%s" — both map to CASRN %s. Concentrations will be counted separately.',
                            rows$names[i], rows$casrn[i]))
        )
        tags$div(
            style = "background:#fff3cd; border:1px solid #ffc107; border-radius:4px; padding:8px 12px; margin-bottom:10px;",
            tags$strong("\u26a0 Duplicate CASRNs detected:"),
            tags$ul(style = "margin:6px 0 0 0;", items),
            tags$p(style = "margin:6px 0 0 0; font-size:0.88em;",
                   "If these are synonyms for the same compound, remove one from your input file before calculating.")
        )
    })

    # ── Step 2: unified compound review table ────────────────────
    # Renders ALL compounds in a single DataTable, ordered so the ones needing
    # the most user attention appear first:
    #
    #   Row section  | Source    | Accept col       | CASRN col
    #   -------------|-----------|------------------|------------------
    #   1 (top)      | Manual    | checkbox (off)   | editable textInput
    #   2            | PubChem   | checkbox (on)    | static text
    #   3 (bottom)   | Known_CAS | "✓ Auto"         | static text
    #
    # The Accept column is rendered narrow (≈50 px).
    # Shiny input bindings are re-attached after every DataTables redraw so
    # that checkboxes and text inputs inside the table remain reactive.
    output$fuzzy_match_table <- renderDT({
        req(v$fuzzy_to_review)
        df <- as.data.frame(v$fuzzy_to_review)

        # ── Sort: Manual → PubChem → Known_CAS ───────────────────────────────
        df$source_order <- dplyr::case_when(
            df$source == "Manual"    ~ 1L,
            df$source == "PubChem"   ~ 2L,
            df$source == "Known_CAS" ~ 3L,
            TRUE                     ~ 4L
        )
        df <- df[order(df$source_order, df$distance, na.last = TRUE), ]
        # Show only rows that need the user. Known_CAS rows sort last, so
        # dropping them keeps row i aligned with the indices .apply_review()
        # reads (fuzzy_cb_i / casrn_input_i).
        df <- df[df$source != "Known_CAS", , drop = FALSE]

        # ── Match % display (character; "—" for Manual, "✓" for Known_CAS) ───
        df$match_disp <- dplyr::case_when(
            df$source == "Manual"                          ~ "\u2014",
            df$source == "Known_CAS"                       ~ "\u2713",
            is.na(df$distance) | df$distance == 0          ~ "100%",
            TRUE ~ paste0(round((1 - df$distance) * 100, 1), "%")
        )

        # ── Accept column ─────────────────────────────────────────────────────
        # Known_CAS: show a static "✓ Auto" label (already confirmed, no action).
        # PubChem: checkbox pre-checked.
        # Manual: checkbox unchecked.
        accept_col <- sapply(seq_len(nrow(df)), function(i) {
            src <- df$source[i]
            if (src == "Known_CAS") {
                "<span style='color:#2a7a2a; font-weight:bold;'>\u2713 Auto</span>"
            } else {
                pre <- src == "PubChem"
                as.character(checkboxInput(paste0("fuzzy_cb_", i), label = NULL, value = pre))
            }
        })

        # ── CASRN column ──────────────────────────────────────────────────────
        # Manual: editable textInput. All others: static text.
        casrn_col <- sapply(seq_len(nrow(df)), function(i) {
            src <- df$source[i]
            if (src == "Manual") {
                val <- if (is.na(df$CASRN[i])) "" else df$CASRN[i]
                as.character(
                    textInput(paste0("casrn_input_", i), label = NULL,
                              value = val, placeholder = "e.g. 107-13-1",
                              width = "150px")
                )
            } else {
                if (is.na(df$CASRN[i])) "\u2014" else df$CASRN[i]
            }
        })

        display_df <- data.frame(
            "\u2713"    = accept_col,
            "Compound"  = df$source_name,
            "Suggested" = ifelse(is.na(df$matched_name), "\u2014", df$matched_name),
            "Match %"   = df$match_disp,
            "CASRN"     = casrn_col,
            "Source"    = df$source,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        datatable(display_df, escape = FALSE, selection = "none", rownames = FALSE,
                  options = list(
                      pageLength = 25,
                      autoWidth = FALSE,
                      # short review lists don't need search / paging controls
                      dom = if (nrow(display_df) <= 25) "t" else "lftip",
                      columnDefs = list(
                          list(width = "45px",  targets = 0),    # Accept — narrow
                          list(width = "160px", targets = 4)     # CASRN — room for input
                      ),
                      preDrawCallback = JS("function() { Shiny.unbindAll(this.api().table().node()); }"),
                      drawCallback    = JS("function() { Shiny.bindAll(this.api().table().node()); }")
                  ))
    }, server = FALSE)

    # =========================================================================
    # HELPER: apply the review table (called by the calculate button)
    # =========================================================================
    # Reads checkbox states, separates accepted from rejected candidates, adds
    # accepted pairs to final_search_results and temp_CAS, and moves rejected
    # names to the manual-entry queue. Runs as the first part of
    # "Submit selected lines and calculate toxicity", so submitting and
    # calculating is a single click.
    .apply_review <- function() {
        if (is.null(v$fuzzy_to_review) || nrow(v$fuzzy_to_review) == 0) return(invisible(NULL))

        # Apply the same sort order as the renderer so that checkbox/input
        # indices match the rows the user sees in the table.
        df <- as.data.frame(v$fuzzy_to_review)
        df$source_order <- dplyr::case_when(
            df$source == "Manual"    ~ 1L,
            df$source == "PubChem"   ~ 2L,
            df$source == "Known_CAS" ~ 3L,
            TRUE                     ~ 4L)
        df <- df[order(df$source_order,
                       ifelse(is.na(df$distance), Inf, df$distance)), ]

        confirmed  <- data.table()
        unresolved <- character()

        for (i in seq_len(nrow(df))) {
            src <- df$source[i]

            # Known_CAS rows are already auto-confirmed — skip them here.
            if (src == "Known_CAS") next

            checked <- isTRUE(input[[paste0("fuzzy_cb_", i)]])

            if (src == "Manual") {
                # CASRN comes from the editable text input.
                raw_val  <- input[[paste0("casrn_input_", i)]]
                casrn_val <- .canon_casrn(if (is.null(raw_val)) "" else raw_val)
                if (checked && nchar(casrn_val) > 0) {
                    confirmed <- rbindlist(list(confirmed,
                        data.table(PREFERRED_NAME = df$source_name[i],
                                   CASRN          = casrn_val,
                                   source         = "Manual")),
                        fill = TRUE)
                } else {
                    unresolved <- c(unresolved, df$source_name[i])
                }
            } else {
                # PubChem: CASRN is pre-filled in the data.
                casrn_val <- if (is.na(df$CASRN[i])) "" else df$CASRN[i]
                if (checked && nchar(casrn_val) > 0) {
                    confirmed <- rbindlist(list(confirmed,
                        data.table(PREFERRED_NAME = df$source_name[i],
                                   CASRN          = casrn_val,
                                   source         = "API")),
                        fill = TRUE)
                } else {
                    unresolved <- c(unresolved, df$source_name[i])
                }
            }
        }

        if (nrow(confirmed) > 0) {
            v$final_search_results <- rbindlist(
                list(v$final_search_results, confirmed),
                use.names = TRUE, fill = TRUE)
            append_to_temp_cas(confirmed)
            v$summary_log <- c(v$summary_log,
                paste("User confirmed", nrow(confirmed), "match(es)."))
        } else {
            v$summary_log <- c(v$summary_log, "No matches were confirmed.")
        }

        if (length(unresolved) > 0) {
            v$manual_to_fill <- rbind(v$manual_to_fill,
                                      data.table(PREFERRED_NAME = unresolved))
            v$summary_log <- c(v$summary_log,
                paste(length(unresolved), "compound(s) moved to manual entry."))
        }

        v$fuzzy_to_review <- NULL  # clear table so it disappears from the UI
        # Unresolved names now show in the manual-entry form in step 2; the
        # user can add their CASRNs and click "Recalculate toxicity".
    }

    # =========================================================================
    # EVENT: User adds a CASRN manually
    # =========================================================================
    # Adds the entered PREFERRED_NAME / CASRN pair to final_search_results,
    # logs it for display, writes it to temp_CAS, and removes the compound from
    # the manual-entry queue.
    observeEvent(input$add_manual_casrn, {
        req(input$manual_name, input$manual_casrn)
        name  <- trimws(input$manual_name)
        casrn <- .canon_casrn(input$manual_casrn)
        if (name != "" && casrn != "") {
            new_entry              <- data.table(PREFERRED_NAME = name, CASRN = casrn, source = "Manual")
            v$final_search_results <- rbindlist(list(v$final_search_results, new_entry), fill = TRUE)
            v$manual_additions     <- rbindlist(list(v$manual_additions,     new_entry), fill = TRUE)
            append_to_temp_cas(new_entry)
            v$manual_to_fill <- v$manual_to_fill[PREFERRED_NAME != name]
            v$summary_log    <- c(v$summary_log, paste("Manually added CASRN for", name))
            updateTextInput(session, "manual_casrn", value = "")
        }
    })

    output$manual_added_list <- renderDT({ v$manual_additions })

    # =========================================================================
    # EVENT: Calculate Toxicity
    # =========================================================================
    # Core computation. For each taxonomic group (algae, crustacean, fish):
    #   1. Filter the ECOTOX dataset to the matched compounds and group.
    #   2. Compute the median chronic effect concentration across all ECOTOX
    #      records for each compound (median_conc, ng/L).
    #   3. Join with user concentrations and divide each measured value by
    #      median_conc to obtain per-compound Toxic Units (TU).
    #   4. Sum TUs across compounds per station and multiply by 100 to obtain
    #      the Pollution Toxicity Index (PTI).
    observeEvent(input$start_toxicity_calc, {
        # Submit the review table first (ticked PubChem/Manual rows).
        .apply_review()
        if (nrow(v$final_search_results) == 0) {
            showNotification("No compound has a CASRN yet — tick or enter at least one in the table.",
                             type = "warning", duration = 8)
            return()
        }
        v$summary_log <- c(v$summary_log, "Starting toxicity calculations...")

        withProgress(message = "Calculating toxicity", value = 0, {
        tryCatch({
            # ── Build the matched compound lookup table ───────────────────────
            setProgress(0.05, detail = "Building compound lookup table...")
            # Filter only on the columns we need. final_search_results also
            # carries a `source` column that is NA for Known_CAS rows once a
            # manual/PubChem row is appended (rbindlist fill = TRUE), so a
            # whole-row na.omit() would silently drop every Known_CAS match.
            p_final <- as.data.table(v$final_search_results) %>%
                filter(!is.na(PREFERRED_NAME), !is.na(CASRN), nzchar(CASRN)) %>%
                distinct(PREFERRED_NAME, .keep_all = TRUE) %>%
                mutate(cas_number = gsub("-", "", CASRN)) %>%
                select(PREFERRED_NAME, cas_number)

            cas_search_list <- as.vector(p_final$cas_number)

            # ── Lookup denominators from reference table ──────────────────────
            # taxotox_reference has one row per (cas_number × ecotox_group).
            # Denominator priority: median_lc50_ng_L (ECOTOX) → predicted_lc50_ng_L (CompTox).
            setProgress(0.10, detail = "Looking up toxicity denominators...")
            ref_matched <- taxotox_reference %>%
                filter(cas_number %in% cas_search_list) %>%
                mutate(
                    median_conc  = dplyr::coalesce(median_lc50_ng_L, predicted_lc50_ng_L),
                    gap_fill     = is.na(median_lc50_ng_L) & !is.na(predicted_lc50_ng_L)
                ) %>%
                filter(!is.na(median_conc)) %>%
                left_join(p_final, by = "cas_number") %>%
                filter(!is.na(PREFERRED_NAME)) %>%
                select(PREFERRED_NAME, cas_number, ecotox_group, median_conc, gap_fill)

            # Names that used CompTox predicted LC50 (any group) — flagged with "~" in tables
            gap_fill_names <- ref_matched %>%
                filter(gap_fill) %>%
                distinct(PREFERRED_NAME) %>%
                pull(PREFERRED_NAME)

            # ── Per-group TU / PTI calculation ───────────────────────────────
            .calc_tox <- function(grp, progress_val, progress_label) {
                setProgress(progress_val, detail = progress_label)
                denom <- ref_matched %>%
                    filter(ecotox_group == grp) %>%
                    select(PREFERRED_NAME, median_conc)
                denom %>%
                    left_join(v$user_data, by = "PREFERRED_NAME") %>%
                    mutate(across(where(is.numeric) & !median_conc, ~ .x / median_conc)) %>%
                    select(-median_conc) %>%
                    pivot_longer(cols = 2:length(.), names_to = "Sample", values_to = "TU") %>%
                    pivot_wider(names_from = PREFERRED_NAME, values_from = TU) %>%
                    mutate(RQtg = rowSums(across(where(is.numeric)), na.rm = TRUE))
            }

            tox_cal_algae      <- .calc_tox("algae",      0.25, "Algae: computing TUs...")
            tox_cal_crustacean <- .calc_tox("crustacean", 0.45, "Crustacean: computing TUs...")
            tox_cal_fish       <- .calc_tox("fish",       0.65, "Fish: computing TUs...")

            # ── Rename RQtg for display and reorder columns ──────────────────
            setProgress(0.82, detail = "Formatting results...")
            format_tox_output <- function(df) {
                df %>% rename("PTI" = RQtg) %>%
                    select(Sample, PTI, everything())
            }

            v$tox_results <- list(
                "Original data"       = v$user_data,
                "Algae toxicity"      = format_tox_output(tox_cal_algae),
                "Crustacean toxicity" = format_tox_output(tox_cal_crustacean),
                "Fish toxicity"       = format_tox_output(tox_cal_fish)
            )


            # ── A-9: HC5-based TU/PTI ────────────────────────────────────────
            # Uses hc5_ssd_ng_L preferentially; falls back to hc5_model_ng_L.
            # Runs only when the HC5 method is selected in the Advanced panel.
            if (input$method_hc5) {
                setProgress(0.86, detail = "HC5: computing TUs...")

                ref_hc5 <- taxotox_reference %>%
                    filter(cas_number %in% cas_search_list) %>%
                    mutate(
                        hc5_denom = dplyr::coalesce(hc5_ssd_ng_L, hc5_model_ng_L),
                        hc5_method_used = dplyr::case_when(
                            !is.na(hc5_ssd_ng_L)   ~ paste0(hc5_method, " (SSD)"),
                            !is.na(hc5_model_ng_L)  ~ paste0(hc5_method, " (Scaled)"),
                            TRUE                    ~ NA_character_
                        ),
                        # msPAF_EC50 (de Zwart & Posthuma, 2005, Environ.
                        # Toxicol. Chem. 24(11):2665-2679, Eq. 6): per-compound
                        # TU uses the median EC50/LC50 as denominator -- the
                        # SAME denominator as the standard CA-PTI computed
                        # above (ref_matched$median_conc) -- NOT hc5_denom.
                        # sigma_ec50 is this compound x taxon's SSD log-normal
                        # spread (fitted, or group-level fallback; see
                        # taxotox_install.R steps 7b/7c).
                        median_conc = dplyr::coalesce(median_lc50_ng_L, predicted_lc50_ng_L)
                    ) %>%
                    filter(!is.na(hc5_denom)) %>%
                    left_join(p_final, by = "cas_number") %>%
                    filter(!is.na(PREFERRED_NAME)) %>%
                    select(PREFERRED_NAME, ecotox_group, hc5_denom, median_conc, sigma_ec50)

                .calc_hc5 <- function(grp) {
                    denom <- ref_hc5 %>%
                        filter(ecotox_group == grp) %>%
                        select(PREFERRED_NAME, hc5_denom, median_conc, sigma_ec50)

                    # ── HC5-based TU/PTI (unchanged) ───────────────────────
                    tu_wide <- denom %>%
                        select(PREFERRED_NAME, hc5_denom) %>%
                        left_join(v$user_data, by = "PREFERRED_NAME") %>%
                        mutate(across(where(is.numeric) & !hc5_denom, ~ .x / hc5_denom)) %>%
                        select(-hc5_denom) %>%
                        pivot_longer(cols = 2:length(.), names_to = "Sample", values_to = "TU") %>%
                        pivot_wider(names_from = PREFERRED_NAME, values_from = TU) %>%
                        mutate(PTI = rowSums(across(where(is.numeric)), na.rm = TRUE)) %>%
                        select(Sample, PTI, everything())

                    # ── msPAF_EC50 (de Zwart & Posthuma, 2005, Environ.
                    # Toxicol. Chem. 24(11):2665-2679) ─────────────────────
                    # Reframes the acute mixture toxic-unit sum as a
                    # probability: the fraction of this taxon's community
                    # predicted to be at/above its own EC50, given the SSD's
                    # spread -- not just whether the toxic-unit sum crosses 1
                    # (HC5-based PTI's criterion, in tu_wide above). Needs the
                    # long-format per-compound intermediate because each
                    # compound's own sigma participates in the mixture's
                    # effective spread, not just its TU.
                    conc_long <- denom %>%
                        select(PREFERRED_NAME, median_conc, sigma_ec50) %>%
                        left_join(v$user_data, by = "PREFERRED_NAME") %>%
                        # Numeric-only sample columns, matching tu_wide's
                        # where(is.numeric) guard above -- keeps both pivots
                        # agreeing on what counts as a "Sample" column.
                        pivot_longer(cols = where(is.numeric) & !any_of(c("median_conc", "sigma_ec50")),
                                     names_to = "Sample", values_to = "C") %>%
                        mutate(TU = if_else(is.na(C) | is.na(median_conc), 0, C / median_conc))

                    mspaf <- conc_long %>%
                        group_by(Sample) %>%
                        summarise(
                            # S = total EC50-based toxic units = the standard
                            # CA-PTI for this taxon (de Zwart & Posthuma, 2005,
                            # Eq. 1-3) -- NOT the HC5-based PTI in tu_wide.
                            S       = sum(TU, na.rm = TRUE),
                            S_known = sum(TU[!is.na(sigma_ec50)], na.rm = TRUE),
                            # Contribution-weighted mean sigma (de Zwart &
                            # Posthuma, 2005, Eq. 4-5; Posthuma & de Zwart,
                            # 2012, Environ. Toxicol. Chem. 31(10):2175-2181):
                            # a compound contributing more toxic units to the
                            # mixture weights the mixture's effective SSD
                            # spread more than a plain unweighted mean would.
                            # Compounds missing sigma_ec50 (should be rare --
                            # taxotox_install.R's coalesce() covers ~100% of
                            # rows with any HC5 denominator) are excluded and
                            # the weights renormalised over S_known.
                            sigma_mix = if (S_known > 0) {
                                sum((TU / S_known) * sigma_ec50, na.rm = TRUE)
                            } else {
                                NA_real_
                            },
                            n_missing_sigma = sum(TU > 0 & is.na(sigma_ec50)),
                            .groups = "drop"
                        ) %>%
                        mutate(
                            # msPAF_EC50 = Phi(log10(S) / sigma_mix) (de Zwart
                            # & Posthuma, 2005, Eq. 6). By construction, when S
                            # corresponds to exactly one compound's own HC5
                            # (or a mixture where every contributing compound
                            # shares one sigma) at HC5-PTI = 1, msPAF_EC50 =
                            # 0.05 -- matching TaxoTox's HC5 = 5th-percentile
                            # definition (see
                            # Docs/TaxoTox_Technical_Methods.md Section 5.5).
                            # NOT the same metric as msPAF-NOEC (chronic SSDs;
                            # Posthuma et al., 2019, Environ. Toxicol. Chem.
                            # 38(4):905-917; Oginah et al., 2025, Global
                            # Change Biol. 31(1):e70305) -- do not compare
                            # against that metric's ~5%-protective threshold
                            # convention.
                            # Uses S_known (not S) so the numerator and sigma_mix
                            # describe the same compound set -- a compound
                            # missing sigma_ec50 is excluded from both the
                            # toxic-unit sum and the spread, rather than moving
                            # S while sigma_mix stays blind to it. Currently a
                            # non-issue (sigma_ec50 coverage ~100%), but keeps
                            # the formula internally consistent if a future
                            # compound is added without one.
                            msPAF_EC50 = dplyr::case_when(
                                S_known <= 0     ~ 0,         # no known-sigma toxic units present
                                is.na(sigma_mix) ~ NA_real_,   # no compound with known sigma contributed
                                TRUE             ~ pnorm(log10(S_known) / sigma_mix)
                            )
                        ) %>%
                        select(Sample, msPAF_EC50, n_missing_sigma)

                    if (any(mspaf$n_missing_sigma > 0)) {
                        v$summary_log <- c(v$summary_log, sprintf(
                            "Note: msPAF_EC50 (%s) excluded %d sample-compound pair(s) missing sigma_ec50 from the sigma_mix weighting.",
                            grp, sum(mspaf$n_missing_sigma)
                        ))
                    }

                    tu_wide %>%
                        left_join(mspaf %>% select(-n_missing_sigma), by = "Sample") %>%
                        select(Sample, PTI, msPAF_EC50, everything())
                }

                v$hc5_results <- list(
                    "HC5 Algae"      = .calc_hc5("algae"),
                    "HC5 Crustacean" = .calc_hc5("crustacean"),
                    "HC5 Fish"       = .calc_hc5("fish")
                )
            } else {
                v$hc5_results <- NULL
            }

            # ── A-10: Benchmark Hazard Index ──────────────────────────────────
            # HQ_i = C_i / benchmark_i;  HI = sum(HQ_i)
            # One sheet per selected framework; no taxonomic grouping.
            if (input$method_benchmark) {
                setProgress(0.88, detail = "Benchmark HI: computing...")

                # Helper: compute one HI sheet given a named benchmark column
                # filtered to a specific ecotox_group (or all groups if grp = NULL)
                .calc_hi <- function(col, grp = NULL) {
                    ref_bm <- taxotox_reference %>%
                        filter(cas_number %in% cas_search_list,
                               !is.na(.data[[col]]))
                    if (!is.null(grp))
                        ref_bm <- ref_bm %>% filter(ecotox_group == grp)
                    denom <- ref_bm %>%
                        group_by(cas_number) %>% slice(1) %>% ungroup() %>%
                        left_join(p_final, by = "cas_number") %>%
                        filter(!is.na(PREFERRED_NAME)) %>%
                        select(PREFERRED_NAME, bm_val = !!sym(col))
                    if (nrow(denom) == 0) return(NULL)
                    denom %>%
                        left_join(v$user_data, by = "PREFERRED_NAME") %>%
                        mutate(across(where(is.numeric) & !bm_val, ~ .x / bm_val)) %>%
                        select(-bm_val) %>%
                        pivot_longer(cols = 2:length(.), names_to = "Sample", values_to = "HQ") %>%
                        pivot_wider(names_from = PREFERRED_NAME, values_from = HQ) %>%
                        mutate(HI = rowSums(across(where(is.numeric)), na.rm = TRUE)) %>%
                        select(Sample, HI, everything())
                }

                bm_results <- list()

                # US EPA — three group-specific sheets using acute columns
                # (the only benchmark framework left; see A-6 above)
                usepa_groups <- list(
                    list(grp = "fish",       col = "benchmark_usepa_fish_acute_ng_L",  label = "Bench. US EPA (Fish)"),
                    list(grp = "crustacean", col = "benchmark_usepa_crust_acute_ng_L", label = "Bench. US EPA (Crust)"),
                    list(grp = "algae",      col = "benchmark_usepa_algae_acute_ng_L", label = "Bench. US EPA (Algae)")
                )
                for (g in usepa_groups) {
                    if (!g$col %in% names(taxotox_reference)) next
                    df <- .calc_hi(g$col, g$grp)
                    if (!is.null(df)) bm_results[[g$label]] <- df
                }

                v$benchmark_results <- if (length(bm_results) > 0) bm_results else NULL
            } else {
                v$benchmark_results <- NULL
            }

            # ── A-11: Independent Action (IA, Hill slope n=1) ────────────────
            # E_i = C_i / (LC50_i + C_i)
            # E_mix = 1 - prod(1 - E_i)   [per sample, per taxonomic group]
            # Denominator: same coalesce priority as standard TU
            if (input$method_ia) {
                setProgress(0.91, detail = "IA: computing...")

                .calc_ia <- function(grp) {
                    denom <- ref_matched %>%
                        filter(ecotox_group == grp) %>%
                        select(PREFERRED_NAME, median_conc)
                    if (nrow(denom) == 0) return(NULL)

                    # Join concentrations, compute E_i per compound per sample
                    conc_long <- denom %>%
                        left_join(v$user_data, by = "PREFERRED_NAME") %>%
                        pivot_longer(cols      = -c(PREFERRED_NAME, median_conc),
                                     names_to  = "Sample",
                                     values_to = "C") %>%
                        mutate(E_i = C / (median_conc + C),
                               E_i = if_else(is.na(E_i) | is.nan(E_i), 0, E_i))

                    # E_mix per sample = 1 - prod(1 - E_i)
                    e_mix <- conc_long %>%
                        group_by(Sample) %>%
                        summarise(E_mix = 1 - prod(1 - E_i), .groups = "drop")

                    # Per-compound E_i wide for inspection
                    e_wide <- conc_long %>%
                        select(PREFERRED_NAME, Sample, E_i) %>%
                        pivot_wider(names_from = PREFERRED_NAME, values_from = E_i)

                    left_join(e_mix, e_wide, by = "Sample") %>%
                        select(Sample, E_mix, everything())
                }

                ia_algae      <- .calc_ia("algae")
                ia_crustacean <- .calc_ia("crustacean")
                ia_fish       <- .calc_ia("fish")

                v$ia_results <- Filter(Negate(is.null), list(
                    "IA Algae"      = ia_algae,
                    "IA Crustacean" = ia_crustacean,
                    "IA Fish"       = ia_fish
                ))
                if (length(v$ia_results) == 0) v$ia_results <- NULL
            } else {
                v$ia_results <- NULL
            }

            # ── A-12: CAMA ───────────────────────────────────────────────────
            # Step 1: within each MoA group → CA → group_TU = Σ(C_i / LC50_i)
            # Step 2: group fractional effect: E_group = group_TU / (1 + group_TU)
            # Step 3: between groups → IA: E_mix = 1 − ∏(1 − E_group)
            # One sheet per group; rows = samples; columns: E_mix, then one E_group
            # per MoA group. Computed twice per taxon: once with compounds of
            # unknown MoA included as their own group (honest default), and once
            # with them excluded entirely, so the effect of the unknown bucket on
            # the mixture result is visible rather than hidden inside E_mix.
            if (input$method_cama) {
                setProgress(0.94, detail = "CAMA: computing...")

                # Join moa_group onto ref_matched (already filtered to matched compounds).
                # moa_group/moa_source are populated by Code/taxotox_install_moa.R and
                # should already be "unknown" (never NA) for unclassified compounds;
                # the coalesce here is a defensive fallback only.
                ref_cama <- ref_matched %>%
                    left_join(
                        taxotox_reference %>%
                            select(cas_number, ecotox_group, moa_group) %>%
                            mutate(moa_group = if_else(is.na(moa_group) | moa_group == "",
                                                       "unknown", moa_group)),
                        by = c("cas_number", "ecotox_group")
                    )

                .calc_cama <- function(grp, exclude_unknown = FALSE) {
                    d <- ref_cama %>% filter(ecotox_group == grp)
                    if (exclude_unknown) d <- d %>% filter(moa_group != "unknown")
                    if (nrow(d) == 0) return(NULL)

                    # Long format: one row per compound × sample
                    conc_long <- d %>%
                        select(PREFERRED_NAME, moa_group, median_conc) %>%
                        left_join(v$user_data, by = "PREFERRED_NAME") %>%
                        pivot_longer(cols      = -c(PREFERRED_NAME, moa_group, median_conc),
                                     names_to  = "Sample",
                                     values_to = "C") %>%
                        mutate(TU = if_else(is.na(C) | is.na(median_conc), 0,
                                            C / median_conc))

                    # Step 1+2: group_TU and E_group per MoA × sample
                    e_group <- conc_long %>%
                        group_by(Sample, moa_group) %>%
                        summarise(group_TU = sum(TU, na.rm = TRUE), .groups = "drop") %>%
                        mutate(E_group = group_TU / (1 + group_TU))

                    # Step 3: E_mix per sample
                    e_mix <- e_group %>%
                        group_by(Sample) %>%
                        summarise(E_mix = 1 - prod(1 - E_group), .groups = "drop")

                    # Spread E_group per MoA group as additional columns
                    e_wide <- e_group %>%
                        select(Sample, moa_group, E_group) %>%
                        pivot_wider(names_from  = moa_group,
                                    values_from = E_group,
                                    names_prefix = "E_")

                    left_join(e_mix, e_wide, by = "Sample") %>%
                        select(Sample, E_mix, everything())
                }

                cama_algae      <- .calc_cama("algae")
                cama_crustacean <- .calc_cama("crustacean")
                cama_fish       <- .calc_cama("fish")

                cama_algae_known      <- .calc_cama("algae",      exclude_unknown = TRUE)
                cama_crustacean_known <- .calc_cama("crustacean", exclude_unknown = TRUE)
                cama_fish_known       <- .calc_cama("fish",       exclude_unknown = TRUE)

                v$cama_results <- Filter(Negate(is.null), list(
                    "CAMA Algae"      = cama_algae,
                    "CAMA Crustacean" = cama_crustacean,
                    "CAMA Fish"       = cama_fish,
                    # Excel worksheet names are capped at 31 characters --
                    # "CAMA Crustacean (MoA-known only)" is 32, so all three
                    # use the shorter "(known MoA)" suffix instead.
                    "CAMA Algae (known MoA)"      = cama_algae_known,
                    "CAMA Crustacean (known MoA)" = cama_crustacean_known,
                    "CAMA Fish (known MoA)"       = cama_fish_known
                ))
                if (length(v$cama_results) == 0) v$cama_results <- NULL
            } else {
                v$cama_results <- NULL
            }

            # ── A-13: Nowell PTI -- Sensitive & Median (Nowell et al. 2014) ────
            # Two denominators, both PUBLISHED by Nowell et al. (2014) Appendix B
            # (stc_nowell_ng_L / mtc_nowell_ng_L in taxotox_reference.fst /
            # Code/taxotox_install_nowell.R), not recomputed from TaxoTox's own
            # ECOTOX pull -- this makes results directly comparable to the
            # literature. Both are always computed together under this one
            # checkbox (no selector, no per-taxon mixing):
            #   Sensitive-PTI (STC denominator) -- the screening index used by
            #     Covert et al. (2020) and NWQN reports (<=0.1 low, 0.1-1
            #     chronic, >1 acute).
            #   Median-PTI (MTC denominator) -- robust to outliers, for
            #     comparing samples/sites; the index Nowell calibrated against
            #     Ceriodaphnia dubia survival. Added because an external
            #     validation for cladocerans needed MTC, not STC, to match
            #     (slope 1.00 on 18 samples using MTC; STC alone did not
            #     reproduce it).
            # Covers fish and cladocerans only (crustacean-group row is
            # restricted to Nowell's 17 cladoceran genera); no algae -- Nowell's
            # method does not cover algae at all.
            if (input$method_nowell) {
                setProgress(0.97, detail = "Nowell PTI: computing...")

                .calc_nowell <- function(grp, denom_col) {
                    denom <- taxotox_reference %>%
                        filter(cas_number %in% cas_search_list,
                               ecotox_group == grp,
                               !is.na(.data[[denom_col]])) %>%
                        left_join(p_final, by = "cas_number") %>%
                        filter(!is.na(PREFERRED_NAME)) %>%
                        select(PREFERRED_NAME, denom_val = all_of(denom_col))
                    if (nrow(denom) == 0) return(NULL)

                    denom %>%
                        left_join(v$user_data, by = "PREFERRED_NAME") %>%
                        mutate(across(where(is.numeric) & !denom_val,
                                     ~ .x / denom_val)) %>%
                        select(-denom_val) %>%
                        pivot_longer(cols = 2:length(.), names_to = "Sample", values_to = "TU") %>%
                        pivot_wider(names_from = PREFERRED_NAME, values_from = TU) %>%
                        mutate(PTI = rowSums(across(where(is.numeric)), na.rm = TRUE)) %>%
                        select(Sample, PTI, everything())
                }

                nowell_fish_sens <- .calc_nowell("fish",       "stc_nowell_ng_L")
                nowell_clad_sens <- .calc_nowell("crustacean", "stc_nowell_ng_L")
                nowell_fish_med  <- .calc_nowell("fish",       "mtc_nowell_ng_L")
                nowell_clad_med  <- .calc_nowell("crustacean", "mtc_nowell_ng_L")

                v$nowell_results <- Filter(Negate(is.null), list(
                    "Nowell Sens-PTI (Fish)"         = nowell_fish_sens,
                    "Nowell Sens-PTI (Cladoceran)"   = nowell_clad_sens,
                    "Nowell Median-PTI (Fish)"       = nowell_fish_med,
                    "Nowell Median-PTI (Cladoceran)" = nowell_clad_med
                ))
                if (length(v$nowell_results) == 0) v$nowell_results <- NULL
            } else {
                v$nowell_results <- NULL
            }

            setProgress(1.0, detail = "Done.")
            v$summary_log <- c(v$summary_log, "Toxicity calculations complete. See step 3 for results.")
            log_event("INFO", "tox_calc",
                      paste0("Calculation complete — ", nrow(v$final_search_results), " compounds"),
                      session_id  = .session_id,
                      file_name   = input$user_file$name,
                      n_compounds = nrow(v$final_search_results),
                      n_samples   = ncol(v$user_data) - 1L)
            .scroll_to("card-results")

        }, error = function(e) {
            v$summary_log <- c(v$summary_log, "An error occurred during toxicity calculation:", e$message)
            log_event("ERROR", "tox_calc", e$message,
                      session_id = .session_id,
                      file_name  = input$user_file$name)
        })
        }) # end withProgress
    })

    # ── Toxicity table outputs ────────────────────────────────────────────────
    # Format: 3 significant figures plain decimal (no scientific notation)
    sig3_render <- JS(
        "function(data, type) {",
        "  if (type === 'display' && data !== null && data !== '' &&",
        "      !isNaN(parseFloat(data)) && isFinite(data)) {",
        "    var v = parseFloat(data);",
        "    return v.toPrecision(3);",
        "  }",
        "  return data;",
        "}"
    )
    tox_dt_opts <- list(
        pageLength = 25,
        columnDefs = list(list(targets = "_all", render = sig3_render))
    )
    pti_style <- function(dt) {
        dt %>% formatStyle(
            "PTI",
            backgroundColor = styleInterval(c(0.1, 1.0),
                c("transparent", "#FFE0B2", "#FFCDD2")),
            color = styleInterval(c(0.1, 1.0),
                c("inherit", "#E65100", "#B71C1C")),
            fontWeight = styleInterval(c(0.1, 1.0),
                c("normal", "bold", "bold"))
        )
    }
    output$tox_table_algae      <- renderDT({
        req(v$tox_results)
        datatable(v$tox_results[["Algae toxicity"]],      rownames = FALSE, options = tox_dt_opts) %>% pti_style()
    })
    output$tox_table_crustacean <- renderDT({
        req(v$tox_results)
        datatable(v$tox_results[["Crustacean toxicity"]], rownames = FALSE, options = tox_dt_opts) %>% pti_style()
    })
    output$tox_table_fish       <- renderDT({
        req(v$tox_results)
        datatable(v$tox_results[["Fish toxicity"]],       rownames = FALSE, options = tox_dt_opts) %>% pti_style()
    })

    # ── Plot outputs ──────────────────────────────────────────────────────────
    contrib_plots <- reactive({
        req(v$tox_results)
        make_contribution_plots(v$tox_results, .plot_n(input$plot_n_samples))
    })
    output$algae_contrib_plot      <- renderPlot({ contrib_plots()$algae },
        height = function() .contrib_panel_height(contrib_plots()$algae),      res = 96)
    output$crustacean_contrib_plot <- renderPlot({ contrib_plots()$crustacean },
        height = function() .contrib_panel_height(contrib_plots()$crustacean), res = 96)
    output$fish_contrib_plot       <- renderPlot({ contrib_plots()$fish },
        height = function() .contrib_panel_height(contrib_plots()$fish),       res = 96)

    # =========================================================================
    # Download handler — multi-sheet Excel workbook
    # =========================================================================
    # Sheets written:
    #   "Original data"       — the user's uploaded concentration table.
    #   "Algae toxicity"      — TU per compound + PTI per station (algae).
    #   "Crustacean toxicity" — TU per compound + PTI per station (crustacean).
    #   "Fish toxicity"       — TU per compound + PTI per station (fish).
    #   "CASRN Report"        — matched and unmatched compound list.
    #   "Toxicity Coverage"   — which taxonomic groups have ECOTOX data for
    #                           each compound (colour-coded: green = data
    #                           available, red = no data).
    # ── Helper: build basic Excel workbook ───────────────────────────────────────
    .build_basic_wb <- function() {
        req(v$tox_results)

            # ── CASRN report ─────────────────────────────────────────────────
            casrn_report <- as.data.frame(v$final_search_results)[, c("PREFERRED_NAME", "CASRN")]
            names(casrn_report) <- c("Compound", "CASRN")
            casrn_report$Status <- "Matched"
            if (!is.null(v$manual_to_fill) && nrow(v$manual_to_fill) > 0) {
                casrn_report <- rbind(casrn_report,
                    data.frame(Compound = v$manual_to_fill$PREFERRED_NAME,
                               CASRN    = NA_character_,
                               Status   = "Not found",
                               stringsAsFactors = FALSE))
            }
            casrn_report <- casrn_report[!duplicated(casrn_report$Compound), ]

            # ── Toxicity coverage matrix ──────────────────────────────────────
            p_final_rep <- as.data.frame(v$final_search_results) %>%
                mutate(cas_number = gsub("-", "", CASRN)) %>%
                distinct(PREFERRED_NAME, .keep_all = TRUE)

            # 3-state coverage: "ecotox" / "predicted" / "none"
            .cov_state <- function(grp) {
                has_ecotox    <- taxotox_reference$cas_number[taxotox_reference$ecotox_group == grp & !is.na(taxotox_reference$median_lc50_ng_L)]
                has_predicted <- taxotox_reference$cas_number[taxotox_reference$ecotox_group == grp & is.na(taxotox_reference$median_lc50_ng_L) & !is.na(taxotox_reference$predicted_lc50_ng_L)]
                function(cas) ifelse(cas %in% has_ecotox, "ecotox",
                                     ifelse(cas %in% has_predicted, "predicted", "none"))
            }
            cov_algae      <- .cov_state("algae")
            cov_crustacean <- .cov_state("crustacean")
            cov_fish       <- .cov_state("fish")

            coverage <- p_final_rep %>%
                mutate(Algae      = cov_algae(cas_number),
                       Crustacean = cov_crustacean(cas_number),
                       Fish       = cov_fish(cas_number)) %>%
                select(Compound = PREFERRED_NAME, Algae, Crustacean, Fish)

            if (!is.null(v$manual_to_fill) && nrow(v$manual_to_fill) > 0) {
                coverage <- rbind(coverage,
                    data.frame(Compound   = v$manual_to_fill$PREFERRED_NAME,
                               Algae      = "none", Crustacean = "none", Fish = "none",
                               stringsAsFactors = FALSE))
            }

            # Replace state codes with display symbols
            coverage_display <- coverage %>%
                mutate(across(c(Algae, Crustacean, Fish), ~ case_when(
                    .x == "ecotox"    ~ "\u2713",
                    .x == "predicted" ~ "~",
                    TRUE              ~ "\u2717"
                )))

            # ── Build workbook ────────────────────────────────────────────────
            wb <- createWorkbook()

            # Legend sheet (first tab) — formulas and risk thresholds
            addWorksheet(wb, "Legend")
            legend_df <- data.frame(
                Item = c(
                    "Toxic Unit (TU)",
                    "Pollution Toxicity Index (PTI)",
                    "",
                    "PTI \u2265 1.0",
                    "PTI 0.1 \u2013 1.0",
                    "PTI < 0.1",
                    "",
                    "DISCLAIMER"
                ),
                Description = c(
                    "TU_ij = C_ij (ng/L) / median LC50_i (ng/L)   [compound i, sample j, per taxonomic group]",
                    "PTI_j = sum of all TU_ij   [sum over all detected compounds in sample j]",
                    "",
                    "Acute risk \u2014 mixture may cause lethal or immobilisation effects on sensitive species",
                    "Chronic risk \u2014 sub-lethal effects on sensitive species possible",
                    "Low risk \u2014 mixture unlikely to cause measurable toxicity",
                    "",
                    "TaxoTox is a research screening tool. Outputs are indicative only and should not be used as the sole basis for regulatory decisions or risk management actions. Predicted LC50 values (marked ~) carry additional uncertainty. Benchmark values reflect the listed jurisdiction and may not apply to all study contexts; regulatory benchmarks are periodically revised and users should verify currency with the issuing authority. Results depend on the ECOTOX database version installed."
                ),
                stringsAsFactors = FALSE
            )
            writeData(wb, "Legend", legend_df)
            setColWidths(wb, "Legend", cols = 1, widths = 25)
            setColWidths(wb, "Legend", cols = 2, widths = 80)

            # Plots sheet (second tab) — the charts from the Toxicity Plots tab
            .add_plots_sheet(wb, v$tox_results, .plot_n(input$plot_n_samples))

            for (sname in names(v$tox_results)) {
                addWorksheet(wb, sname)
                df <- v$tox_results[[sname]]
                # Transpose "Original data" to match the toxicity sheets:
                # rows = samples, columns = pollutants.
                if (sname == "Original data") {
                    df <- df %>%
                        pivot_longer(-PREFERRED_NAME,
                                     names_to  = "Sample",
                                     values_to = "Concentration_ng_L") %>%
                        pivot_wider(names_from  = PREFERRED_NAME,
                                    values_from = "Concentration_ng_L")
                }
                writeData(wb, sname, df)
            }
            addWorksheet(wb, "CASRN Report")
            writeData(wb, "CASRN Report", casrn_report)
            # ── Coverage summary rows ─────────────────────────────────────────
            cov_cols  <- coverage[, c("Algae", "Crustacean", "Fish")]
            n_total   <- nrow(coverage)
            n_ecotox  <- sapply(cov_cols, function(x) sum(x == "ecotox"))
            n_pred    <- sapply(cov_cols, function(x) sum(x == "predicted"))
            n_none    <- sapply(cov_cols, function(x) sum(x == "none"))
            pct_any   <- round(100 * (n_ecotox + n_pred) / n_total, 1)

            coverage_summary <- data.frame(
                Metric     = c("ECOTOX data (\u2713)",
                               "Predicted LC50 (~)",
                               "No data (\u2717)",
                               "% with any LC50"),
                Algae      = c(n_ecotox["Algae"],      n_pred["Algae"],      n_none["Algae"],      pct_any["Algae"]),
                Crustacean = c(n_ecotox["Crustacean"], n_pred["Crustacean"], n_none["Crustacean"], pct_any["Crustacean"]),
                Fish       = c(n_ecotox["Fish"],       n_pred["Fish"],       n_none["Fish"],       pct_any["Fish"]),
                stringsAsFactors = FALSE, row.names = NULL
            )

            # coverage_display is written starting at row 7
            # (4 summary rows + 1 header + 1 blank = rows 1-6 used above)
            COVERAGE_DATA_START_ROW <- 7L

            addWorksheet(wb, "Toxicity Coverage")
            writeData(wb, "Toxicity Coverage", coverage_summary, startRow = 1)
            writeData(wb, "Toxicity Coverage", coverage_display, startRow = COVERAGE_DATA_START_ROW)

            # Conditional formatting: green = ecotox or predicted, red = none
            green_style <- createStyle(fgFill = "#C6EFCE", halign = "CENTER", fontColour = "#276221")
            red_style   <- createStyle(fgFill = "#FFC7CE", halign = "CENTER", fontColour = "#9C0006")
            for (col_idx in 2:4) {
                vals       <- coverage[[names(coverage)[col_idx]]]
                green_rows <- which(vals %in% c("ecotox", "predicted")) + COVERAGE_DATA_START_ROW
                red_rows   <- which(vals == "none")                     + COVERAGE_DATA_START_ROW
                if (length(green_rows) > 0)
                    addStyle(wb, "Toxicity Coverage", green_style,
                             rows = green_rows, cols = col_idx, stack = FALSE)
                if (length(red_rows) > 0)
                    addStyle(wb, "Toxicity Coverage", red_style,
                             rows = red_rows,  cols = col_idx, stack = FALSE)
            }

            # ── Color legend below coverage table ─────────────────────────────
            legend_start_row <- COVERAGE_DATA_START_ROW + 1L + nrow(coverage_display) + 2L

            color_legend <- data.frame(
                Symbol  = c("\u2713", "~", "\u2717"),
                Meaning = c(
                    "ECOTOX data — median LC50/EC50 from the ECOTOX Knowledgebase used as TU denominator",
                    "Predicted LC50 — CompTox/OPERA model prediction used as gap-fill; treat results with lower confidence",
                    "No data — compound excluded from toxicity calculation for this taxonomic group"
                ),
                stringsAsFactors = FALSE
            )
            writeData(wb, "Toxicity Coverage", color_legend, startRow = legend_start_row)
            addStyle(wb, "Toxicity Coverage", green_style,
                     rows = legend_start_row + 1L, cols = 1L, stack = FALSE)
            addStyle(wb, "Toxicity Coverage", green_style,
                     rows = legend_start_row + 2L, cols = 1L, stack = FALSE)
            addStyle(wb, "Toxicity Coverage", red_style,
                     rows = legend_start_row + 3L, cols = 1L, stack = FALSE)
            setColWidths(wb, "Toxicity Coverage", cols = 1, widths = 20)
            setColWidths(wb, "Toxicity Coverage", cols = 2:4, widths = 15)
            setColWidths(wb, "Toxicity Coverage", cols = 2, widths = 90)

        wb
    }

    # ── Helper: build advanced Excel workbook ────────────────────────────────────
    .build_advanced_wb <- function() {
        wb <- createWorkbook()

        # ── HC5 sheets ───────────────────────────────────────────────────────────
        if (input$method_hc5) {
            if (!is.null(v$hc5_results) && length(v$hc5_results) > 0) {
                for (sname in names(v$hc5_results)) {
                    addWorksheet(wb, sname)
                    writeData(wb, sname, v$hc5_results[[sname]])
                }
            } else {
                addWorksheet(wb, "HC5 - No Data")
                writeData(wb, "HC5 - No Data", data.frame(
                    Note = "No HC5 values were available for any of the uploaded compounds. HC5 requires either ECOTOX SSD data (n \u2265 5) or a predicted LC50 for scaling.",
                    stringsAsFactors = FALSE
                ))
                setColWidths(wb, "HC5 - No Data", cols = 1, widths = 100)
            }
        }

        # ── Benchmark HI sheets ──────────────────────────────────────────────────
        if (input$method_benchmark) {
            if (!is.null(v$benchmark_results) && length(v$benchmark_results) > 0) {
                for (sname in names(v$benchmark_results)) {
                    addWorksheet(wb, sname)
                    writeData(wb, sname, v$benchmark_results[[sname]])
                }
            } else {
                addWorksheet(wb, "Bench. No Data")
                writeData(wb, "Bench. No Data", data.frame(
                    Note = paste0(
                        "No benchmark values were found for any of the uploaded compounds. ",
                        "The US EPA benchmark framework does not cover the compounds in this dataset. ",
                        "Benchmark coverage is typically highest for legacy pesticides and priority substances; ",
                        "emerging contaminants are often not listed."
                    ),
                    stringsAsFactors = FALSE
                ))
                setColWidths(wb, "Bench. No Data", cols = 1, widths = 100)
            }
        }

        # ── IA sheets ────────────────────────────────────────────────────────────
        if (input$method_ia) {
            if (!is.null(v$ia_results) && length(v$ia_results) > 0) {
                for (sname in names(v$ia_results)) {
                    addWorksheet(wb, sname)
                    writeData(wb, sname, v$ia_results[[sname]])
                }
            } else {
                addWorksheet(wb, "IA - No Data")
                writeData(wb, "IA - No Data", data.frame(
                    Note = "No compounds with LC50 data were found for Independent Action calculation. IA requires at least one compound with a valid LC50 denominator.",
                    stringsAsFactors = FALSE
                ))
                setColWidths(wb, "IA - No Data", cols = 1, widths = 100)
            }
        }

        # ── CAMA sheets ──────────────────────────────────────────────────────────
        if (input$method_cama) {
            if (!is.null(v$cama_results) && length(v$cama_results) > 0) {
                for (sname in names(v$cama_results)) {
                    addWorksheet(wb, sname)
                    writeData(wb, sname, v$cama_results[[sname]])
                }
            } else {
                addWorksheet(wb, "CAMA - No Data")
                writeData(wb, "CAMA - No Data", data.frame(
                    Note = "No compounds with LC50 data were found for CAMA calculation. CAMA requires a valid LC50 denominator for at least one uploaded compound.",
                    stringsAsFactors = FALSE
                ))
                setColWidths(wb, "CAMA - No Data", cols = 1, widths = 100)
            }
        }

        # ── Nowell PTI sheets (Sensitive & Median) ──────────────────────────────
        if (input$method_nowell) {
            if (!is.null(v$nowell_results) && length(v$nowell_results) > 0) {
                for (sname in names(v$nowell_results)) {
                    addWorksheet(wb, sname)
                    writeData(wb, sname, v$nowell_results[[sname]])
                }
            } else {
                addWorksheet(wb, "Nowell - No Data")
                writeData(wb, "Nowell - No Data", data.frame(
                    Note = paste0(
                        "No Nowell PTI (Sensitive or Median; Nowell et al. 2014) values were found ",
                        "for the uploaded compounds. This method only covers the ~480 fish and ~460 ",
                        "cladoceran-genus pesticides/degradates Nowell et al. published STC/MTC values ",
                        "for; coverage is narrower than the Standard PTI or Benchmark HI methods."
                    ),
                    stringsAsFactors = FALSE
                ))
                setColWidths(wb, "Nowell - No Data", cols = 1, widths = 100)
            }
        }

        wb
    }

    # ── Download handler ─────────────────────────────────────────────────────────
    output$download_results <- downloadHandler(
        filename = function() {
            base <- tools::file_path_sans_ext(input$user_file$name)
            if (any_advanced()) paste0("taxotox_", base, ".zip")
            else                paste0("taxotox_", base, ".xlsx")
        },
        content = function(file) {
            req(v$tox_results)
            tryCatch({
            base_wb <- .build_basic_wb()

            if (any_advanced()) {
                # Write both workbooks to a temp dir and ZIP them
                tmp_dir   <- tempdir()
                base_name <- tools::file_path_sans_ext(input$user_file$name)
                basic_path    <- file.path(tmp_dir, paste0("taxotox_basic_",    base_name, ".xlsx"))
                advanced_path <- file.path(tmp_dir, paste0("taxotox_advanced_", base_name, ".xlsx"))

                saveWorkbook(base_wb, basic_path, overwrite = TRUE)

                adv_wb <- .build_advanced_wb()
                if (length(adv_wb$sheet_names) > 0) {
                    saveWorkbook(adv_wb, advanced_path, overwrite = TRUE)
                    zip(file, files = c(basic_path, advanced_path), flags = "-j")
                    showNotification(
                        paste0("This download contains TWO files zipped together: a ",
                               "BASIC workbook ('Algae/Crustacean/Fish toxicity' sheets, ",
                               "column 'PTI') and an ADVANCED workbook (e.g. 'Bench. US EPA ",
                               "(Fish)'). The Basic workbook's PTI column ALWAYS reports ",
                               "the Standard Concentration-Addition (median-LC50) result, ",
                               "regardless of which Advanced method(s) you selected. If you ",
                               "selected an Advanced method, your result is in the separate ",
                               "ADVANCED file - keep both and check the correct one."),
                        type     = "warning",
                        duration = 20
                    )
                } else {
                    # No advanced sheets produced — none of the selected methods had
                    # any compound coverage. Alert the user and fall back to basic only.
                    showNotification(
                        paste0("\u26a0 No advanced results produced: none of the selected ",
                               "methods (HC5 / Benchmark HI / IA / CAMA) found matching ",
                               "denominators for your compounds. Only the basic results ",
                               "file has been downloaded."),
                        type     = "warning",
                        duration = 12
                    )
                    saveWorkbook(base_wb, file, overwrite = TRUE)
                }
            } else {
                saveWorkbook(base_wb, file, overwrite = TRUE)
            }
            }, error = function(e) {
                log_event("ERROR", "export", e$message,
                          session_id = .session_id,
                          file_name  = input$user_file$name)
                stop(e)
            })
        }
    )

    # ── Manual Entry tab content ──────────────────────────────────────────────
    # Renders a self-contained entry form when unresolved compounds remain.
    # Shows a progress counter and a "nothing to do" confirmation when all
    # compounds are resolved. The form lets the user select a compound from a
    # dropdown, type its CASRN, and confirm — the compound is then removed from
    # the queue and added to final_search_results.
    output$manual_entry_tab_ui <- renderUI({

        # Case 1: fuzzy review still pending — ask user to finish that first
        if (!is.null(v$fuzzy_to_review) && nrow(v$fuzzy_to_review) > 0) {
            return(NULL)  # the review table above already holds these rows
        }

        n_remaining <- if (!is.null(v$manual_to_fill)) nrow(v$manual_to_fill) else 0
        n_added     <- nrow(v$manual_additions)

        # Case 2: nothing left to resolve
        if (n_remaining == 0) {
            return(tagList(
                br(),
                div(class = "alert alert-success",
                    icon("check-circle"),
                    strong(" All compounds resolved."),
                    if (n_added > 0)
                        paste0(" You manually added ", n_added, " CASRN(s).")
                    else
                        " No manual entry was needed."
                ),
                if (n_added > 0) tagList(h4("Manually added entries:"), DTOutput("manual_added_list"))
            ))
        }

        # Case 3: compounds still need a CASRN
        tagList(
            br(),
            div(class = "alert alert-warning",
                strong(paste0(n_remaining, " compound(s) still need a CASRN.")),
                " Enter each one below and click 'Add CASRN', then 'Recalculate toxicity'. ",
                "Compounds without a CASRN are left out of the results."
            ),
            fluidRow(
                column(5,
                    selectInput("manual_name", "Compound", choices = v$manual_to_fill$PREFERRED_NAME,
                                width = "100%")
                ),
                column(4,
                    textInput("manual_casrn", "CASRN (e.g., 123-45-6)", value = "", width = "100%")
                ),
                column(3,
                    br(),
                    actionButton("add_manual_casrn", "Add CASRN", class = "btn-primary",
                                 style = "margin-top:6px; width:100%;")
                )
            ),
            p(em("Tip: CASRNs can be found at ", tags$a("commonchemistry.cas.org", href = "https://commonchemistry.cas.org", target = "_blank"))),
            hr(),
            if (n_added > 0) tagList(h4("Added so far:"), DTOutput("manual_added_list"))
        )
    })
}

# =============================================================================
# Launch
# =============================================================================
shinyApp(ui = ui, server = server)
