# IMPC Phenotype Explorer - DCDM Group 10

# Interactive exploration of Group 10 IMPC phenotype and homology data.


# ---- Load packages ----
library(shiny)
library(bslib)
library(DBI)
library(ggplot2)
library(ggrepel)
library(DT)



# ---- Load the data ----
# All data comes from the MySQL database. The login is kept in db_config.R
# (not uploaded to GitHub); copy db_config.example.R to db_config.R and fill it in.

if (!file.exists("db_config.R")) {
  stop("db_config.R not found: copy db_config.example.R to db_config.R and add your MySQL login.")
}
source("db_config.R")
if (!exists("db_name")) db_name <- "impc_group10"   # database name, set in db_config.R

con <- tryCatch(dbConnect(RMySQL::MySQL(), host = db_host, port = db_port,
                          user = db_user, password = db_password, dbname = db_name),
                error = function(e) stop("Could not connect to MySQL database '", db_name, "': ",
                                         conditionMessage(e), call. = FALSE))

# the views in the database already join the tables
dat <- dbGetQuery(con, "SELECT analysis_id, mgi_id, gene_symbol, parameter_id, parameter_name, procedure_name, pvalue
                        FROM v_analysis_detail
                        WHERE pvalue IS NOT NULL AND parameter_id IS NOT NULL")
groups <- dbGetQuery(con, "SELECT m.parameter_id, g.group_name
                           FROM parameter_group_map m
                           JOIN parameter_group g ON m.group_id = g.group_id")
query_genes <- dbGetQuery(con, "SELECT gene_symbol FROM query_gene")$gene_symbol
disease <- dbGetQuery(con, "SELECT gene_symbol, human_symbol, doid, disease_name, n_mouse_model_genotypes
                            FROM v_gene_disease")
homology <- dbGetQuery(con, "SELECT h.mgi_id, h.mouse_symbol, h.mouse_ensembl_id, h.species, h.homolog_symbol,
                                    h.homology_type, h.percent_identity, h.last_common_ancestor, g.in_impc_data
                             FROM v_gene_homology h
                             LEFT JOIN gene g ON g.mgi_id = h.mgi_id")
human <- dbGetQuery(con, "SELECT mgi_id, human_symbol FROM human_gene")
dbDisconnect(con)
data_source <- paste0("MySQL database (", db_name, ")")


# ---- Check the data ----
# Check unique analysis IDs and remove invalid p-values from the app data only.

stopifnot(!anyNA(dat$analysis_id), !anyDuplicated(dat$analysis_id))

dat$pvalue <- as.numeric(dat$pvalue)
ok <- !is.na(dat$pvalue) & dat$pvalue >= 0 & dat$pvalue <= 1 & !is.na(dat$gene_symbol)
n_removed <- sum(!ok)
dat <- dat[ok, ]

# in_impc_data comes as 1/0 from mysql and TRUE/FALSE from the csv, make it the same
# also match by gene symbol, because not every homology gene could be linked to an MGI ID
homology$in_impc_data <- homology$in_impc_data %in% c(TRUE, 1, "1", "TRUE") |
                         homology$mouse_symbol %in% dat$gene_symbol


# ---- Prepare the data ----

# -log10(p) measures statistical evidence, not effect size.
# Replace zero only for plotting, using the smallest positive p-value.
min_p <- min(dat$pvalue[dat$pvalue > 0])
dat$score <- -log10(ifelse(dat$pvalue == 0, min_p, dat$pvalue))

# Benjamini-Hochberg FDR correction across all analyses.
dat$padj <- p.adjust(dat$pvalue, method = "BH")
min_padj <- min(dat$padj[dat$padj > 0])
dat$score_adj <- -log10(ifelse(dat$padj == 0, min_padj, dat$padj))

dat$procedure_name[is.na(dat$procedure_name)] <- "unknown"

# Dropdown choices: prioritise query genes and sort phenotypes by coverage.
genes <- sort(unique(dat$gene_symbol))
genes <- c(query_genes, genes[!genes %in% query_genes])
mgi_of <- tapply(dat$mgi_id, dat$gene_symbol, function(x) x[1])

params <- unique(dat[, c("parameter_id", "parameter_name")])
params <- params[!duplicated(params$parameter_id), ]
n_genes <- table(unique(dat[, c("parameter_id", "gene_symbol")])$parameter_id)
params$n <- as.numeric(n_genes[as.character(params$parameter_id)])
params <- params[order(-params$n), ]
param_list <- setNames(params$parameter_id,
                       paste0(params$parameter_name, " (", params$parameter_id, ", ", params$n, " genes)"))

# Human ortholog of each mouse gene: human_gene only covers genes with a disease link,
# so use the best human match in the Ensembl homology data, and human_gene where it exists.
hom_h <- homology[grepl("human", homology$species, ignore.case = TRUE) & !is.na(homology$mgi_id), ]
hom_h <- hom_h[order(-hom_h$percent_identity), ]
hom_h <- hom_h[!duplicated(hom_h$mgi_id), ]
human_of <- setNames(hom_h$homolog_symbol, hom_h$mgi_id)
human_of[human$mgi_id] <- human$human_symbol
human_symbol_of <- function(mgi) { x <- unname(human_of[as.character(mgi)]); x[!is.na(x)] }

group_names <- sort(unique(groups$group_name))
hom_genes <- sort(unique(na.omit(homology$mouse_symbol)))
species_names <- sort(unique(na.omit(homology$species)))

# Group coverage among genes with at least 10 analyses; default cutoff is 70%.
n_tests <- table(dat$gene_symbol)
eligible <- names(n_tests)[n_tests >= 10]
gene_group <- unique(merge(dat[dat$gene_symbol %in% eligible, c("gene_symbol", "parameter_id")], groups)[, c("gene_symbol", "group_name")])
coverage <- sort(table(gene_group$group_name) / length(eligible), decreasing = TRUE)
default_groups <- names(coverage)[coverage >= 0.7]


# ---- Helper functions and colours ----

# Gene-by-group matrix: maximum score per group.
# Exclude untested groups rather than treating missing values as zero.
# Cap extreme scores to limit their influence on distances.
get_matrix <- function(dat, min_tests, cap, use_groups) {
  n <- table(dat$gene_symbol)
  d <- dat[dat$gene_symbol %in% names(n)[n >= min_tests], ]
  d <- merge(d[, c("gene_symbol", "parameter_id", "score")], groups, by = "parameter_id")
  d <- d[d$group_name %in% use_groups, ]
  m <- tapply(d$score, list(d$gene_symbol, d$group_name), max)
  m <- m[complete.cases(m), , drop = FALSE]
  m[m > cap] <- cap
  m
}

# Shared plot colours
navy <- "#1F3B57"
sig_colours <- c("significant" = "#0072B2", "not significant" = "#B8C2CC")
threshold_colour <- "#D55E00"
# ColorBrewer "Reds" (Brewer, colorbrewer2.org): sequential palette for the cluster heatmap and profiles
reds <- c("#FFF5F0", "#FEE0D2", "#FCBBA1", "#FC9272", "#FB6A4A", "#EF3B2C", "#CB181D", "#A50F15", "#67000D")
cluster_colours <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000")
species_colours <- c("#0072B2", "#E69F00", "#009E73")

# Shared plot theme
theme_app <- function() {
  theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold", colour = navy),
          plot.subtitle = element_text(colour = "grey40"),
          panel.grid.minor = element_blank(),
          legend.position = "top")
}

# links to the IMPC and MGI gene pages
impc_link <- function(mgi) a("IMPC gene page", href = paste0("https://www.mousephenotype.org/data/genes/", mgi), target = "_blank")
# links to other gene databases and to papers (PubMed search)
ext_link <- function(label, url) a(label, href = url, target = "_blank")
ensembl_link <- function(sym) ext_link("Ensembl", paste0("https://www.ensembl.org/Mus_musculus/Gene/Summary?g=", sym))
ncbi_link <- function(sym) ext_link("NCBI Gene", paste0("https://www.ncbi.nlm.nih.gov/gene/?term=", sym, "%5Bsym%5D+AND+mouse%5Borgn%5D"))
pubmed_link <- function(sym) ext_link("PubMed papers", paste0("https://pubmed.ncbi.nlm.nih.gov/?term=", sym, "+knockout+mice"))
mgi_link <- function(mgi) a(mgi, href = paste0("https://www.informatics.jax.org/marker/", mgi), target = "_blank")

# Page heading
page_title <- function(kicker, title, how) {
  div(class = "page-title",
      if (!is.null(kicker)) div(kicker, class = "kicker"),
      h1(title),
      p(how))
}

# one summary number (used at the top of the gene page)
# one summary number with a short note saying what it means
stat_tile <- function(label, value, note = NULL) {
  div(class = "stat-tile", div(label, class = "stat-label"), div(value, class = "stat-value"),
      if (!is.null(note)) div(note, class = "stat-note"))
}

# Navigation progress bar
step_names <- c("Gene", "Phenotype", "Clusters", "Homology")
progress_bar <- function(current) {
  div(class = "progress-steps",
      lapply(seq_along(step_names), function(i) {
        state <- if (i < current) "done" else if (i == current) "current" else "todo"
        div(class = paste("pstep", state), span(i, class = "pnum"), step_names[i])
      }))
}

# Navigation to the next page
next_step <- function(question, text, button_id, button_label) {
  div(class = "next-box",
      div(div("Next step", class = "next-kicker"),
          div(question, class = "next-question"),
          p(text)),
      actionButton(button_id, button_label, class = "btn-primary"))
}

# Shared significance controls
settings_bar <- function(s) {
  div(class = "settings-bar",
      span("Significance", class = "settings-title"),
      numericInput(paste0("alpha_", s), "p value threshold", value = 0.05, min = 0, max = 1, step = 0.01, width = "150px"),
      checkboxInput(paste0("fdr_", s),
                    tooltip(span("FDR adjusted (Benjamini-Hochberg) \u24d8"),
                            "Corrects for running thousands of tests, so fewer results are significant by chance."),
                    value = FALSE),
      span("applies to plots, numbers and tables; FDR is adjusted over all analyses in the dataset", class = "settings-note"))
}

# "How to browse this page" box: one line, click to open numbered steps
browse_guide <- function(...) {
  tags$details(class = "browse",
               tags$summary("How to browse this page"),
               tags$ol(...))
}

# one row of buttons for the genes of interest, so they can be compared side by side
# the gene currently shown is highlighted
gene_chips <- function(prefix, genes_shown, current) {
  div(class = "chips", style = "margin: 0 0 10px 0;",
      span("Your genes:", class = "chips-label"),
      lapply(seq_along(genes_shown), function(i)
        actionLink(paste0(prefix, i), genes_shown[i],
                   class = paste("chip", if (identical(genes_shown[i], current)) "chip-active"))))
}

# "Key finding" box: the answer in plain words, shown before the plots
findings_box <- function(...) {
  div(class = "findings", div("Key finding", class = "findings-kicker"), ...)
}

# Home page navigation links
step_item <- function(n, title, question, link_id) {
  # everything goes in the label, otherwise actionLink treats the second part as an icon and moves it first
  actionLink(link_id, class = "stepper-item",
             label = tagList(div(n, class = "stepper-num"),
                             div(title, class = "stepper-title"),
                             div(question, class = "stepper-q")))
}


# ---- User interface ----
# App typography and CSS

app_font <- font_collection(font_google("Roboto", local = FALSE), "Helvetica Neue", "Arial", "sans-serif")

app_css <- "
  body { background: #FFFFFF; }
  .navbar { border-bottom: 3px solid #E07B39; }
  .navbar .nav-link.active { border-bottom: 2px solid #E07B39; }
  .page { max-width: 1200px; margin: 0 auto; padding: 0 24px 48px 24px; }
  body { color: #111827; font-size: 15px; line-height: 1.6; }
  h1, h2, h3, h4 { color: #1F3B57; font-weight: 600; }
  h3.section { font-size: 20px; border-bottom: 2px solid #DDE3EA; padding-bottom: 6px; margin: 34px 0 14px 0; }
  .muted { color: #4B5563; }
  a { color: #0B5E99; font-weight: 500; text-decoration: none; }
  a:hover { text-decoration: underline; }
  label, .control-label { font-weight: 600; color: #1F2937; }

  .progress-steps { display: flex; gap: 8px; margin: 18px 0 4px 0; }
  .pstep { flex: 1; padding: 8px 12px; border-radius: 999px; font-size: 14px; font-weight: 600;
           background: #F1F3F6; color: #6B7280; }
  .pstep .pnum { display: inline-block; width: 22px; height: 22px; line-height: 22px; text-align: center;
                 border-radius: 50%; background: #D1D5DB; color: white; margin-right: 8px; font-size: 12px; }
  .pstep.done { background: #E6F0F8; color: #1F3B57; }
  .pstep.done .pnum { background: #1F3B57; }
  .pstep.current { background: #1F3B57; color: white; }
  .pstep.current .pnum { background: #E07B39; }

  .next-box { display: flex; align-items: center; justify-content: space-between; gap: 20px;
              border: 1px solid #D6DEEA; border-radius: 16px; padding: 18px 22px; margin-top: 40px; background: linear-gradient(135deg, #E8F1FB 0%, #F3EEFB 100%); }
  .next-box p { margin: 0; color: #374151; }
  .next-kicker { color: #E07B39; font-weight: 700; font-size: 12px; letter-spacing: 1px; text-transform: uppercase; }
  .next-question { color: #1F3B57; font-weight: 600; font-size: 18px; margin: 2px 0 4px 0; }

  .hero { text-align: center; padding: 56px 20px 40px 20px;
          background: linear-gradient(135deg, #E8F1FB 0%, #F3EEFB 100%); border-bottom: 1px solid #E3E8F0; }
  .hero h1 { font-size: 40px; font-weight: 700; margin: 10px 0 8px 0; }
  .hero .lead { color: #374151; font-size: 17px; margin-bottom: 24px; }
  .hero .selectize-control { max-width: 580px; margin: 0 auto; text-align: left; }
  .hero .selectize-input { padding: 14px 18px; font-size: 16px; border-radius: 999px; border: 1px solid #CBD5E1;
                           box-shadow: 0 4px 14px rgba(31, 59, 87, 0.08); }
  .hero-badge { display: inline-block; background: white; color: #1F3B57; border-radius: 999px; padding: 4px 14px;
                font-size: 13px; font-weight: 600; box-shadow: 0 2px 8px rgba(31, 59, 87, 0.08); }
  .chips { margin-top: 16px; }
  .chips-label { color: #4B5563; font-size: 14px; margin-right: 6px; }
  .chip { display: inline-block; background: white; border: 1px solid #D6DEEA; border-radius: 999px; padding: 4px 14px;
          margin: 3px; font-style: italic; color: #1F3B57; font-weight: 600; }
  .chip-plain { font-style: normal; font-weight: 500; font-size: 14px; }
  .param-info { color: #6B7280; font-size: 13px; margin: -10px 0 8px 0; }
  .chip:hover { background: #1F3B57; color: white; text-decoration: none; }
  .chip-active { background: #1F3B57; color: white; border-color: #1F3B57; }

  .facts { display: flex; gap: 14px; margin: 26px 0 4px 0; flex-wrap: wrap; }
  .fact { flex: 1; min-width: 150px; background: #F7F9FC; border-radius: 14px; padding: 14px 18px; }
  .fact-num { font-size: 26px; font-weight: 700; color: #1F3B57; }
  .fact-lab { color: #4B5563; font-size: 14px; }

  .soft-card { background: white; border: 1px solid #E3E8F0; border-radius: 16px; padding: 22px 24px;
               box-shadow: 0 4px 16px rgba(31, 59, 87, 0.05); height: 100%; }
  .card-kicker { color: #E07B39; font-weight: 700; font-size: 13px; text-transform: uppercase; letter-spacing: 1px; margin-bottom: 8px; }
  .quote { background: #FFF6EF; border-left: 4px solid #E07B39; border-radius: 0 12px 12px 0; padding: 14px 18px;
           font-size: 16px; color: #1F2937; margin-top: 6px; }
  .quote em { font-style: italic; }
  .quote-source { text-align: right; color: #4B5563; font-size: 13px; margin-top: 6px; }
  .tick-list { list-style: none; padding-left: 0; margin: 0; }
  .tick-list li { padding: 4px 0 4px 26px; position: relative; }
  .tick-list li::before { content: '\\2713'; position: absolute; left: 0; color: #009E73; font-weight: 700; }

  .gene-card { display: block; border: 1px solid #E3E8F0; border-radius: 16px; padding: 18px 18px 14px 18px;
               background: white; color: inherit; transition: border-color 0.15s, box-shadow 0.15s; }
  .gene-card:hover { border-color: #9DB4CF; box-shadow: 0 8px 20px rgba(31, 59, 87, 0.12); transform: translateY(-2px); text-decoration: none; }
  .gene-card .symbol { font-style: italic; font-size: 24px; font-weight: 600; color: #1F3B57; line-height: 1.1; }
  .gene-card .ortholog { color: #6B7280; font-size: 13px; min-height: 20px; }
  .card-stats { display: flex; justify-content: space-between; margin: 14px 0 10px 0; }
  .card-stats .val { font-size: 22px; font-weight: 700; color: #111827; line-height: 1.1; }
  .card-stats .lab { font-size: 12px; color: #6B7280; }
  .sigbar { height: 8px; background: #EEF1F5; border-radius: 999px; overflow: hidden; }
  .sigbar div { height: 100%; background: #0072B2; border-radius: 999px; }
  .card-foot { display: flex; justify-content: space-between; font-size: 12px; color: #6B7280; margin-top: 6px; }
  .card-chance { font-size: 12px; color: #6B7280; margin-top: 2px; }
  .card-foot .view { color: #0B5E99; font-weight: 600; }

  .settings-bar { display: flex; align-items: center; gap: 22px; flex-wrap: wrap; background: #F5F7FA;
                  border: 1px solid #E3E8F0; border-radius: 14px; padding: 8px 18px; margin: 12px 0 4px 0; }
  .settings-bar .form-group, .settings-bar .shiny-input-container { margin-bottom: 0; }
  .settings-bar .control-label { font-size: 12px; margin-bottom: 2px; }
  .settings-bar .checkbox { margin: 14px 0 0 0; }
  .settings-title { font-weight: 700; color: #1F3B57; }
  .settings-note { color: #6B7280; font-size: 13px; margin-top: 14px; }

  .stepper { display: flex; gap: 0; margin-top: 10px; }
  .stepper-item { flex: 1; position: relative; padding: 0 16px 0 0; color: inherit; text-decoration: none; }
  .stepper-item:hover { text-decoration: none; }
  .stepper-item:hover .stepper-title { color: #0B5E99; }
  .stepper-item::before { content: ''; position: absolute; top: 17px; left: 40px; right: 8px; height: 2px; background: #DDE3EA; }
  .stepper-item:last-child::before { display: none; }
  .stepper-num { width: 36px; height: 36px; border-radius: 50%; background: #1F3B57; color: white; font-weight: 700;
                 text-align: center; line-height: 36px; margin-bottom: 10px; position: relative; }
  .stepper-title { font-weight: 700; font-size: 17px; color: #1F3B57; }
  .stepper-q { color: #4B5563; font-size: 14px; margin-top: 2px; }

  .page-title { padding: 24px 0 12px 0; border-bottom: 1px solid #DDE3EA; margin-bottom: 18px; }
  .page-title .kicker { color: #E07B39; font-size: 13px; font-weight: 700; text-transform: uppercase; letter-spacing: 1px; }
  .page-title h1 { font-size: 28px; margin: 2px 0 4px 0; }
  .page-title p { color: #374151; font-size: 16px; margin: 0; }

  .gene-header .symbol { font-style: italic; }
  .gene-header .ids { color: #374151; font-size: 15px; }
  .stat-tile { background: #F7F9FC; border-radius: 14px; padding: 12px 16px; }
  .stat-label { color: #4B5563; font-size: 14px; font-weight: 500; }
  .stat-value { color: #1F3B57; font-size: 28px; font-weight: 700; }
  .stat-note { color: #4B5563; font-size: 13px; margin-top: 2px; }
  .pill { display: inline-block; background: #E6F0F8; color: #0B4A75; border-radius: 12px;
          padding: 2px 10px; margin: 2px 4px 2px 0; font-size: 13px; }
  .pill.grey { background: #F0F2F5; color: #5B6B7B; }
  .section-menu { border-bottom: 1px solid #DDE3EA; margin: 18px 0 6px 0; padding-bottom: 8px; font-size: 14px; }
  .section-menu a { margin-right: 20px; color: #5B6B7B; text-decoration: none; }
  .section-menu a:hover { color: #1F3B57; }
  .status { border-left: 4px solid #009E73; background: #EEF7F2; border-radius: 0 12px 12px 0; padding: 10px 16px; margin-bottom: 14px; }
  .step-next { margin: 18px 0 6px 0; }
  #cl_steps { margin-top: 24px; }
  .bridge { color: #9A3412; font-style: italic; margin: 14px 0 0 0; }
  .takeaway { background: #FFF5F2; border-left: 4px solid #CB181D; border-radius: 0 12px 12px 0; padding: 10px 16px; margin: 10px 0; }
  .status.grey { border-left-color: #B8C2CC; background: #F5F7FA; }
  .browse { background: #FFF6EF; border: 1px solid #F6D3BC; border-left: 5px solid #E07B39; border-radius: 0 14px 14px 0;
            padding: 10px 18px; margin: 14px 0 6px 0; }
  .browse summary { cursor: pointer; font-weight: 700; color: #B4541A; }
  .browse summary:hover { color: #8A3F12; }
  .browse ol { margin: 10px 0 4px 0; padding-left: 22px; }
  .browse li { margin-bottom: 4px; }
  .findings { background: #EEF5FB; border-left: 5px solid #0072B2; border-radius: 0 14px 14px 0;
              padding: 12px 18px; margin: 16px 0; font-size: 16px; }
  .findings-kicker { color: #0072B2; font-weight: 700; font-size: 12px; letter-spacing: 1px; text-transform: uppercase; }
  .findings p, .findings ul { margin: 4px 0 0 0; }
  .card-top { font-size: 12px; color: #374151; margin-top: 6px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  .footer { color: #4B5563; font-size: 13px; border-top: 1px solid #DDE3EA; margin-top: 40px; padding-top: 12px; }
"

ui <- page_navbar(
  id = "tabs",
  title = "IMPC Phenotype Explorer",
  fillable = FALSE,
  theme = bs_theme(version = 5,
                   bg = "#FFFFFF", fg = "#111827",
                   primary = navy, secondary = "#5B6B7B",
                   base_font = app_font, heading_font = app_font,
                   font_scale = 1,
                   "navbar-bg" = navy),
  header = tags$head(tags$style(HTML(app_css))),

  # home page
  nav_panel("Home", value = "home",
    # welcome banner with the gene search
    div(class = "hero",
        div("DCDM 7BBG1003 \u00b7 Group 10", class = "hero-badge"),
        h1("IMPC Phenotype Explorer"),
        p("See what happens when each of your genes is knocked out, how it compares with other genes, and how it relates to humans.", class = "lead"),
        selectizeInput("home_gene", NULL, choices = NULL, width = "100%"),
        div(class = "chips", span("Your genes:", class = "chips-label"),
            lapply(seq_along(query_genes), function(i)
              actionLink(paste0("ex_gene_", i), query_genes[i], class = "chip")))),

    div(class = "page",
      # the dataset in numbers
      div(class = "facts",
          div(class = "fact", div(format(length(unique(dat$gene_symbol)), big.mark = ","), class = "fact-num"), div("knockout genes", class = "fact-lab")),
          div(class = "fact", div(format(length(unique(dat$parameter_id)), big.mark = ","), class = "fact-num"), div("distinct phenotyping parameters", class = "fact-lab")),
          div(class = "fact", div(format(nrow(dat), big.mark = ","), class = "fact-num"), div("statistical tests", class = "fact-lab")),
          div(class = "fact", div(length(query_genes), class = "fact-num"), div("genes of interest", class = "fact-lab"))),

      # about the impc and this project
      h3("About this project", class = "section"),
      layout_column_wrap(width = 1/2,
        div(class = "soft-card",
            div("The IMPC", class = "card-kicker"),
            p("Many mammalian genes remain incompletely characterised. The International Mouse Phenotyping
               Consortium (IMPC) systematically generates knockout mouse lines and runs a standardised set of
               phenotyping tests on each, from body weight to blood chemistry, so that genotype-phenotype
               associations and links to human disease can be studied."),
            div(class = "quote",
                "Its mission is to create ",
                em("\u201ca comprehensive catalogue of mammalian gene function that is freely available for researchers.\u201d")),
            div(class = "quote-source", "\u2014 ",
                a("International Mouse Phenotyping Consortium", href = "https://www.mousephenotype.org/about-impc/", target = "_blank"))),
        div(class = "soft-card",
            div("This project", class = "card-kicker"),
            p("Our collaborator is studying 5 genes and asked us to make the Group 10 subset of the IMPC data easy to explore.
               We cleaned the data, stored it in a MySQL database and built this app on top of it."),
            tags$ul(class = "tick-list",
              tags$li("see every phenotype tested for a gene"),
              tags$li("compare all genes for one phenotype"),
              tags$li("find genes with similar phenotype patterns"),
              tags$li("check human and macaque homologs of new genes")))),

      h3("Your genes of interest", class = "section"),
      uiOutput("geneCards"),
      # what the numbers on the cards mean, so they are not misread
      tags$details(class = "browse", style = "margin-top: 14px;",
        tags$summary("How to read these numbers"),
        tags$ul(
          tags$li(strong("significant: "), "tests where the knockout mice differed from normal mice (p < 0.05). This is evidence of an effect, not its size."),
          tags$li(strong("expected by chance: "), "about 1 in 20 tests pass p < 0.05 by luck, so compare the count with this. A single significant result can still be biologically important."),
          tags$li(strong("systems: "), "body-system groups (blood, skeleton, eye...) with at least one significant association."),
          tags$li(strong("diseases: "), "human diseases linked to the gene. 0 means none recorded, not that the gene is unimportant."),
          tags$li(strong("not significant "), "does not prove there is no effect; the test may not have had enough mice."))),

      h3("How to use it", class = "section"),
      p("Follow the steps in order. Each page ends with a Next step button that carries your gene over.", class = "muted"),
      div(class = "stepper",
        step_item(1, "Gene", "What does knocking this gene out do?", "go_gene"),
        step_item(2, "Phenotype", "How does this association compare across genes?", "go_param"),
        step_item(3, "Clusters", "Which genes behave the same way?", "go_cluster"),
        step_item(4, "Homology", "Does it matter for humans?", "go_hom")),

      div(class = "footer",
          "Data: Group 10 subset of the ", a("International Mouse Phenotyping Consortium", href = "https://www.mousephenotype.org", target = "_blank"),
          " (Groza et al., 2023). Methods and references are on the About page. ", paste("Data source:", data_source)))),

  # page 1: gene (request 1)
  nav_panel("Gene", value = "gene",
    div(class = "page",
      progress_bar(1),
      page_title("Step 1 \u00b7 request 1", "Gene",
                 "Pick a knockout gene to see every phenotype it was tested for, which body systems show significant associations, and how it links to human disease."),
      browse_guide(
        tags$li("Pick a gene in the box below (the genes of interest are at the top), or arrive here from the Home page."),
        tags$li("Read the three numbers and the blue labels: which body systems had a significant result."),
        tags$li("Use the links under the gene name (Phenotypes, All results, Diseases, Homologs) to jump down the page."),
        tags$li("In the plot, each point is one test; blue triangles past the dashed line are significant. Change the threshold or tick FDR in the grey bar."),
        tags$li("In the table, click a row to open that phenotype, click a column name to sort, or use Search."),
        tags$li("At the bottom, press the Next step button to compare this gene with every other gene.")),
      settings_bar("g"),
      div(style = "padding-top: 6px;",
          selectizeInput("gene", NULL, choices = NULL, width = "360px")),
      uiOutput("geneChips"),
      uiOutput("geneHeader"),
      uiOutput("geneTiles"),
      uiOutput("geneFindings"),
      div(class = "section-menu",
          a("Phenotypes", href = "#sec-plot"), a("All results", href = "#sec-table"),
          a("Diseases", href = "#sec-related"), a("Homologs", href = "#sec-related")),
      h3("Phenotypes tested", class = "section", id = "sec-plot"),
      p("Each point is one test. Blue triangles are significant. Click a row in the table below to open that phenotype.", class = "muted"),
      plotOutput("genePlot", height = "520px"),
      h3("All results", class = "section", id = "sec-table"),
      DTOutput("geneTable"),
      p("Click a row to open that phenotype. Click a column name to sort, or use Search to filter.", class = "muted"),
      downloadButton("geneDownload", "Download CSV", class = "btn-sm btn-outline-secondary"),
      div(id = "sec-related",
          fluidRow(
            column(6, h3("Human diseases", class = "section"), uiOutput("diseaseTable")),
            column(6, h3("Human and macaque homologs", class = "section"), uiOutput("geneHomTable")))),
      next_step("How does this association compare across genes?",
                "Open this gene's strongest phenotype and compare it with every other gene tested for it.",
                "next_gene", "Compare with other genes \u2192"))),

  # page 2: phenotype (request 2)
  nav_panel("Phenotype", value = "phenotype",
    div(class = "page",
      progress_bar(2),
      page_title("Step 2 \u00b7 request 2", "Phenotype explorer",
                 "Compare all knockout genes for one selected phenotype."),
      browse_guide(
        tags$li("Pick a phenotype (one measurement), or narrow the list first by body system."),
        tags$li("The summary shows how many genes were significant and where your genes rank."),
        tags$li("In the plot, genes are ranked from strongest (left) to weakest; circled points are your genes."),
        tags$li("In the table, click a row to open that gene, or 'open' for its IMPC page.")),

      # selection: body system and phenotype side by side, procedure as small text underneath
      fluidRow(
        column(4, selectInput("group", "Body system", choices = c("All body systems" = "all", group_names))),
        column(8, selectizeInput("param", "Phenotype", choices = NULL, width = "100%"),
               uiOutput("paramInfo"))),
      tags$details(class = "browse", style = "margin-top: 0;",
        tags$summary("Suggested phenotypes for your genes"),
        uiOutput("paramShortcuts")),
      settings_bar("p"),

      # summary: three numbers and where the genes of interest rank
      uiOutput("paramFindings"),

      h3("Phenotype associations across genes", class = "section"),
      plotOutput("paramPlot", height = "480px"),
      h3("All genes tested", class = "section"),
      DTOutput("paramTable"),
      p("Click a row to open that gene. Rank 1 is the strongest result. Highlighted rows are significant.", class = "muted"),
      downloadButton("paramDownload", "Download CSV", class = "btn-sm btn-outline-secondary"),
      next_step("Which genes behave the same way overall?",
                "One phenotype is only part of the picture. Cluster genes on all their phenotypes to find genes with a similar pattern.",
                "next_param", "Find similar genes \u2192"))),

  # page 3: clusters (request 3)
  nav_panel("Clusters", value = "clusters",
    div(class = "page",
      progress_bar(3),
      page_title("Step 3 \u00b7 request 3", "Clusters",
                 "Group genes with similar patterns of phenotype evidence. Clustering uses raw -log10(p) scores; the FDR option does not apply here."),
      browse_guide(
        tags$li("Tick the parameter groups to compare. Groups with a high % are tested in most genes."),
        tags$li("Choose the number of clusters and press Update clusters. Nothing changes until you press it."),
        tags$li("The results open one step at a time. Read each one, then press the button at the bottom to go to the next (or click a step name)."),
        tags$li("1 how many clusters, 2 what each cluster means, 3 which genes are in it, 4 how separate they are, 5 where your genes are.")),
      checkboxGroupInput("cl_groups", "Body systems to compare (% of genes tested)", inline = TRUE,
                         choiceNames = paste0(names(coverage), " (", round(100 * coverage), "%)"),
                         choiceValues = names(coverage), selected = default_groups),
      fluidRow(
        column(5, sliderInput("k", "Number of clusters", min = 2, max = 8, value = 4)),
        column(3, br(), actionButton("run", "Update clusters", class = "btn-primary"))),
      # rarely changed, so folded away
      tags$details(class = "browse", style = "margin-top: 0;",
        tags$summary("Advanced settings"),
        fluidRow(
          column(4, numericInput("min_tests", "Minimum analyses per gene", value = 10, min = 1)),
          column(4, numericInput("cap", "Cap scores at -log10(p) =", value = 5, min = 1))),
        p("Genes with fewer analyses are left out; very small p-values are capped so one extreme result
           does not dominate the clustering.", class = "muted")),
      # warns when the ticks or settings no longer match the clusters shown
      uiOutput("clusterStale"),
      p("Ticking more groups means fewer genes are tested in all of them, so fewer genes are clustered.", class = "muted"),
      p(textOutput("clusterInfo"), class = "muted"),
      uiOutput("clusterFindings"),
      # one result at a time: each step ends with a button that opens the next
      navset_pill(id = "cl_steps",
        nav_panel("1. How many clusters?", value = "s1",
          p("Each point is one possible number of clusters. Higher = genes sit more clearly in their own group. Orange is the current choice.", class = "muted"),
          fluidRow(column(7, plotOutput("silPlot", height = "320px")),
                   column(5, uiOutput("silNote"))),
          actionButton("cl_next1", "Next: what does each cluster look like? \u2192", class = "btn-primary step-next")),
        nav_panel("2. What each cluster means", value = "s2",
          p("Each row is a cluster, each column a body system. The number is the average score, -log10(p): darker red = stronger evidence.
             Your genes are shown underneath so you can compare them with their cluster.", class = "muted"),
          plotOutput("profilePlot", height = "auto"),
          uiOutput("profileNote"),
          actionButton("cl_next2", "Next: which genes are in each cluster? \u2192", class = "btn-primary step-next")),
        nav_panel("3. Genes in each cluster", value = "s3",
          p("One row per gene, grouped by cluster. The number in each box is the gene's best score in that body system:
             darker red = stronger evidence, empty white = no evidence. Genes of interest are outlined in black and marked *.", class = "muted"),
          sliderInput("heat_n", "Genes shown (highest total scores, plus your genes)", min = 10, max = 60, value = 25, step = 5),
          plotOutput("heatmap", height = "auto"),
          actionButton("cl_next3", "Next: how separate are the clusters? \u2192", class = "btn-primary step-next")),
        nav_panel("4. How separate?", value = "s4",
          p("Each point is a gene, coloured by cluster. Genes close together have similar patterns. Circled = genes of interest.", class = "muted"),
          plotOutput("pcaPlot", height = "420px"),
          uiOutput("pcaNote"),
          actionButton("cl_next4", "Finally: where did your genes land? \u2192", class = "btn-primary step-next")),
        nav_panel("5. Your genes", value = "s5",
          tableOutput("clusterTable"),
          downloadButton("clusterDownload", "Download cluster assignments", class = "btn-sm btn-outline-secondary"))),
      next_step("Does it matter for humans?",
                "Check how closely the genes the collaborator plans to knock out match their human and macaque versions.",
                "next_cluster", "Check homology \u2192"))),

  # page 4: homology (bespoke task)
  nav_panel("Homology", value = "homology",
    div(class = "page",
      progress_bar(4),
      page_title("Step 4 \u00b7 bespoke task", "Homology",
                 "Pick a gene the collaborator plans to knock out to see its human and macaque homologs and whether it is already in our data."),
      browse_guide(
        tags$li("Pick a mouse gene from the collaborator's list, and a species if you only want human or macaque."),
        tags$li("The green box means the gene is already in our phenotype data; click the link to open its Gene page."),
        tags$li("In the plot, the boxes show what % identity is typical; the orange points are the chosen gene. Higher than the box means unusually well conserved."),
        tags$li("The table gives the details: homolog name, type (for example one-to-one) and % identity."),
        tags$li("Press the Next step button to go back and investigate another gene.")),
      fluidRow(
        column(6, selectizeInput("hom_gene", "Mouse gene", choices = NULL, width = "100%")),
        column(6, selectInput("hom_species", "Species", choices = c("all", species_names)))),
      uiOutput("homChips"),
      uiOutput("homStatus"),
      h3("Protein identity: this gene compared with all homologs", class = "section"),
      p("Boxes show the spread of % identity for all homologs in the data; orange points are the chosen gene's homologs.", class = "muted"),
      plotOutput("homPlot", height = "380px"),
      h3("Homolog details", class = "section"),
      DTOutput("homTable"),
      p("% identity is how much of the protein sequence matches the mouse gene; higher means more similar.", class = "muted"),
      next_step("Investigate another gene",
                "Go back to the start and search for the next gene, or open one of the genes of interest.",
                "next_hom", "Back to gene search \u2192"))),

  # about & methods
  nav_panel("About", value = "about",
    div(class = "page",
      page_title(NULL, "About this app", "What it answers, how to read the results, and where the data comes from."),

      h3("What this app answers", class = "section"),
      p("This app was built for our collaborator to explore what happens when mouse genes are knocked out,
         focusing on five genes of interest (", em(paste(query_genes, collapse = ", ")), ")."),
      tags$table(class = "table", style = "max-width: 900px;",
        tags$thead(tags$tr(tags$th("Your question"), tags$th("Page"))),
        tags$tbody(
          tags$tr(tags$td("Which phenotypes change when this gene is knocked out?"), tags$td("Gene")),
          tags$tr(tags$td("How does this gene compare with all other genes for one phenotype?"), tags$td("Phenotype")),
          tags$tr(tags$td("Which genes show a similar overall pattern of phenotypes?"), tags$td("Clusters")),
          tags$tr(tags$td("How similar are the genes I plan to knock out to their human and macaque versions,
                           and are they already in the data?"), tags$td("Homology")))),

      h3("How to read the results", class = "section"),
      tags$ul(
        tags$li(strong("Significant "), "means the knockout mice differed from normal mice in that test (p < 0.05 by default).
                It is evidence of an association, not a measure of how large or important the effect is."),
        tags$li(strong("Chance findings: "), "about 1 in 20 tests pass p < 0.05 by luck, so each gene shows how many significant
                results would be expected by chance. Tick FDR to correct for the many tests done."),
        tags$li(strong("Not significant "), "does not prove there is no effect; a test may have had too few mice."),
        tags$li(strong("Scores "), "on the plots are -log10(p): higher means stronger evidence (0.05 = 1.3, 0.001 = 3)."),
        tags$li(strong("Clusters "), "group genes with similar patterns of evidence across body systems. Genes in the same
                cluster may share a pathway, but this needs testing."),
        tags$li(strong("Homology: "), "shows how closely each mouse gene's protein sequence matches its human and macaque
                homologs. Conservation is consistent with, but does not establish, the same function or relevance to human disease.")),

      h3("Where the data comes from", class = "section"),
      p("The data is the Group 10 subset of the International Mouse Phenotyping Consortium (IMPC), which generates and
         phenotypes knockout mouse lines and shares the results openly (",
        a("mousephenotype.org", href = "https://www.mousephenotype.org", target = "_blank"), "; Groza et al., 2023).
         Human disease links come from the disease association file and homology from Ensembl."),
      p("We cleaned the data and stored it in a normalised MySQL database, which this app reads directly. Each analysis is one statistical test of one
         gene for one phenotype parameter. ", paste0(format(nrow(dat), big.mark = ","), " analyses are used in this app;"),
        " analyses with no p-value or no linked phenotype parameter cannot be plotted and are left out",
        if (n_removed > 0) paste0(", and ", n_removed, " with invalid p-values were removed by the app's checks"), "."),

      h3("Methods (technical details)", class = "section"),
      tags$ul(
        tags$li("Score = -log10(p). p = 0 is plotted at the smallest p above 0; tables keep the original value."),
        tags$li("FDR (Benjamini & Hochberg, 1995) is calculated once over all analyses in the dataset (all genes and phenotypes
                 together), not per gene. When FDR is ticked, plots, threshold line, summary numbers and tables all use it."),
        tags$li("Clustering: strongest score per gene and parameter group, capped; only genes tested in all chosen groups;
                 Euclidean distance and Ward's method (ward.D2, Ward 1963); silhouette width (Rousseeuw, 1987) to help choose
                 the number of clusters; PCA of the same matrix for a 2D view."),
        tags$li("Human orthologs are taken from the Ensembl homology data, using the disease file's human gene where available."),
        tags$li("Phenotype page: when a gene was tested more than once for the same phenotype (e.g. by sex or centre),
                 the lowest p-value is shown, so each gene appears once."),
        tags$li("Clustering uses raw -log10(p) scores; the FDR option on the Gene and Phenotype pages does not apply to it.")),

      h3("Limitations", class = "section"),
      tags$ul(
        tags$li("Scores show statistical evidence, not effect size or biological severity."),
        tags$li("Clustering uses the strongest score per group, so genes with more tests have more chances of one extreme score."),
        tags$li("PCA uses the same matrix as the clustering, so it is a complementary view, not an independent validation."),
        tags$li("Homology records were linked to MGI IDs by gene symbol; ambiguous symbols were left unlinked."),
        tags$li("Keeping the lowest p-value per gene on the Phenotype page favours genes tested more often for that phenotype.")),

      h3("References", class = "section"),
      tags$ul(
        tags$li("Benjamini, Y. and Hochberg, Y. (1995) Controlling the false discovery rate. J R Stat Soc B, 57, 289-300."),
        tags$li("Groza, T. et al. (2023) The International Mouse Phenotyping Consortium: comprehensive knockout phenotyping
                 underpinning the study of human disease. Nucleic Acids Res, 51(D1), D1038-D1045."),
        tags$li("Rousseeuw, P.J. (1987) Silhouettes: a graphical aid to the interpretation and validation of cluster analysis.
                 J Comput Appl Math, 20, 53-65."),
        tags$li("Ward, J.H. (1963) Hierarchical grouping to optimize an objective function. J Am Stat Assoc, 58, 236-244."))))
)


# ---- Server ----

server <- function(input, output, session) {

  # shared parts

  # long dropdowns are filled on the server, otherwise the page is slow to load
  updateSelectizeInput(session, "gene", choices = genes, server = TRUE)
  updateSelectizeInput(session, "hom_gene", choices = c(intersect(query_genes, hom_genes), hom_genes), server = TRUE)

  # significance settings: one value used everywhere, changed from either page
  settings <- reactiveValues(alpha = 0.05, fdr = FALSE)
  observeEvent(input$alpha_g, { settings$alpha <- input$alpha_g; updateNumericInput(session, "alpha_p", value = input$alpha_g) })
  observeEvent(input$alpha_p, { settings$alpha <- input$alpha_p; updateNumericInput(session, "alpha_g", value = input$alpha_p) })
  observeEvent(input$fdr_g, { settings$fdr <- input$fdr_g; updateCheckboxInput(session, "fdr_p", value = input$fdr_g) })
  observeEvent(input$fdr_p, { settings$fdr <- input$fdr_p; updateCheckboxInput(session, "fdr_g", value = input$fdr_p) })

  # label each test significant or not, using raw or fdr adjusted p
  add_sig <- function(d) {
    alpha <- settings$alpha
    validate(need(!is.na(alpha) && alpha > 0 && alpha <= 1, "enter a threshold between 0 and 1"))
    p <- if (settings$fdr) d$padj else d$pvalue
    d$sig <- ifelse(p < alpha, "significant", "not significant")
    d$plot_score <- if (settings$fdr) d$score_adj else d$score
    d
  }
  axis_label <- function() if (settings$fdr) "-log10(FDR adjusted p)" else "-log10(p value)"


  # home page

  # gene search box: starts empty with a hint, choosing a gene opens its page
  updateSelectizeInput(session, "home_gene", choices = c("", genes), selected = "", server = TRUE,
                       options = list(placeholder = "Search a knockout gene, e.g. Aqp11"))
  # genes of interest as buttons on the Gene and Homology pages
  hom_query <- intersect(query_genes, hom_genes)
  output$geneChips <- renderUI(gene_chips("gene_pick_", query_genes, input$gene))
  output$homChips <- renderUI(gene_chips("hom_pick_", hom_query, input$hom_gene))
  lapply(seq_along(query_genes), function(i) {
    observeEvent(input[[paste0("gene_pick_", i)]], {
      updateSelectizeInput(session, "gene", choices = genes, selected = query_genes[i], server = TRUE)
    })
  })
  lapply(seq_along(hom_query), function(i) {
    observeEvent(input[[paste0("hom_pick_", i)]], {
      updateSelectizeInput(session, "hom_gene", choices = c(hom_query, setdiff(hom_genes, hom_query)),
                           selected = hom_query[i], server = TRUE)
    })
  })

  open_gene <- function(g) {
    updateSelectizeInput(session, "gene", choices = genes, selected = g, server = TRUE)
    nav_select("tabs", "gene")
  }
  observeEvent(input$home_gene, ignoreInit = TRUE, {
    if (isTruthy(input$home_gene)) open_gene(input$home_gene)
  })

  # links under the search box and on the gene cards
  lapply(seq_along(query_genes), function(i) {
    observeEvent(input[[paste0("ex_gene_", i)]], open_gene(query_genes[i]))
    observeEvent(input[[paste0("open_gene_", i)]], open_gene(query_genes[i]))
  })

  # "open" links in how the app works
  observeEvent(input$go_gene, nav_select("tabs", "gene"))
  observeEvent(input$go_param, nav_select("tabs", "phenotype"))
  observeEvent(input$go_cluster, nav_select("tabs", "clusters"))
  observeEvent(input$go_hom, nav_select("tabs", "homology"))

  # "next step" buttons at the bottom of each page
  # gene -> its strongest phenotype on the phenotype page
  observeEvent(input$next_gene, {
    top <- gene_data()$parameter_id[1]
    updateSelectInput(session, "group", selected = "all")
    updateSelectizeInput(session, "param", choices = param_list, selected = top, server = TRUE)
    nav_select("tabs", "phenotype")
  })
  # phenotype -> clusters
  observeEvent(input$next_param, nav_select("tabs", "clusters"))
  # clusters -> homology, keeping the current gene if it is in the homology list
  observeEvent(input$next_cluster, {
    if (isTRUE(input$gene %in% hom_genes)) {
      updateSelectizeInput(session, "hom_gene", choices = hom_genes, selected = input$gene, server = TRUE)
    }
    nav_select("tabs", "homology")
  })
  # homology -> back to the search
  observeEvent(input$next_hom, nav_select("tabs", "home"))


  # one card per gene of interest: three key numbers and a bar of % significant tests
  # the whole card is a link to the gene page
  output$geneCards <- renderUI({
    cards <- lapply(seq_along(query_genes), function(i) {
      g <- query_genes[i]
      d <- add_sig(dat[dat$gene_symbol == g, ])
      hs <- human_symbol_of(mgi_of[g])
      n_sig <- sum(d$sig == "significant")
      dg <- merge(d[d$sig == "significant", c("parameter_id", "sig")], groups, by = "parameter_id")
      n_sys <- length(unique(dg$group_name))
      n_dis <- length(unique(disease$disease_name[disease$gene_symbol %in% g]))
      pct <- if (nrow(d)) round(100 * n_sig / nrow(d)) else 0
      actionLink(paste0("open_gene_", i), class = "gene-card", label = tagList(
        div(g, class = "symbol"),
        div(if (length(hs)) paste("human", hs[1]) else "\u00a0", class = "ortholog"),
        div(class = "card-stats",
            div(div(n_sig, class = "val"), div("significant", class = "lab")),
            div(div(n_sys, class = "val"), div(if (n_sys == 1) "system" else "systems", class = "lab")),
            div(div(n_dis, class = "val"), div(if (n_dis == 1) "disease" else "diseases", class = "lab"))),
        div(class = "sigbar", div(style = paste0("width: ", pct, "%;"))),
        div(class = "card-foot", span(paste0(pct, "% of ", nrow(d), " tests")), span("View \u2192", class = "view")),
        if (n_sig > 0) div(paste("Top:", d$parameter_name[which.min(d$pvalue)]), class = "card-top"),
        div(class = "card-top", {
          dn <- sort(unique(na.omit(disease$disease_name[disease$gene_symbol %in% g])))
          if (length(dn)) paste0("Disease: ", dn[1], if (length(dn) > 1) paste0(" (+", length(dn) - 1, ")"))
          else "No known disease link"
        }),
        if (!settings$fdr) div(paste0("~", round(nrow(d) * settings$alpha), " expected by chance"), class = "card-chance")))
    })
    do.call(layout_column_wrap, c(list(width = 1/5), cards))
  })


  # tab 1: one gene, all phenotypes (request 1)

  gene_data <- reactive({
    req(input$gene)
    d <- add_sig(dat[dat$gene_symbol == input$gene, ])
    validate(need(nrow(d) > 0, "no analyses for this gene"))
    d[order(d$pvalue), ]
  })

  # gene header like ensembl / impc: symbol, ortholog, ids and links
  # what the gene is already linked to, from the Disease Ontology data stored in the database
  known_diseases <- function(g) {
    dn <- sort(unique(na.omit(disease$disease_name[disease$gene_symbol %in% g])))
    if (length(dn) == 0)
      return(p(class = "ids", strong("Known disease associations: "), "none recorded in the Disease Ontology data"))
    p(class = "ids", strong("Known disease associations: "), paste(head(dn, 3), collapse = "; "),
      if (length(dn) > 3) paste0(" and ", length(dn) - 3, " more (see Human diseases below)"))
  }

  output$geneHeader <- renderUI({
    req(input$gene)
    mgi <- mgi_of[input$gene]
    hs <- human_symbol_of(mgi)
    div(class = "gene-header",
        div("Gene", class = "muted", style = "font-size: 13px;"),
        h1(span(input$gene, class = "symbol"), style = "font-size: 30px; margin: 0;"),
        p(class = "ids",
          if (length(hs)) paste("human ortholog", hs[1], "\u00b7 "), mgi_link(mgi), " \u00b7 ", impc_link(mgi)),
        p(class = "ids", "More: ", ensembl_link(input$gene), " \u00b7 ", ncbi_link(input$gene),
          " \u00b7 ", pubmed_link(input$gene)),
        known_diseases(input$gene))
  })

  # three summary numbers, then the affected systems as labels
  output$geneTiles <- renderUI({
    d <- gene_data()
    dg <- merge(d[, c("parameter_id", "sig")], groups, by = "parameter_id")
    sig_groups <- sort(unique(dg$group_name[dg$sig == "significant"]))
    tested <- sort(unique(dg$group_name))
    n_dis <- length(unique(disease$disease_name[disease$gene_symbol %in% input$gene]))
    tagList(
      layout_column_wrap(width = 1/3,
        stat_tile("Significant tests", paste(sum(d$sig == "significant"), "of", nrow(d)),
                  if (settings$fdr) "after FDR correction for the many tests done"
                  else paste0("about ", round(nrow(d) * settings$alpha), " would be expected by chance alone")),
        stat_tile("Systems with significant associations", paste(length(sig_groups), "of", length(tested), "tested"),
                  "body-system groups with at least one significant test"),
        stat_tile("Linked human diseases", n_dis,
                  "human diseases associated with this gene")),
      div(style = "margin-top: 12px;",
          span("Significant: ", class = "muted"),
          if (length(sig_groups)) lapply(sig_groups, span, class = "pill") else span("none", class = "muted"),
          br(),
          span("No significant association detected: ", class = "muted"),
          lapply(setdiff(tested, sig_groups), span, class = "pill grey")))
  })

  # key finding for the gene: how many significant results, compared with chance, in which systems, strongest result
  output$geneFindings <- renderUI({
    d <- gene_data()
    sig <- d[d$sig == "significant", ]
    expected <- round(nrow(d) * settings$alpha)
    if (nrow(sig) == 0) {
      return(findings_box(p("No significant associations were found for ", em(input$gene), " in ", nrow(d), " tests.
                            This does not prove the knockout has no effect.")))
    }
    # short: the strongest association, then the count compared with chance (the systems are already shown as labels)
    findings_box(p(HTML(paste0(
      "The strongest association for <em>", input$gene, "</em> was <strong>", sig$parameter_name[1], "</strong> (p = ",
      signif(sig$pvalue[1], 2), if (settings$fdr) paste0(", FDR p = ", signif(sig$padj[1], 2)), "). ",
      nrow(sig), " of ", nrow(d), " tests were significant",
      if (!settings$fdr) paste0(" (about ", expected, " expected by chance)"), ".",
      if (!settings$fdr && nrow(sig) <= expected)
        " This is close to what chance alone would give; try ticking FDR."))))
  })

  # one point per test, grouped by procedure, the 12 strongest are labelled
  output$genePlot <- renderPlot({
    d <- gene_data()
    top <- head(d[d$sig == "significant", ], 12)
    ggplot(d, aes(x = plot_score, y = procedure_name, colour = sig, shape = sig)) +
      geom_point(size = 2.8, alpha = 0.85) +
      geom_vline(xintercept = -log10(settings$alpha), linetype = "dashed", colour = threshold_colour) +
      geom_text_repel(data = top, aes(label = parameter_name), size = 3.3, colour = "black", max.overlaps = Inf, seed = 1) +
      scale_colour_manual(values = sig_colours) +
      scale_shape_manual(values = c("significant" = 17, "not significant" = 16)) +
      labs(title = paste("Phenotypes tested in", input$gene, "knockout mice"),
           x = axis_label(), y = NULL, colour = NULL, shape = NULL) +
      theme_app()
  })

  gene_cols <- c("analysis_id", "parameter_id", "parameter_name", "procedure_name", "pvalue", "padj", "sig")
  # every test for this gene: plain column names, rounded p values, significant rows highlighted
  # (the download still has analysis_id and the full values)
  output$geneTable <- renderDT({
    d <- gene_data()
    tab <- data.frame(Phenotype = d$parameter_name,
                      Procedure = d$procedure_name,
                      "p value" = signif(d$pvalue, 3),
                      "FDR p" = signif(d$padj, 3),
                      Result = d$sig,
                      check.names = FALSE)
    formatStyle(
      datatable(tab, rownames = FALSE, selection = "single",
                options = list(pageLength = 10, dom = "ftip")),
      "Result", target = "row",
      backgroundColor = styleEqual("significant", "#E6F0F8"),
      fontWeight = styleEqual("significant", "bold"))
  })
  output$geneDownload <- downloadHandler(
    filename = function() paste0(input$gene, "_phenotypes.csv"),
    content = function(file) write.csv(gene_data()[, gene_cols], file, row.names = FALSE))

  # click a phenotype -> open it in the phenotype tab
  observeEvent(input$geneTable_rows_selected, {
    updateSelectInput(session, "group", selected = "all")
    updateSelectizeInput(session, "param", choices = param_list,
                         selected = gene_data()$parameter_id[input$geneTable_rows_selected], server = TRUE)
    nav_select("tabs", "phenotype")
  })

  # each disease links to its Disease Ontology page and to PubMed papers on this gene and disease
  # a small html table (header + rows), used for the diseases and homologs on the gene page
  small_table <- function(header, rows) {
    tags$table(class = "table table-sm",
      tags$thead(tags$tr(lapply(header, tags$th))),
      tags$tbody(lapply(rows, function(r) tags$tr(lapply(r, tags$td)))))
  }

  # diseases: a plain sentence when there are none, otherwise a table with links
  output$diseaseTable <- renderUI({
    d <- unique(disease[disease$gene_symbol %in% input$gene, c("human_symbol", "doid", "disease_name")])
    if (nrow(d) == 0) return(p(class = "muted", "No human disease associations recorded for ", em(input$gene), "."))
    small_table(c("Disease", "Disease ID", "Papers"),
      lapply(seq_len(nrow(d)), function(i) list(
        d$disease_name[i],
        a(d$doid[i], href = paste0("https://disease-ontology.org/?id=", d$doid[i]), target = "_blank"),
        a("PubMed", target = "_blank",
          href = paste0("https://pubmed.ncbi.nlm.nih.gov/?term=", URLencode(input$gene, reserved = TRUE), "+",
                        URLencode(d$disease_name[i], reserved = TRUE))))))
  })

  # homologs: plain column names, and say when a species has none
  output$geneHomTable <- renderUI({
    h <- homology[homology$mgi_id %in% mgi_of[input$gene] & !is.na(homology$species), ]
    if (nrow(h) == 0) return(p(class = "muted", "No human or macaque homologs recorded for ", em(input$gene), "."))
    missing <- setdiff(species_names, h$species)
    tagList(
      small_table(c("Species", "Homolog", "Type", "Sequence identity (%)"),
        lapply(seq_len(nrow(h)), function(i) list(h$species[i], h$homolog_symbol[i],
                                                  type_label(h$homology_type[i]), round(h$percent_identity[i], 1)))),
      if (length(missing)) p(class = "muted", "No ", paste(missing, collapse = " or "), " homolog recorded in this dataset."))
  })


  # tab 2: one phenotype, all genes (request 2)

  # shorten the phenotype list to one group, keeping the current choice if possible
  observeEvent(input$group, {
    if (input$group == "all") {
      choices <- param_list
    } else {
      ids <- groups$parameter_id[groups$group_name %in% input$group]
      choices <- param_list[param_list %in% ids]
    }
    keep <- isolate(input$param)
    updateSelectizeInput(session, "param", choices = choices, server = TRUE,
                         selected = if (isTRUE(keep %in% choices)) keep else choices[1])
  })

  param_data <- reactive({
    req(input$param)
    d <- add_sig(dat[dat$parameter_id == input$param, ])
    # if a gene was tested twice keep the lowest p, so each gene is one point
    d <- d[order(d$pvalue), ]
    d <- d[!duplicated(d$gene_symbol), ]
    d$rank <- seq_len(nrow(d))
    d
  })

  # what the chosen phenotype is: its procedure and body-system group(s)
  output$paramInfo <- renderUI({
    req(input$param)
    proc <- unique(dat$procedure_name[dat$parameter_id %in% input$param])
    grp <- unique(groups$group_name[groups$parameter_id %in% input$param])
    p(class = "param-info", "Procedure: ", paste(proc, collapse = ", "),
      if (length(grp)) paste0(" \u00b7 Body system: ", paste(grp, collapse = ", ")))
  })

  # shortcuts: the strongest significant phenotypes across the genes of interest, one click to open each
  shortcut_params <- reactive({
    d <- add_sig(dat[dat$gene_symbol %in% query_genes, ])
    d <- d[d$sig == "significant", ]
    d <- d[order(d$pvalue), ]
    d <- d[!duplicated(d$parameter_id), ]
    head(d[, c("parameter_id", "parameter_name", "gene_symbol")], 8)
  })
  output$paramShortcuts <- renderUI({
    sp <- shortcut_params()
    if (nrow(sp) == 0) return(NULL)
    div(class = "chips", style = "margin: 0 0 6px 0;",
        span("Strongest results across your genes:", class = "chips-label"),
        lapply(seq_len(nrow(sp)), function(i)
          actionLink(paste0("pick_param_", i), paste0(sp$parameter_name[i], " (", sp$gene_symbol[i], ")"),
                     class = "chip chip-plain")))
  })
  lapply(1:8, function(i) {
    observeEvent(input[[paste0("pick_param_", i)]], {
      sp <- shortcut_params()
      req(i <= nrow(sp))
      updateSelectInput(session, "group", selected = "all")
      updateSelectizeInput(session, "param", choices = param_list, selected = sp$parameter_id[i], server = TRUE)
    })
  })

  # key finding for the phenotype: how common a significant result is, and where the genes of interest rank
  output$paramFindings <- renderUI({
    d <- param_data()
    n_sig <- sum(d$sig == "significant")
    q <- d[d$gene_symbol %in% query_genes, ]
    q_sig <- sum(q$sig == "significant")
    tagList(
      layout_column_wrap(width = 1/3,
        stat_tile("Genes tested", nrow(d)),
        stat_tile("Significant genes", n_sig),
        # two facts kept apart: how many of the genes of interest were tested, and how many of those were significant
        stat_tile("Your genes tested", paste(nrow(q), "of", length(query_genes)),
                  if (nrow(q)) paste(q_sig, "of them significant") else "none tested for this phenotype")),
      # a factual statement only: few significant genes does not by itself mean the effect is specific
      p(class = "muted", style = "margin-top: 10px;",
        paste0(n_sig, " of the ", nrow(d), " tested genes showed a statistically significant association at the selected threshold.",
               if (nrow(d) < 30) paste0(" Only ", nrow(d), " genes were tested, so ranks are based on few genes.") else "")),
      if (nrow(q)) tags$table(class = "table table-sm", style = "max-width: 520px;",
        tags$thead(tags$tr(tags$th("Your gene"), tags$th("Rank"), tags$th("Result"))),
        tags$tbody(lapply(seq_len(nrow(q)), function(i)
          tags$tr(tags$td(em(q$gene_symbol[i])), tags$td(paste(q$rank[i], "/", nrow(d))), tags$td(q$sig[i])))))
      else p(class = "muted", "None of your genes of interest were tested for this phenotype."))
  })

  # genes ranked by score, the top 5 and the genes of interest are labelled
  output$paramPlot <- renderPlot({
    d <- param_data()
    lab <- d[d$rank <= 5 | d$gene_symbol %in% query_genes, ]
    ggplot(d, aes(x = rank, y = plot_score, colour = sig, shape = sig)) +
      geom_point(size = 2.8) +
      geom_hline(yintercept = -log10(settings$alpha), linetype = "dashed", colour = threshold_colour) +
      geom_point(data = d[d$gene_symbol %in% query_genes, ], shape = 21, size = 5, colour = "black") +
      geom_text_repel(data = lab, aes(label = gene_symbol), size = 3.3, colour = "black", seed = 1) +
      scale_colour_manual(values = sig_colours) +
      scale_shape_manual(values = c("significant" = 17, "not significant" = 16)) +
      labs(title = d$parameter_name[1],
           subtitle = paste(nrow(d), "genes tested | circled = genes of interest"),
           x = "Knockout gene (ranked)", y = axis_label(), colour = NULL, shape = NULL) +
      theme_app()
  })

  # every gene tested for this phenotype, ranked, with a link to its IMPC page
  output$paramTable <- renderDT({
    d <- param_data()
    tab <- data.frame(Rank = d$rank,
                      Gene = d$gene_symbol,
                      "p value" = signif(d$pvalue, 3),
                      "FDR p" = signif(d$padj, 3),
                      Result = d$sig,
                      IMPC = sprintf('<a href="https://www.mousephenotype.org/data/genes/%s" target="_blank">open</a>', d$mgi_id),
                      check.names = FALSE)
    formatStyle(
      datatable(tab, rownames = FALSE, selection = "single", escape = FALSE,
                options = list(pageLength = 10, dom = "ftip")),
      "Result", target = "row",
      backgroundColor = styleEqual("significant", "#E6F0F8"),
      fontWeight = styleEqual("significant", "bold"))
  })
  output$paramDownload <- downloadHandler(
    filename = function() paste0(input$param, "_genes.csv"),
    content = function(file) write.csv(param_data(), file, row.names = FALSE))

  # click a gene -> open it in the gene tab
  observeEvent(input$paramTable_rows_selected, {
    updateSelectizeInput(session, "gene", choices = genes,
                         selected = param_data()$gene_symbol[input$paramTable_rows_selected], server = TRUE)
    nav_select("tabs", "gene")
  })


  # tab 3: clusters (request 3)

  # Recalculate clusters on request and retain the settings used.
  cluster_data <- eventReactive(input$run, {
    validate(need(length(input$cl_groups) >= 2, "choose at least two parameter groups"))
    m <- get_matrix(dat, input$min_tests, input$cap, input$cl_groups)
    validate(need(ncol(m) == length(input$cl_groups), "a chosen group has no genes with enough analyses"))
    validate(need(nrow(m) > input$k + 1, "too few genes tested in all chosen groups, untick a group"))

    # Euclidean distance and Ward hierarchical clustering (Ward, 1963).
    d <- dist(m)
    tree <- hclust(d, method = "ward.D2")
    cl <- cutree(tree, k = input$k)

    # pca of the same matrix, to see how well the clusters separate in 2d
    fit <- prcomp(m)
    pca <- data.frame(gene = rownames(m), PC1 = fit$x[, 1], PC2 = fit$x[, 2], cluster = factor(cl))
    var_pc <- round(100 * fit$sdev^2 / sum(fit$sdev^2), 1)

    list(m = m, d = d, tree = tree, cl = cl, pca = pca, var_pc = var_pc, rot = fit$rotation,
         k = input$k, cap = input$cap, min_tests = input$min_tests, groups = input$cl_groups)
  }, ignoreNULL = FALSE)

  output$clusterStale <- renderUI({
    x <- cluster_data()
    changed <- !setequal(input$cl_groups, x$groups) || !identical(input$k, x$k) ||
               !identical(input$cap, x$cap) || !identical(input$min_tests, x$min_tests)
    if (isTRUE(changed))
      div(class = "status", style = "border-left-color: #E07B39; background: #FFF6EF;",
          strong("Settings changed: "), "press Update clusters to recalculate. The results below still use the previous settings.")
  })

  output$clusterInfo <- renderText({
    x <- cluster_data()
    inc <- intersect(query_genes, rownames(x$m))
    out <- setdiff(query_genes, inc)
    paste0(nrow(x$m), " genes with at least ", x$min_tests, " analyses were tested in all ", ncol(x$m),
           " chosen groups and are clustered. Genes of interest included: ",
           if (length(inc)) paste(inc, collapse = ", ") else "none",
           if (length(out)) paste0(". Not included: ", paste(out, collapse = ", "),
                                   " (see step 5 for the reason).") else ".")
  })

  # why a gene of interest is not in the clustering: too few analyses, or not tested in a chosen group
  why_excluded <- function(g, x) {
    n <- sum(dat$gene_symbol == g)
    if (n < x$min_tests) return(paste0("not clustered: only ", n, " analyses (minimum is ", x$min_tests, ")"))
    tested <- unique(groups$group_name[groups$parameter_id %in% dat$parameter_id[dat$gene_symbol == g]])
    missing <- setdiff(x$groups, tested)
    paste0("not clustered: no analyses in ", paste(missing, collapse = ", "))
  }

  # key finding for the clusters: for each gene of interest, its cluster, what characterises it, and who it shares it with
  output$clusterFindings <- renderUI({
    x <- cluster_data()
    q <- intersect(query_genes, rownames(x$m))
    req(length(q) > 0)
    prof <- aggregate(as.data.frame(x$m), list(cluster = x$cl), mean)
    items <- lapply(q, function(g) {
      k <- x$cl[[g]]
      row <- unlist(prof[prof$cluster == k, -1])
      top <- head(names(sort(row, decreasing = TRUE)), 2)
      others <- setdiff(names(x$cl)[x$cl == k], g)
      partners <- intersect(others, query_genes)
      tags$li(HTML(paste0("<em>", g, "</em>: cluster ", k, " with ", length(others),
                          " other genes, with the strongest evidence in <strong>", paste(top, collapse = " and "), "</strong>",
                          if (length(partners)) paste0("; same cluster as ", paste(partners, collapse = ", ")), ".")))
    })
    findings_box(tags$ul(items),
                 p("Genes in the same cluster have similar patterns of evidence and may share biology; this is a hypothesis to test, not evidence of a shared pathway.",
                   class = "muted"))
  })

  # step 2: average score of each cluster in each group, genes of interest underneath
  output$profilePlot <- renderPlot({
    x <- cluster_data()
    prof <- aggregate(as.data.frame(x$m), list(cluster = x$cl), mean)
    sizes <- table(x$cl)
    rows <- paste0("cluster ", prof$cluster, " (", sizes, " genes)")
    d <- data.frame(row = rep(rows, ncol(x$m)), group = rep(colnames(x$m), each = nrow(prof)),
                    score = unlist(prof[, -1]), panel = "cluster averages")
    q <- intersect(query_genes, rownames(x$m))
    if (length(q)) {
      d <- rbind(d, data.frame(row = rep(paste0(q, " (cluster ", x$cl[q], ")"), ncol(x$m)),
                               group = rep(colnames(x$m), each = length(q)),
                               score = as.vector(x$m[q, , drop = FALSE]), panel = "genes of interest"))
    }
    d$row <- factor(d$row, levels = rev(unique(d$row)))
    ggplot(d, aes(x = group, y = row, fill = score)) +
      geom_tile(colour = "white", linewidth = 1) +
      geom_text(aes(label = round(score, 1), colour = score > 0.55 * x$cap), size = 3.8, show.legend = FALSE) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
      scale_fill_gradientn(colours = reds, limits = c(0, x$cap), name = "-log10(p)") +
      facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
      labs(x = NULL, y = NULL) +
      theme_app() +
      theme(legend.position = "right", panel.grid = element_blank())
  }, height = function() 120 + 32 * (cluster_data()$k + length(intersect(query_genes, rownames(cluster_data()$m)))))

  # takeaway under plot 2: the strongest and weakest clusters in one sentence
  output$profileNote <- renderUI({
    x <- cluster_data()
    prof <- aggregate(as.data.frame(x$m), list(cluster = x$cl), mean)
    sizes <- table(x$cl)
    tot <- rowMeans(prof[, -1, drop = FALSE])
    hi <- prof$cluster[which.max(tot)]; lo <- prof$cluster[which.min(tot)]
    top_of <- function(k) { r <- unlist(prof[prof$cluster == k, -1]); names(r)[which.max(r)] }
    div(class = "takeaway", HTML(paste0(
      "Cluster <strong>", hi, "</strong> (", sizes[[as.character(hi)]], " genes) has the strongest evidence overall, mainly in <strong>",
      top_of(hi), "</strong>. Cluster <strong>", lo, "</strong> (", sizes[[as.character(lo)]],
      " genes) has the weakest: mostly genes with little phenotype evidence in these systems.")))
  })

  # takeaway under plot 4: what the two axes mean, from the loadings
  output$pcaNote <- renderUI({
    x <- cluster_data()
    lead <- function(i) names(which.max(abs(x$rot[, i])))
    div(class = "takeaway", HTML(paste0(
      "PC1 (", x$var_pc[1], "%) is driven mostly by <strong>", lead(1), "</strong> and PC2 (", x$var_pc[2],
      "%) by <strong>", lead(min(2, ncol(x$rot))), "</strong>. Clusters that overlap here are less distinct than their numbers suggest; ",
      "read them as broad tendencies rather than sharp groups.")))
  })

  # step 1: silhouette width for each number of clusters, higher = better separated
  sil_data <- reactive({
    x <- cluster_data()
    ks <- 2:min(8, nrow(x$m) - 1)
    data.frame(k = ks, w = sapply(ks, function(k) mean(cluster::silhouette(cutree(x$tree, k), x$d)[, "sil_width"])))
  })

  # one sentence: best number, current number, and a rule-of-thumb reading of the value
  output$silNote <- renderUI({
    x <- cluster_data()
    sw <- sil_data()
    best <- sw[which.max(sw$w), ]
    cur <- sw$w[sw$k == x$k]
    strength <- function(v) if (v > 0.7) "strong" else if (v > 0.5) "reasonable" else if (v > 0.25) "weak" else "little"
    div(class = "takeaway", HTML(paste0(
      "Best separated with <strong>", best$k, "</strong> clusters (", round(best$w, 2), ", ", strength(best$w),
      " structure). Current choice: <strong>", x$k, "</strong> (", round(cur, 2), ", ", strength(cur), " structure).",
      " Rule of thumb: above 0.5 reasonable, 0.25 to 0.5 weak.")))
  })

  output$silPlot <- renderPlot({
    x <- cluster_data()
    ggplot(sil_data(), aes(x = k, y = w)) +
      geom_line(colour = "grey50") +
      geom_point(aes(colour = k == x$k), size = 3.5, show.legend = FALSE) +
      scale_colour_manual(values = c("grey50", threshold_colour)) +
      scale_x_continuous(breaks = sil_data()$k) +
      labs(x = "number of clusters", y = "mean silhouette width") +
      theme_app()
  })

  # step 4: pca, genes of interest circled
  output$pcaPlot <- renderPlot({
    x <- cluster_data()
    q <- x$pca[x$pca$gene %in% query_genes, ]
    ggplot(x$pca, aes(x = PC1, y = PC2, colour = cluster)) +
      geom_point(alpha = 0.6, size = 2) +
      geom_point(data = q, shape = 21, size = 5, colour = "black") +
      geom_text_repel(data = q, aes(label = gene), colour = "black", seed = 1) +
      scale_colour_manual(values = cluster_colours) +
      labs(x = paste0("PC1 (", x$var_pc[1], "% of variance)"), y = paste0("PC2 (", x$var_pc[2], "% of variance)")) +
      theme_app()
  })

  # Heatmap of top-scoring genes and query genes for readability.
  heat_genes <- reactive({
    x <- cluster_data()
    top <- names(sort(rowSums(x$m), decreasing = TRUE))[1:min(input$heat_n, nrow(x$m))]
    unique(c(intersect(query_genes, rownames(x$m)), top))
  })
  output$heatmap <- renderPlot({
    x <- cluster_data()
    g <- heat_genes()
    sizes <- table(x$cl)
    d <- data.frame(gene = rep(g, ncol(x$m)), group = rep(colnames(x$m), each = length(g)),
                    score = as.vector(x$m[g, , drop = FALSE]), cluster = rep(x$cl[g], ncol(x$m)))
    # strongest genes at the top of each cluster block
    ord <- g[order(x$cl[g], -rowSums(x$m[g, , drop = FALSE]))]
    d$gene <- factor(ifelse(d$gene %in% query_genes, paste(d$gene, "*"), d$gene),
                     levels = rev(ifelse(ord %in% query_genes, paste(ord, "*"), ord)))
    d$block <- factor(paste0("Cluster ", d$cluster, "\n(", sizes[as.character(d$cluster)], " genes)"),
                      levels = paste0("Cluster ", 1:x$k, "\n(", sizes[as.character(1:x$k)], " genes)"))
    q <- d[grepl("\\*$", d$gene), ]
    ggplot(d, aes(x = group, y = gene, fill = score)) +
      geom_tile(colour = "white", linewidth = 1) +
      geom_tile(data = q, fill = NA, colour = "black", linewidth = 0.8) +
      geom_text(aes(label = ifelse(score < 0.05, "", sprintf("%.1f", score)), colour = score > 0.55 * x$cap),
                size = 3.4, show.legend = FALSE) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
      scale_fill_gradientn(colours = reds, limits = c(0, x$cap),
                           name = paste0("-log10(p)\n(capped at ", x$cap, ")")) +
      scale_x_discrete(position = "top") +
      facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
      labs(x = NULL, y = NULL) +
      theme_app() +
      theme(panel.grid = element_blank(), strip.placement = "outside",
            strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
            axis.text.x.top = element_text(face = "bold", size = 12),
            panel.spacing = unit(10, "pt"))
  }, height = function() 120 + 22 * length(heat_genes()) + 10 * cluster_data()$k,
     width = function() 330 + 110 * ncol(cluster_data()$m))

  # buttons at the bottom of each step open the next one
  observeEvent(input$cl_next1, nav_select("cl_steps", "s2"))
  observeEvent(input$cl_next2, nav_select("cl_steps", "s3"))
  observeEvent(input$cl_next3, nav_select("cl_steps", "s4"))
  observeEvent(input$cl_next4, nav_select("cl_steps", "s5"))

  # step 5: which cluster each gene of interest is in
  output$clusterTable <- renderTable({
    x <- cluster_data()
    prof <- aggregate(as.data.frame(x$m), list(cluster = x$cl), mean)
    describe <- function(k) {
      row <- unlist(prof[prof$cluster == k, -1])
      paste(head(names(sort(row, decreasing = TRUE)), 2), collapse = " and ")
    }
    data.frame(Gene = query_genes,
               Cluster = sapply(query_genes, function(g)
                 if (g %in% names(x$cl)) as.character(x$cl[[g]]) else why_excluded(g, x)),
               "Strongest evidence in (cluster average)" = sapply(query_genes, function(g)
                 if (g %in% names(x$cl)) describe(x$cl[[g]]) else "-"),
               check.names = FALSE)
  })

  # download the clusters together with the settings that made them
  output$clusterDownload <- downloadHandler(
    filename = "gene_clusters.csv",
    content = function(file) {
      x <- cluster_data()
      write.csv(data.frame(gene = names(x$cl), cluster = x$cl, k = x$k, cap = x$cap,
                           min_tests = x$min_tests, groups = paste(x$groups, collapse = "; ")),
                file, row.names = FALSE)
    })


  # tab 4: homology (bespoke task)

  # %in% instead of == : with == a missing symbol or species gives a blank row of NAs instead of being dropped
  hom_data <- reactive({
    h <- homology[!is.na(homology$species) & !is.na(homology$percent_identity), ]
    if (input$hom_species != "all") h <- h[h$species %in% input$hom_species, ]
    h
  })
  hom_gene <- reactive({
    req(input$hom_gene)
    h <- hom_data()[hom_data()$mouse_symbol %in% input$hom_gene, ]
    unique(h)
  })

  # answers the collaborator's question: is this gene already in our data?
  # answers the collaborator's questions for the chosen gene:
  # is it already in our data, and how well conserved is it compared with typical genes?
  output$homStatus <- renderUI({
    h <- hom_gene()
    validate(need(nrow(h) > 0, "no homologs for this gene and species"))
    in_data <- if (any(h$in_impc_data)) {
      div(class = "status",
          em(input$hom_gene), "is already in the Group 10 phenotype data -",
          actionLink("hom_to_gene", "open its Gene page"))
    } else {
      div(class = "status grey",
          em(input$hom_gene), "is not in the Group 10 phenotype data yet")
    }
    # one sentence per species: type of match, identity, and how it compares with the median of all homologs
    # one sentence per species, written as one string so there are no stray spaces
    lines <- lapply(split(h, h$species), function(x) {
      typical <- median(hom_data()$percent_identity[hom_data()$species %in% x$species[1]], na.rm = TRUE)
      best <- x[which.max(x$percent_identity), ]
      one2one <- isTRUE(all(x$homology_type == "ortholog_one2one"))
      tags$li(HTML(paste0("<strong>", x$species[1], "</strong>: ", best$homolog_symbol, ", ",
                          if (one2one) "one-to-one ortholog" else paste(nrow(x), "homologs (not one-to-one)"),
                          ", ", round(best$percent_identity, 1), "% identity (",
                          if (best$percent_identity >= typical) "above" else "below",
                          " the typical ", round(typical), "%)")))
    })
    # species with no homolog recorded: say so, rather than leave an empty box in the plot
    missing <- if (input$hom_species == "all") setdiff(species_names, h$species) else character(0)
    missing <- missing[missing != "mouse"]
    lines <- c(lines, lapply(missing, function(sp)
      tags$li(HTML(paste0("<strong>", sp, "</strong>: no homolog recorded in this dataset ",
                          "(this does not prove the gene is absent in ", sp, ")")))))
    well <- isTRUE(all(h$homology_type == "ortholog_one2one")) &&
            all(sapply(split(h, h$species), function(x)
              isTRUE(max(x$percent_identity) >= median(hom_data()$percent_identity[hom_data()$species %in% x$species[1]], na.rm = TRUE))))
    shown <- paste(names(split(h, h$species)), collapse = " and ")
    tagList(
      in_data,
      findings_box(tags$ul(lines),
          if (well) p(HTML(paste0("<em>", input$hom_gene, "</em> has a one-to-one ortholog in ", shown,
                                  " with above-typical sequence identity.")))
          else p("Lower sequence identity, or more than one matching gene, means a single mouse knockout may not directly
                  model loss of the human gene."),
          p("Sequence conservation is consistent with, but does not establish, the same function across species.",
            class = "muted")))
  })
  observeEvent(input$hom_to_gene, {
    updateSelectizeInput(session, "gene", choices = genes, selected = input$hom_gene, server = TRUE)
    nav_select("tabs", "gene")
  })

  # all homologs as boxes (what is typical) with the chosen gene's homologs on top as orange points
  # every homolog of the gene is plotted, not just one per species
  output$homPlot <- renderPlot({
    h <- hom_gene()
    req(nrow(h) > 0)
    ggplot(hom_data(), aes(x = species, y = percent_identity)) +
      geom_boxplot(fill = "#E6F0F8", colour = "#5B6B7B", outlier.shape = NA, width = 0.5) +
      geom_point(data = h, colour = threshold_colour, size = 4) +
      geom_text_repel(data = h, aes(label = homolog_symbol), size = 3.5, seed = 1, nudge_x = 0.12,
                      segment.colour = "grey60", segment.size = 0.3) +
      scale_y_continuous(limits = c(0, 100)) +
      labs(title = paste("Homologs of", input$hom_gene),
           x = NULL, y = "Protein sequence identity to the mouse gene (%)") +
      theme_app()
  })

  # homology types in plain words (any other type keeps its Ensembl name)
  type_label <- function(x) {
    lab <- c(ortholog_one2one = "One-to-one ortholog", ortholog_one2many = "One-to-many ortholog",
             ortholog_many2many = "Many-to-many ortholog")[x]
    ifelse(is.na(lab), gsub("_", " ", x), lab)
  }

  # plain column names, one row per homolog
  output$homTable <- renderDT({
    h <- hom_gene()
    tab <- data.frame(Species = h$species,
                      Homolog = h$homolog_symbol,
                      Type = type_label(h$homology_type),
                      "Sequence identity (%)" = round(h$percent_identity, 1),
                      "Last common ancestor" = h$last_common_ancestor,
                      "Mouse Ensembl ID" = h$mouse_ensembl_id,
                      check.names = FALSE)
    datatable(tab, rownames = FALSE, options = list(pageLength = 10, dom = "tip"))
  })
}


# ---- Run the app ----
shinyApp(ui = ui, server = server)
