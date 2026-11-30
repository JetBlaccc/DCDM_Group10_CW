# IMPC Phenotype Explorer - DCDM Group 10

# Interactive exploration of Group 10 IMPC phenotype and homology data.


# ---- Load packages ----
library(shiny)
library(bslib)
library(DBI)
library(ggplot2)
library(ggrepel)
library(DT)
library(pheatmap)


# ---- Load the data ----
# Use MySQL when available; otherwise load the relational CSV tables.

con <- NULL
if (file.exists("db_config.R")) {
  source("db_config.R")
  con <- tryCatch(dbConnect(RMySQL::MySQL(), host = db_host, port = db_port,
                            user = db_user, password = db_password, dbname = "impc_group10"),
                  error = function(e) NULL)
}

if (!is.null(con)) {
  # mysql: the views in the database already join the tables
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
  data_source <- "MySQL database (impc_group10)"

} else {
  # csv files: do the same joins as the views, using match() on the primary keys
  dir <- if (dir.exists("../db_tables")) "../db_tables" else "db_tables"
  read <- function(f) read.csv(file.path(dir, f), stringsAsFactors = FALSE)
  analysis <- read("analysis.csv")
  gene <- read("gene.csv")
  parameter <- read("parameter.csv")
  procedure <- read("procedure.csv")

  # analyses (same as v_analysis_detail)
  analysis <- analysis[!is.na(analysis$pvalue) & !is.na(analysis$parameter_id) & analysis$parameter_id != "", ]
  dat <- data.frame(analysis_id = analysis$analysis_id,
                    mgi_id = analysis$mgi_id,
                    gene_symbol = gene$gene_symbol[match(analysis$mgi_id, gene$mgi_id)],
                    parameter_id = analysis$parameter_id,
                    parameter_name = parameter$parameter_name[match(analysis$parameter_id, parameter$parameter_id)],
                    pvalue = analysis$pvalue)
  proc_id <- parameter$procedure_id[match(dat$parameter_id, parameter$parameter_id)]
  dat$procedure_name <- procedure$procedure_name[match(proc_id, procedure$procedure_id)]

  # parameter groups and genes of interest
  groups <- merge(read("parameter_group_map.csv"), read("parameter_group.csv"), by = "group_id")
  groups <- groups[, c("parameter_id", "group_name")]
  query_genes <- read("query_gene.csv")$gene_symbol

  # diseases (same as v_gene_disease)
  gd <- read("gene_disease.csv")
  d <- read("disease.csv")
  human <- read("human_gene.csv")
  dmg <- read("disease_model_genotype.csv")
  disease <- data.frame(gene_symbol = gene$gene_symbol[match(gd$mgi_id, gene$mgi_id)],
                        human_symbol = human$human_symbol[match(gd$mgi_id, human$mgi_id)],
                        doid = gd$doid,
                        disease_name = d$disease_name[match(gd$doid, d$doid)],
                        n_mouse_model_genotypes = as.vector(table(factor(dmg$gene_disease_id, levels = gd$gene_disease_id))))

  # homology (same as v_gene_homology)
  h <- read("homology.csv")
  e <- read("ensembl_gene.csv")
  sp <- read("species.csv")
  mouse <- e[match(h$mouse_ensembl_id, e$ensembl_gene_id), ]
  other <- e[match(h$homolog_ensembl_id, e$ensembl_gene_id), ]
  homology <- data.frame(mgi_id = mouse$mgi_id,
                         mouse_symbol = mouse$gene_name,
                         mouse_ensembl_id = h$mouse_ensembl_id,
                         species = sp$common_name[match(other$species_id, sp$species_id)],
                         homolog_symbol = other$gene_name,
                         homology_type = h$homology_type,
                         percent_identity = h$percent_identity,
                         last_common_ancestor = h$last_common_ancestor,
                         in_impc_data = gene$in_impc_data[match(mouse$mgi_id, gene$mgi_id)])
  data_source <- "CSV files (db_tables/)"
}


# ---- Check the data ----
# Check unique analysis IDs and remove invalid p-values from the app data only.

stopifnot(!anyNA(dat$analysis_id), !anyDuplicated(dat$analysis_id))

dat$pvalue <- as.numeric(dat$pvalue)
ok <- !is.na(dat$pvalue) & dat$pvalue >= 0 & dat$pvalue <= 1 & !is.na(dat$gene_symbol)
n_removed <- sum(!ok)
dat <- dat[ok, ]

# in_impc_data comes as 1/0 from mysql and TRUE/FALSE from the csv, make it the same
homology$in_impc_data <- homology$in_impc_data %in% c(TRUE, 1, "1", "TRUE")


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
mgi_link <- function(mgi) a(mgi, href = paste0("https://www.informatics.jax.org/marker/", mgi), target = "_blank")

# Page heading
page_title <- function(kicker, title, how) {
  div(class = "page-title",
      if (!is.null(kicker)) div(kicker, class = "kicker"),
      h1(title),
      p(how))
}

# one summary number (used at the top of the gene page)
stat_tile <- function(label, value) {
  div(class = "stat-tile", div(label, class = "stat-label"), div(value, class = "stat-value"))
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
      span("points past the dashed line are significant", class = "settings-note"))
}

# "How to browse this page" box: one line, click to open numbered steps
browse_guide <- function(...) {
  tags$details(class = "browse",
               tags$summary("How to browse this page"),
               tags$ol(...))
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
  .chip:hover { background: #1F3B57; color: white; text-decoration: none; }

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
  .pill { display: inline-block; background: #E6F0F8; color: #0B4A75; border-radius: 12px;
          padding: 2px 10px; margin: 2px 4px 2px 0; font-size: 13px; }
  .pill.grey { background: #F0F2F5; color: #5B6B7B; }
  .section-menu { border-bottom: 1px solid #DDE3EA; margin: 18px 0 6px 0; padding-bottom: 8px; font-size: 14px; }
  .section-menu a { margin-right: 20px; color: #5B6B7B; text-decoration: none; }
  .section-menu a:hover { color: #1F3B57; }
  .status { border-left: 4px solid #009E73; background: #EEF7F2; border-radius: 0 12px 12px 0; padding: 10px 16px; margin-bottom: 14px; }
  .status.grey { border-left-color: #B8C2CC; background: #F5F7FA; }
  .browse { background: #F7F9FC; border: 1px solid #E3E8F0; border-radius: 14px; padding: 10px 18px; margin: 14px 0 6px 0; }
  .browse summary { cursor: pointer; font-weight: 700; color: #1F3B57; }
  .browse summary:hover { color: #0B5E99; }
  .browse ol { margin: 10px 0 4px 0; padding-left: 22px; }
  .browse li { margin-bottom: 4px; }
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
        p("What happens when a mouse gene is switched off? Search a gene to see every phenotype it was tested for.", class = "lead"),
        selectizeInput("home_gene", NULL, choices = NULL, width = "100%"),
        div(class = "chips", span("Genes of interest:", class = "chips-label"),
            lapply(seq_along(query_genes), function(i)
              actionLink(paste0("ex_gene_", i), query_genes[i], class = "chip")))),

    div(class = "page",
      # the dataset in numbers
      div(class = "facts",
          div(class = "fact", div(format(length(unique(dat$gene_symbol)), big.mark = ","), class = "fact-num"), div("knockout genes", class = "fact-lab")),
          div(class = "fact", div(format(length(unique(dat$parameter_id)), big.mark = ","), class = "fact-num"), div("phenotypes measured", class = "fact-lab")),
          div(class = "fact", div(format(nrow(dat), big.mark = ","), class = "fact-num"), div("statistical tests", class = "fact-lab")),
          div(class = "fact", div(length(query_genes), class = "fact-num"), div("genes of interest", class = "fact-lab"))),

      # about the impc and this project
      h3("About this project", class = "section"),
      layout_column_wrap(width = 1/2,
        div(class = "soft-card",
            div("The IMPC", class = "card-kicker"),
            p("Most mammalian genes still have no known function. The International Mouse Phenotyping
               Consortium switches off (knocks out) one gene at a time in mice and runs a standard set of
               tests on each line, from body weight to blood chemistry."),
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

      h3("Genes of interest", class = "section"),
      uiOutput("geneCards"),

      h3("How to use it", class = "section"),
      p("Follow the steps in order. Each page ends with a Next step button that carries your gene over.", class = "muted"),
      div(class = "stepper",
        step_item(1, "Gene", "What does knocking this gene out do?", "go_gene"),
        step_item(2, "Phenotype", "Is the effect specific to this gene?", "go_param"),
        step_item(3, "Clusters", "Which genes behave the same way?", "go_cluster"),
        step_item(4, "Homology", "Does it matter for humans?", "go_hom")),

      div(class = "footer",
          "Data: Group 10 subset of the ", a("International Mouse Phenotyping Consortium", href = "https://www.mousephenotype.org", target = "_blank"),
          " (Groza et al., 2023). Methods and references are on the About page. ", paste("Data source:", data_source)))),

  # page 1: gene (request 1)
  nav_panel("Gene", value = "gene",
    div(class = "page",
      progress_bar(1),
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
      uiOutput("geneHeader"),
      uiOutput("geneTiles"),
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
            column(6, h3("Human diseases", class = "section"), tableOutput("diseaseTable")),
            column(6, h3("Human and macaque homologs", class = "section"), tableOutput("geneHomTable")))),
      next_step("Is this effect specific to this gene?",
                "Open this gene's strongest phenotype and compare it with every other gene tested for it.",
                "next_gene", "Compare with other genes \u2192"))),

  # page 2: phenotype (request 2)
  nav_panel("Phenotype", value = "phenotype",
    div(class = "page",
      progress_bar(2),
      browse_guide(
        tags$li("Choose a parameter group (for example Blood) to shorten the list, then pick a phenotype."),
        tags$li("In the plot, genes are ranked from strongest (left) to weakest; circled points are the genes of interest."),
        tags$li("Points above the dashed line are significant. The threshold and FDR are shared with the Gene page."),
        tags$li("In the table, highlighted rows are significant; click a row to open that gene, or 'open' for its IMPC page."),
        tags$li("Press the Next step button to see which genes behave the same way across all phenotypes.")),
      settings_bar("p"),
      page_title("Step 2 \u00b7 request 2", "Phenotype",
                 "Pick a phenotype to see every knockout gene tested for it, ranked. Circled points are the genes of interest. Click a row to open that gene."),
      fluidRow(
        column(4, selectInput("group", "Parameter group", choices = c("all", group_names))),
        column(8, selectizeInput("param", "Phenotype", choices = NULL, width = "100%"))),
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
      browse_guide(
        tags$li("Tick the parameter groups to compare. Groups with a high % are tested in most genes."),
        tags$li("Choose the number of clusters and press Update clusters. Nothing changes until you press it."),
        tags$li("Plot 1: each row is a cluster; darker blue means stronger results in that group. Your genes are shown underneath."),
        tags$li("Plot 2: the highest point is the best-separated number of clusters; try that number."),
        tags$li("Plot 3 (PCA): each dot is a gene; genes close together have similar patterns. Circled = genes of interest."),
        tags$li("Plot 4 and the table: which genes share a cluster with the genes of interest. Download to keep the result.")),
      page_title("Step 3 \u00b7 request 3", "Clusters",
                 "Tick the parameter groups to compare, choose the number of clusters and press Update. Read the plots from top to bottom."),
      fluidRow(
        column(3, numericInput("min_tests", "Min analyses per gene", value = 10, min = 1)),
        column(3, numericInput("cap", "Cap -log10(p) at", value = 5, min = 1)),
        column(3, sliderInput("k", "Number of clusters", min = 2, max = 8, value = 4)),
        column(3, br(), actionButton("run", "Update clusters", class = "btn-primary"))),
      checkboxGroupInput("cl_groups", "Parameter groups (% of genes tested)", inline = TRUE,
                         choiceNames = paste0(names(coverage), " (", round(100 * coverage), "%)"),
                         choiceValues = names(coverage), selected = default_groups),
      p("Ticking more groups means fewer genes are tested in all of them, so fewer genes are clustered.", class = "muted"),
      p(textOutput("clusterInfo"), class = "muted"),
      h3("1. What each cluster is strong in", class = "section"),
      plotOutput("profilePlot", height = "auto"),
      fluidRow(
        column(5, h3("2. Best number of clusters", class = "section"),
               p("Higher = better separated. Orange is the current choice.", class = "muted"),
               plotOutput("silPlot", height = "380px")),
        column(7, h3("3. Where the genes sit (PCA)", class = "section"),
               p("Each point is a gene, circled = genes of interest.", class = "muted"),
               plotOutput("pcaPlot", height = "380px"))),
      h3("4. Heatmap of the strongest genes and the genes of interest (*)", class = "section"),
      sliderInput("heat_n", "Genes in the heatmap", min = 20, max = 100, value = 40, step = 10),
      plotOutput("heatmap", height = "auto"),
      h3("5. Clusters of the genes of interest", class = "section"),
      tableOutput("clusterTable"),
      downloadButton("clusterDownload", "Download cluster assignments", class = "btn-sm btn-outline-secondary"),
      next_step("Does it matter for humans?",
                "Check how closely the genes the collaborator plans to knock out match their human and macaque versions.",
                "next_cluster", "Check homology \u2192"))),

  # page 4: homology (bespoke task)
  nav_panel("Homology", value = "homology",
    div(class = "page",
      progress_bar(4),
      browse_guide(
        tags$li("Pick a mouse gene from the collaborator's list, and a species if you only want human or macaque."),
        tags$li("The green box means the gene is already in our phenotype data; click the link to open its Gene page."),
        tags$li("Left plot: % identity of all homologs, to see what is typical. Right plot: the chosen gene."),
        tags$li("The table gives the details: homolog name, type (for example one-to-one) and % identity."),
        tags$li("Press the Next step button to go back and investigate another gene.")),
      page_title("Step 4 \u00b7 bespoke task", "Homology",
                 "Pick a gene the collaborator plans to knock out to see its human and macaque homologs and whether it is already in our data."),
      fluidRow(
        column(6, selectizeInput("hom_gene", "Mouse gene", choices = NULL, width = "100%")),
        column(6, selectInput("hom_species", "Species", choices = c("all", species_names)))),
      uiOutput("homStatus"),
      fluidRow(
        column(6, h3("All homologs", class = "section"), plotOutput("homOverview", height = "340px")),
        column(6, h3("Homologs of this gene", class = "section"), plotOutput("homGenePlot", height = "340px"))),
      h3("Homolog details", class = "section"),
      DTOutput("homTable"),
      p("% identity is how much of the protein sequence matches the mouse gene; higher means more similar.", class = "muted"),
      next_step("Investigate another gene",
                "Go back to the start and search for the next gene, or open one of the genes of interest.",
                "next_hom", "Back to gene search \u2192"))),

  # about & methods
  nav_panel("About", value = "about",
    div(class = "page",
      page_title(NULL, "About and methods", "Background, data, methods, limitations and references."),
      h3("The IMPC", class = "section"),
      p("The International Mouse Phenotyping Consortium (IMPC) aims to find the function of every protein-coding
         mouse gene by making and phenotyping knockout mice, and makes the data freely available to researchers (",
        a("mousephenotype.org", href = "https://www.mousephenotype.org", target = "_blank"), "; Groza et al., 2023)."),
      h3("The project", class = "section"),
      p("Our collaborator asked for a way to explore knockout phenotypes in the Group 10 subset of the IMPC data,
         with a focus on 5 genes of interest (", em(paste(query_genes, collapse = ", ")), "), and for the human and
         macaque homology of genes they plan to knock out next."),
      h3("Data", class = "section"),
      p("The data was cleaned and stored in our MySQL database (impc_group10). Each analysis is one statistical test
         of one gene for one phenotype parameter."),
      h3("Methods and limitations", class = "section"),
      tags$ul(
        tags$li("score = -log10(p): higher means stronger statistical evidence, not a bigger effect"),
        tags$li("p = 0 is plotted at the smallest p above 0, the tables keep the original value"),
        tags$li("FDR (Benjamini & Hochberg, 1995) is calculated over all analyses in the data"),
        tags$li("clustering: strongest score per gene and parameter group, capped, only genes tested in all chosen
                 groups, euclidean distance and Ward's method (ward.D2); the silhouette width
                 (Rousseeuw, 1987) helps choose the number of clusters"),
        tags$li("a non-significant result does not mean the knockout has no effect"),
        tags$li(paste(nrow(dat), "analyses used,", n_removed, "removed by the data checks"))),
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
      hs <- human$human_symbol[human$mgi_id %in% mgi_of[g]]
      n_sig <- sum(d$sig == "significant")
      dg <- merge(d[d$sig == "significant", c("parameter_id", "sig")], groups, by = "parameter_id")
      n_sys <- length(unique(dg$group_name))
      n_dis <- length(unique(disease$disease_name[disease$gene_symbol == g]))
      pct <- if (nrow(d)) round(100 * n_sig / nrow(d)) else 0
      actionLink(paste0("open_gene_", i), class = "gene-card", label = tagList(
        div(g, class = "symbol"),
        div(if (length(hs)) paste("human", hs[1]) else "\u00a0", class = "ortholog"),
        div(class = "card-stats",
            div(div(n_sig, class = "val"), div("significant", class = "lab")),
            div(div(n_sys, class = "val"), div(if (n_sys == 1) "system" else "systems", class = "lab")),
            div(div(n_dis, class = "val"), div(if (n_dis == 1) "disease" else "diseases", class = "lab"))),
        div(class = "sigbar", div(style = paste0("width: ", pct, "%;"))),
        div(class = "card-foot", span(paste0(pct, "% of ", nrow(d), " tests")), span("View \u2192", class = "view"))))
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
  output$geneHeader <- renderUI({
    req(input$gene)
    mgi <- mgi_of[input$gene]
    hs <- human$human_symbol[human$mgi_id == mgi]
    div(class = "gene-header",
        div("Gene", class = "muted", style = "font-size: 13px;"),
        h1(span(input$gene, class = "symbol"), style = "font-size: 30px; margin: 0;"),
        p(class = "ids",
          if (length(hs)) paste("human ortholog", hs[1], "\u00b7 "), mgi_link(mgi), " \u00b7 ", impc_link(mgi)))
  })

  # three summary numbers, then the affected systems as labels
  output$geneTiles <- renderUI({
    d <- gene_data()
    dg <- merge(d[, c("parameter_id", "sig")], groups, by = "parameter_id")
    sig_groups <- sort(unique(dg$group_name[dg$sig == "significant"]))
    tested <- sort(unique(dg$group_name))
    n_dis <- length(unique(disease$disease_name[disease$gene_symbol == input$gene]))
    tagList(
      layout_column_wrap(width = 1/3,
        stat_tile("Significant tests", paste(sum(d$sig == "significant"), "of", nrow(d))),
        stat_tile("Systems affected", paste(length(sig_groups), "of", length(tested), "tested")),
        stat_tile("Linked human diseases", n_dis)),
      div(style = "margin-top: 12px;",
          span("Significant: ", class = "muted"),
          if (length(sig_groups)) lapply(sig_groups, span, class = "pill") else span("none", class = "muted"),
          br(),
          span("No significant association detected: ", class = "muted"),
          lapply(setdiff(tested, sig_groups), span, class = "pill grey")))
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

  output$diseaseTable <- renderTable({
    d <- unique(disease[disease$gene_symbol == input$gene, c("human_symbol", "doid", "disease_name")])
    if (nrow(d) == 0) data.frame(note = "no disease associations") else d
  })

  output$geneHomTable <- renderTable({
    h <- homology[homology$mgi_id %in% mgi_of[input$gene], c("species", "homolog_symbol", "homology_type", "percent_identity")]
    if (nrow(h) == 0) data.frame(note = "not in the homology data") else h
  })


  # tab 2: one phenotype, all genes (request 2)

  # shorten the phenotype list to one group, keeping the current choice if possible
  observeEvent(input$group, {
    if (input$group == "all") {
      choices <- param_list
    } else {
      ids <- groups$parameter_id[groups$group_name == input$group]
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

    list(m = m, d = d, tree = tree, cl = cl, pca = pca, var_pc = var_pc,
         k = input$k, cap = input$cap, min_tests = input$min_tests, groups = input$cl_groups)
  }, ignoreNULL = FALSE)

  output$clusterInfo <- renderText({
    x <- cluster_data()
    inc <- intersect(query_genes, rownames(x$m))
    paste(nrow(x$m), "genes with at least", x$min_tests, "analyses were tested in all", ncol(x$m),
          "chosen groups and are clustered. genes of interest included:",
          if (length(inc)) paste(inc, collapse = ", ") else "none")
  })

  # step 1: average score of each cluster in each group, genes of interest underneath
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
      geom_text(aes(label = round(score, 1)), size = 3.8) +
      scale_fill_gradient(low = "white", high = "#0072B2", limits = c(0, x$cap), name = "score") +
      facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
      labs(x = NULL, y = NULL) +
      theme_app() +
      theme(legend.position = "right", panel.grid = element_blank())
  }, height = function() 120 + 32 * (cluster_data()$k + length(intersect(query_genes, rownames(cluster_data()$m)))))

  # step 2: silhouette width for each number of clusters, higher = better separated
  output$silPlot <- renderPlot({
    x <- cluster_data()
    ks <- 2:min(8, nrow(x$m) - 1)
    w <- sapply(ks, function(k) mean(cluster::silhouette(cutree(x$tree, k), x$d)[, "sil_width"]))
    ggplot(data.frame(k = ks, w = w), aes(x = k, y = w)) +
      geom_line(colour = "grey50") +
      geom_point(aes(colour = k == x$k), size = 3.5, show.legend = FALSE) +
      scale_colour_manual(values = c("grey50", threshold_colour)) +
      scale_x_continuous(breaks = ks) +
      labs(subtitle = "orange = current number of clusters", x = "number of clusters", y = "mean silhouette width") +
      theme_app()
  })

  # step 3: pca, genes of interest circled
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
    ann <- data.frame(cluster = factor(x$cl[g], levels = 1:x$k), row.names = g)
    pheatmap(x$m[g, , drop = FALSE], clustering_method = "ward.D2",
             annotation_row = ann,
             annotation_colors = list(cluster = setNames(cluster_colours[1:x$k], 1:x$k)),
             labels_row = ifelse(g %in% query_genes, paste(g, "*"), g),
             color = colorRampPalette(c("white", "#56B4E9", "#0072B2", "#08306B"))(50),
             breaks = seq(0, x$cap, length.out = 51),
             border_color = "white", cellheight = 11, fontsize = 10, fontsize_row = 9, angle_col = 45)
  }, height = function() 160 + 11 * length(heat_genes()))

  # step 5: which cluster each gene of interest is in
  output$clusterTable <- renderTable({
    cl <- cluster_data()$cl
    data.frame(gene = query_genes,
               cluster = unname(ifelse(query_genes %in% names(cl), cl[query_genes], "not clustered (missing a chosen group)")))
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

  hom_data <- reactive({
    h <- homology
    if (input$hom_species != "all") h <- h[h$species == input$hom_species, ]
    h
  })
  hom_gene <- reactive({
    req(input$hom_gene)
    hom_data()[hom_data()$mouse_symbol == input$hom_gene, ]
  })

  # answers the collaborator's question: is this gene already in our data?
  output$homStatus <- renderUI({
    h <- hom_gene()
    validate(need(nrow(h) > 0, "no homologs for this gene and species"))
    if (any(h$in_impc_data)) {
      div(class = "status",
          em(input$hom_gene), "is already in the Group 10 phenotype data -",
          actionLink("hom_to_gene", "open its Gene page"))
    } else {
      div(class = "status grey",
          em(input$hom_gene), "is not in the Group 10 phenotype data yet")
    }
  })
  observeEvent(input$hom_to_gene, {
    updateSelectizeInput(session, "gene", choices = genes, selected = input$hom_gene, server = TRUE)
    nav_select("tabs", "gene")
  })

  output$homOverview <- renderPlot({
    ggplot(hom_data(), aes(x = species, y = percent_identity, fill = species)) +
      geom_boxplot(show.legend = FALSE, alpha = 0.8) +
      scale_fill_manual(values = species_colours) +
      labs(x = NULL, y = "% protein identity to the mouse gene") +
      theme_app()
  })

  output$homGenePlot <- renderPlot({
    h <- hom_gene()
    req(nrow(h) > 0)
    ggplot(h, aes(x = percent_identity, y = paste0(homolog_symbol, " (", species, ")"), colour = species)) +
      geom_point(size = 4) +
      scale_x_continuous(limits = c(0, 100)) +
      scale_colour_manual(values = species_colours) +
      labs(x = "% protein identity to the mouse gene", y = NULL, colour = NULL) +
      theme_app()
  })

  output$homTable <- renderDT({
    datatable(hom_gene(), rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })
}


# ---- Run the app ----
shinyApp(ui = ui, server = server)