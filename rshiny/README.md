# DCDM Coursework – RShiny Dashboard (Group 10)

Interactive dashboard for exploring the Group 10 subset of the International Mouse
Phenotyping Consortium (IMPC) data, built for our collaborator's 5 genes of interest
(Cep83, Rimoc1, Aqp11, Itga8, Ppm1m).

## Pages
- **Home** – gene search, the genes of interest and how to use the app
- **Gene** – one knockout gene, every phenotype tested (-log10 p); significant results highlighted
- **Phenotype** – one phenotype, every knockout gene tested, ranked
- **Clusters** – genes grouped by similar phenotype patterns (Ward hierarchical clustering, silhouette, PCA, heatmap)
- **Homology** – human and macaque homologs of genes the collaborator plans to knock out
- **About** – methods, limitations and references

Each page has a collapsible "How to browse this page" guide and a Next step button.

## How to run
1. Build the MySQL database (see `impc_group10_sql/README.md`).
2. Copy `db_config.example.R` to `db_config.R` and fill in your own MySQL login.
   `db_config.R` is in `.gitignore` and must never be committed.
   If no database is available, the app reads the CSV files in `db_tables/` instead.
3. Install the packages:
   ```r
   install.packages(c("shiny", "bslib", "DBI", "RMySQL", "ggplot2", "ggrepel",
                      "DT", "pheatmap", "cluster"))
   ```
4. Open `app.R` in RStudio and click **Run App**, or run `shiny::runApp("rshiny")` from the repo folder.
