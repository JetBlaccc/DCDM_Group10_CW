# DCDM Coursework – RShiny Dashboard (Group 10)

Interactive dashboard for exploring the Group 10 subset of the International Mouse Phenotyping
Consortium (IMPC) data, built for our collaborator's 5 genes of interest
(Cep83, Rimoc1, Aqp11, Itga8, Ppm1m).

## Pages

- **Home** – gene search, the genes of interest and how to use the app
- **Gene** – one knockout gene, every phenotype tested (-log10 p); significant results highlighted
- **Phenotype** – one phenotype, every knockout gene tested, ranked
- **Clusters** – genes grouped by similar phenotype patterns (Ward hierarchical clustering), shown one step at a time: silhouette, cluster profiles, heatmap, PCA and the clusters of the genes of interest
- **Homology** – human and macaque homologs of genes the collaborator plans to knock out
- **About** – methods, limitations and references

Each page has a collapsible "How to browse this page" guide and a Next step button.

## How to run

1. Build the MySQL database (see `impc_group10_sql/README.md`), or restore the backup:

   ```
   mysql -u USER -p -e "CREATE DATABASE impc_group10"
   mysql -u USER -p impc_group10 < impc_group10_dump.sql
   ```

2. Copy `db_config.example.R` to `db_config.R` and fill in your own MySQL login and database name.
   The app reads all of its data directly from MySQL, so the database must be running.
   `db_config.R` is in `.gitignore` and must never be committed.

3. Install the packages:

   ```r
   install.packages(c("shiny", "bslib", "DBI", "RMySQL", "ggplot2", "ggrepel",
                      "DT", "cluster"))
   ```

4. Open `app.R` in RStudio and click **Run App**, or run `shiny::runApp("rshiny")` from the repo folder.

## Files

- `app.R` – the final dashboard (run this one)
- `db_config.example.R` – template for the MySQL login
- `original_app/DCDM_RShiny_original.R` – the group's first version, kept for reference

## How this dashboard was developed

The group's original dashboard is retained in `original_app/` to document the initial implementation
and development process.

The final dashboard (`app.R`) builds upon this implementation, extending its functionality, visual
presentation and usability in response to the collaborator's requirements.

During development, we explored additional Shiny and web design techniques using
[Mastering Shiny](https://mastering-shiny.org/), the [bslib documentation](https://rstudio.github.io/bslib/),
[MDN Web Docs](https://developer.mozilla.org/en-US/) and [W3Schools CSS](https://www.w3schools.com/css/).
The heatmap uses the "Reds" colour palette from [ColorBrewer](https://colorbrewer2.org/).

A large language model (LLM) was also used to assist with extending the original code, implementing our
planned interface design, organising the analytical workflow and troubleshooting technical issues.

The dashboard was iteratively refined, reviewed and tested by the group against our database to ensure
that its functionality aligned with the collaborator's requirements.

This process provided an opportunity to develop our understanding of Shiny application development,
interactive data visualisation and user-centred design beyond the initial implementation.
