# impc_group10 - MySQL database (Group 10, 7BBG1003)

Builds the normalised MySQL database from the cleaned CSVs in `db_tables/`: 14 tables from
`03_metadata_cleaning.qmd` (background information from the supporting files) and 2 tables from
`04_split.qmd` (the experimental results: `analysis` and `lacz_expression`).

## Database schema

![Entity relationship diagram of the impc_group10 database](impc_group10_schema.svg)

*16 tables linked by primary and foreign keys. Open [impc_group10_schema.svg](impc_group10_schema.svg) to view it full size.*

## Files

| File | What it does |
|---|---|
| `schema.sql` | Creates the database `impc_group10`: 16 tables (primary keys, foreign keys, CHECK constraints, indexes) and 4 helper views |
| `load.sql` | Loads the 16 CSVs from `db_tables/` into the tables, parents first, with foreign-key checks on |
| `queries.sql` | Answers the collaborator's questions for the 5 genes of interest (Cep83, Rimoc1, Aqp11, Itga8, Ppm1m); creates 8 named views `q1_…` to `q8_…` |
| `impc_group10_schema.svg` | Database schema diagram (ER diagram), shown above |
| `impc_group10_dump.sql.gz` | Compressed backup of the full database (structure and data) |

Each script starts with a header explaining what it does and why, and every table and query is annotated.

## How to run (in this order)

**Requirements:** MySQL 8.0.16+ (needed for CHECK constraints to be enforced)

### Terminal

Run from the project folder, because `load.sql` uses the relative path `db_tables/`:

```
cd DCDM_Group10_CW
mysql -u root -p < impc_group10_sql/schema.sql
mysql --local-infile=1 -u root -p < impc_group10_sql/load.sql
mysql -u root -p < impc_group10_sql/queries.sql
```

### DBeaver

1. Connection → Edit Connection → Driver properties → set `allowLoadLocalInfile = true`.
2. On macOS, give DBeaver access to the folder the project is in (System Settings → Privacy & Security → Files & Folders, or Full Disk Access), then restart DBeaver. Otherwise loading fails with "Operation not permitted".
3. Make a local copy of `load.sql` and replace `'db_tables/` with the full path to your folder, e.g. `'/Users/<you>/DCDM_Group10_CW/db_tables/` (DBeaver needs absolute paths). Do not commit this copy - the path only works on your computer.
4. Open each script, attach it to your connection, and run it as a script (Alt/Option+X): `schema.sql` → `load.sql` (your local copy) → `queries.sql`.

### Or restore from the dump

```
mysql -u root -p -e "CREATE DATABASE impc_group10;"
gunzip < impc_group10_sql/impc_group10_dump.sql.gz | mysql -u root -p impc_group10
```

## Checks built in

- `load.sql` ends with a row-count table: `n_rows` must equal `expected` for all 16 tables (e.g. `analysis` 28,424; `lacz_expression` 309,504).
- It then checks that missing values are real NULLs, not the text "NA": 0 text "NA", and 169 / 261 / 291 / 277 NULLs in `parameter_id` / `mouse_life_stage` / `pvalue` / `allele_symbol` (the same numbers as in R).
- Foreign key checks stay on during loading, so MySQL rejects any row that does not link up.

## Notes

- Column names follow the IMPC SOP (e.g. `strain_name`, `pvalue`), and text columns are at least as long as the SOP maximum (e.g. `parameter_name` up to 200 characters).
- The procedures table is called `impc_procedure` (`procedure` is a reserved word in MySQL) - use this name in RShiny queries.
- `load.sql` starts with `SET GLOBAL local_infile = 1;` - this resets whenever MySQL restarts.
- `NA` in the CSVs is loaded as real NULL; TRUE/FALSE become 1/0.
- Significance threshold for the queries is `@alpha = 0.05` (set once in `queries.sql`; `q8_gene_summary` is fixed at 0.05). No multiple-testing correction is applied, so significant counts are screening results.
- `queries.sql` raises `group_concat_max_len` so lists of diseases or body systems are not cut off at 1,024 characters.
- Do not commit any file containing a MySQL password.
