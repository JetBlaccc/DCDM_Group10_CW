-- =====================================================================
-- schema.sql  |  DCDM Group 10 (7BBG1003)
-- Creates the impc_group10 MySQL database: 16 tables and 4 views
-- =====================================================================
--
-- What this script does
-- ---------------------
-- In R (steps 00-04) we explored, merged and cleaned the IMPC data and
-- the supporting files, then split them into 16 tables, saved as CSVs
-- in db_tables/:
--   * 03_metadata_cleaning.qmd: 14 tables of background information
--     from the supporting files (procedures, parameters, diseases,
--     homology and the query genes)
--   * 04_split.qmd: 2 tables of experimental results from the cleaned
--     IMPC data (analysis and lacz_expression)
--
-- This script builds the empty database for those tables. Each table
-- stores one kind of thing (genes, parameters, analyses...), one per
-- row, so every fact is stored once. Tables are linked by IDs
-- (foreign keys), and MySQL enforces these links: for example, it will
-- not accept an analysis whose gene is not in the gene table.
--
-- Column names, data types and allowed values follow the IMPC SOP
-- (e.g. strain_name, pvalue between 0 and 1, the 9 SOP strains). Text
-- columns are at least as long as the SOP maximum, so no valid value
-- is rejected; the exact SOP lengths were already checked in R
-- (02_data_cleaning, section 7.2).
--
-- How the tables connect (everything links back to gene)
-- ------------------------------------------------------
--   parameter_group ── parameter_group_map ── parameter ── impc_procedure
--                                                  │
--   lacz_expression ── analysis ───────────────────┘
--                         │
--   query_gene ────────── gene ── human_gene
--                         │  │
--      disease ── gene_disease ── disease_model_genotype
--                         │
--   species ── ensembl_gene ── homology
--
-- Order to run
-- ------------
--   1. schema.sql   (this file: creates the empty tables)
--   2. load.sql     (fills them from db_tables/)
--   3. queries.sql  (answers the collaborator's questions)
--
-- Parent tables are created before child tables, because a foreign key
-- can only point to a table that already exists.
-- =====================================================================


-- Start from a clean database, so the script can be re-run safely
DROP DATABASE IF EXISTS impc_group10;
CREATE DATABASE impc_group10 CHARACTER SET utf8mb4 COLLATE utf8mb4_unicode_ci;
USE impc_group10;


-- =====================================================================
-- 1. PARENT TABLES
-- These do not depend on any other table, so they are created first.
-- =====================================================================

-- ---------------------------------------------------------------------
-- species: the species in the homology data (mouse, human, macaque)
-- Source: bespoke homology task (03_metadata_cleaning, section 7)
-- ---------------------------------------------------------------------
CREATE TABLE species (
  species_id       INT          NOT NULL,
  common_name      VARCHAR(20)  NOT NULL,
  scientific_name  VARCHAR(50)  NOT NULL,
  ensembl_prefix   VARCHAR(10)  NOT NULL,   -- e.g. ENSMUSG for mouse
  PRIMARY KEY (species_id),
  UNIQUE KEY uq_species_name (common_name)
) ENGINE = InnoDB COMMENT = 'Species in the homology data; add a row per new species';

-- ---------------------------------------------------------------------
-- impc_procedure: the 51 IMPC phenotyping procedures (tests)
-- Source: IMPC_procedure.txt (03_metadata_cleaning, section 3.2)
-- Named impc_procedure because PROCEDURE is a reserved word in MySQL
-- ---------------------------------------------------------------------
CREATE TABLE impc_procedure (
  procedure_id    INT           NOT NULL,
  procedure_name  VARCHAR(100)  NOT NULL,
  description     TEXT          NULL,
  is_mandatory    BOOLEAN       NOT NULL,
  PRIMARY KEY (procedure_id),
  UNIQUE KEY uq_procedure_name (procedure_name)
) ENGINE = InnoDB COMMENT = 'The 51 IMPC phenotyping procedures';

-- ---------------------------------------------------------------------
-- gene: every mouse gene, once, keyed by its MGI accession ID
-- This is the hub of the database: analysis, diseases, homology and
-- the query genes all link here through mgi_id.
-- Source: cleaned IMPC data + disease file (03_metadata_cleaning, section 6)
-- ---------------------------------------------------------------------
CREATE TABLE gene (
  mgi_id        VARCHAR(15)  NOT NULL,
  gene_symbol   VARCHAR(30)  NOT NULL,
  in_impc_data  BOOLEAN      NOT NULL,      -- TRUE if the gene appears in the IMPC analyses
  PRIMARY KEY (mgi_id),
  INDEX idx_gene_symbol (gene_symbol),      -- Speeds up searching by symbol (e.g. in Shiny)
  CONSTRAINT chk_gene_mgi CHECK (mgi_id REGEXP '^MGI:[0-9]+$')
) ENGINE = InnoDB COMMENT = 'Mouse genes keyed by MGI accession';

-- ---------------------------------------------------------------------
-- disease: Disease Ontology terms, once each
-- Source: Disease_information.txt (03_metadata_cleaning, section 5)
-- ---------------------------------------------------------------------
CREATE TABLE disease (
  doid          VARCHAR(20)   NOT NULL,
  disease_name  VARCHAR(200)  NOT NULL,
  PRIMARY KEY (doid),
  CONSTRAINT chk_doid CHECK (doid REGEXP '^DOID:[0-9]+$')
) ENGINE = InnoDB COMMENT = 'Disease Ontology terms';

-- ---------------------------------------------------------------------
-- human_gene: the human version (ortholog) of each mouse gene
-- One human gene per mouse gene, so mgi_id is unique
-- Source: Disease_information.txt (03_metadata_cleaning, section 5)
-- ---------------------------------------------------------------------
CREATE TABLE human_gene (
  hgnc_id       VARCHAR(15)   NOT NULL,
  human_symbol  VARCHAR(30)   NOT NULL,
  human_name    VARCHAR(150)  NULL,
  mgi_id        VARCHAR(15)   NOT NULL,
  PRIMARY KEY (hgnc_id),
  UNIQUE KEY uq_human_gene_mgi (mgi_id),
  CONSTRAINT fk_human_gene_mouse FOREIGN KEY (mgi_id) REFERENCES gene (mgi_id)
) ENGINE = InnoDB COMMENT = 'Human genes with a one-to-one mouse ortholog';

-- ---------------------------------------------------------------------
-- ensembl_gene: Ensembl gene IDs for all species in the homology task
-- Mouse genes are linked to gene through mgi_id (NULL for other species)
-- Source: bespokeTask_hml.txt (03_metadata_cleaning, section 7)
-- ---------------------------------------------------------------------
CREATE TABLE ensembl_gene (
  ensembl_gene_id  VARCHAR(20)  NOT NULL,
  species_id       INT          NOT NULL,
  gene_name        VARCHAR(30)  NULL,
  mgi_id           VARCHAR(15)  NULL,
  PRIMARY KEY (ensembl_gene_id),
  INDEX idx_ensembl_mgi (mgi_id),
  INDEX idx_ensembl_name (gene_name),
  CONSTRAINT fk_ensembl_species FOREIGN KEY (species_id) REFERENCES species (species_id),
  CONSTRAINT fk_ensembl_mgi     FOREIGN KEY (mgi_id)     REFERENCES gene (mgi_id)
) ENGINE = InnoDB COMMENT = 'Ensembl genes of all species (bespoke homology task)';

-- ---------------------------------------------------------------------
-- parameter_group: our groupings of parameters (weight, images, brain...)
-- Source: rules defined in 03_metadata_cleaning, section 4
-- ---------------------------------------------------------------------
CREATE TABLE parameter_group (
  group_id    INT           NOT NULL,
  group_name  VARCHAR(30)   NOT NULL,
  rule        VARCHAR(150)  NOT NULL,       -- How parameters were assigned to the group
  PRIMARY KEY (group_id),
  UNIQUE KEY uq_group_name (group_name)
) ENGINE = InnoDB COMMENT = 'Parameter groupings: weight, images, brain + 9 more';

-- ---------------------------------------------------------------------
-- parameter: every parameter (what was measured), once per parameter_id
-- Linked to its procedure. procedure_source records whether the link
-- came from the IMPC catalogue or was inferred from the ID code.
-- Source: IMPC_parameter_description.txt + cleaned data
--         (03_metadata_cleaning, section 3.4)
-- ---------------------------------------------------------------------
CREATE TABLE parameter (
  parameter_id       VARCHAR(30)   NOT NULL,
  parameter_name     VARCHAR(200)  NOT NULL,   -- SOP: parameter_name up to 200 characters
  procedure_id       INT           NULL,    -- NULL when the procedure is unknown
  procedure_source   VARCHAR(30)   NULL,
  in_impc_catalogue  BOOLEAN       NOT NULL,
  PRIMARY KEY (parameter_id),
  INDEX idx_parameter_name (parameter_name),
  CONSTRAINT fk_parameter_procedure FOREIGN KEY (procedure_id) REFERENCES impc_procedure (procedure_id),
  CONSTRAINT chk_procedure_source CHECK (procedure_source IN ('catalogue', 'inferred_from_id_code'))
) ENGINE = InnoDB COMMENT = 'One row per parameter_id';


-- =====================================================================
-- 2. CHILD TABLES
-- These point to the parent tables above through foreign keys.
-- =====================================================================

-- ---------------------------------------------------------------------
-- analysis: the main data table - one row per IMPC analysis
-- (one knockout gene tested on one parameter, with its p-value).
-- "Analysis" is the IMPC's term for one experiment (hence analysis_id);
-- it is not a statistical analysis we carried out.
-- gene_symbol and parameter_name are not stored here, because they are
-- already in gene and parameter. parameter_name_unlinked keeps the name
-- only for rows with no parameter_id, so no data is lost.
-- Source: cleaned_data.csv (04_split)
-- ---------------------------------------------------------------------
CREATE TABLE analysis (
  analysis_id              VARCHAR(15)   NOT NULL,
  mgi_id                   VARCHAR(15)   NOT NULL,   -- Which gene was knocked out
  parameter_id             VARCHAR(30)   NULL,       -- What was measured
  parameter_name_unlinked  VARCHAR(200)  NULL,       -- SOP limit (200)
  strain_name              VARCHAR(30)   NOT NULL,
  mouse_life_stage         VARCHAR(20)   NULL,
  pvalue                   DOUBLE        NULL,
  allele_symbol            VARCHAR(50)   NULL,
  source_file              VARCHAR(30)   NOT NULL,   -- Raw file the row came from (traceability)
  PRIMARY KEY (analysis_id),
  INDEX idx_analysis_mgi (mgi_id),
  INDEX idx_analysis_parameter (parameter_id),
  INDEX idx_analysis_pvalue (pvalue),                -- Speeds up "significant results" queries
  CONSTRAINT fk_analysis_gene      FOREIGN KEY (mgi_id)       REFERENCES gene (mgi_id),
  CONSTRAINT fk_analysis_parameter FOREIGN KEY (parameter_id) REFERENCES parameter (parameter_id),
  -- The rules below repeat the SOP rules we applied in 02_data_cleaning,
  -- so the database itself refuses any value that breaks them
  CONSTRAINT chk_analysis_id     CHECK (analysis_id REGEXP '^an[0-9]{10}$'),
  CONSTRAINT chk_analysis_pvalue CHECK (pvalue BETWEEN 0 AND 1),
  CONSTRAINT chk_analysis_strain CHECK (strain_name IN (
      'B6Brd;B6Dnk;B6N-Tyr<c-Brd>', 'C57BL/6Brd-Tyr<c-Brd>', 'C57BL/6Dnk',
      'C57BL/6JTyr;C57BL/6N', 'C57BL/6N', 'C57BL/6NCrl', 'C57BL/6NJ',
      'C57BL/6NTac', 'C57BL/6NTacDen')),
  CONSTRAINT chk_analysis_stage CHECK (mouse_life_stage IN (
      'E9.5', 'E12.5', 'E15.5', 'E18.5', 'Early adult', 'Middle aged adult', 'Late adult'))
) ENGINE = InnoDB COMMENT = 'One row per IMPC analysis (knockout gene x parameter)';

-- ---------------------------------------------------------------------
-- lacz_expression: LacZ reporter results, one row per analysis per tissue
-- The 11 lacz_* columns of the raw data were turned into rows (wide to
-- long), so tissues can be queried with a simple filter.
-- Missing values have no row (absence = no data for that tissue).
-- Source: cleaned_data.csv (04_split)
-- ---------------------------------------------------------------------
CREATE TABLE lacz_expression (
  analysis_id  VARCHAR(15)  NOT NULL,
  tissue       VARCHAR(20)  NOT NULL,
  expression   VARCHAR(25)  NOT NULL,
  PRIMARY KEY (analysis_id, tissue),       -- One result per tissue per analysis
  INDEX idx_lacz_tissue_expr (tissue, expression),
  CONSTRAINT fk_lacz_analysis FOREIGN KEY (analysis_id) REFERENCES analysis (analysis_id),
  CONSTRAINT chk_lacz_tissue CHECK (tissue IN (
      'blood', 'brain', 'colon', 'eye', 'heart', 'kidney', 'liver', 'lung',
      'skeletal_muscle', 'skin', 'vascular_system')),
  CONSTRAINT chk_lacz_expression CHECK (expression IN (
      'expression', 'no expression', 'ambiguous', 'imageOnly', 'No data', 'tissue not available'))
) ENGINE = InnoDB COMMENT = 'LacZ reporter expression: one row per analysis per tissue';

-- ---------------------------------------------------------------------
-- parameter_variant: every row of the parameter description file
-- The file lists some parameters several times (different versions),
-- so all versions are kept here and linked to the single parameter row.
-- Source: IMPC_parameter_description.txt (03_metadata_cleaning, section 3.3)
-- ---------------------------------------------------------------------
CREATE TABLE parameter_variant (
  impc_parameter_orig_id  INT           NOT NULL,
  parameter_id            VARCHAR(30)   NOT NULL,
  name                    VARCHAR(200)  NOT NULL,   -- Same limit as parameter_name
  description             TEXT          NULL,
  PRIMARY KEY (impc_parameter_orig_id),
  CONSTRAINT fk_variant_parameter FOREIGN KEY (parameter_id) REFERENCES parameter (parameter_id)
) ENGINE = InnoDB COMMENT = 'Every row of IMPC_parameter_description (versions of a parameter)';

-- ---------------------------------------------------------------------
-- parameter_group_map: which parameter belongs to which group
-- A link table, because one parameter can be in several groups
-- (many-to-many)
-- ---------------------------------------------------------------------
CREATE TABLE parameter_group_map (
  parameter_id  VARCHAR(30)  NOT NULL,
  group_id      INT          NOT NULL,
  PRIMARY KEY (parameter_id, group_id),
  INDEX idx_pgm_group (group_id),
  CONSTRAINT fk_pgm_parameter FOREIGN KEY (parameter_id) REFERENCES parameter (parameter_id),
  CONSTRAINT fk_pgm_group     FOREIGN KEY (group_id)     REFERENCES parameter_group (group_id)
) ENGINE = InnoDB COMMENT = 'Many-to-many: a parameter can belong to several groups';

-- ---------------------------------------------------------------------
-- gene_disease: which mouse gene is linked to which disease
-- A link table, because one gene can have many diseases and one
-- disease many genes (many-to-many)
-- ---------------------------------------------------------------------
CREATE TABLE gene_disease (
  gene_disease_id  INT          NOT NULL,
  mgi_id           VARCHAR(15)  NOT NULL,
  doid             VARCHAR(20)  NOT NULL,
  PRIMARY KEY (gene_disease_id),
  UNIQUE KEY uq_gene_disease (mgi_id, doid),   -- Each gene-disease pair once
  INDEX idx_gd_doid (doid),
  CONSTRAINT fk_gd_gene    FOREIGN KEY (mgi_id) REFERENCES gene (mgi_id),
  CONSTRAINT fk_gd_disease FOREIGN KEY (doid)   REFERENCES disease (doid)
) ENGINE = InnoDB COMMENT = 'Gene-disease associations';

-- ---------------------------------------------------------------------
-- disease_model_genotype: the mouse model genotypes for each
-- gene-disease pair. In the raw file these were packed into one cell
-- (separated by |), so we split them into one row each.
-- ---------------------------------------------------------------------
CREATE TABLE disease_model_genotype (
  gene_disease_id  INT          NOT NULL,
  genotype_id      VARCHAR(15)  NOT NULL,
  PRIMARY KEY (gene_disease_id, genotype_id),
  CONSTRAINT fk_dmg_gene_disease FOREIGN KEY (gene_disease_id) REFERENCES gene_disease (gene_disease_id)
) ENGINE = InnoDB COMMENT = 'MGI mouse model genotypes per gene-disease pair';

-- ---------------------------------------------------------------------
-- homology: each mouse gene and its homolog in another species
-- Both IDs point to ensembl_gene
-- Source: bespokeTask_hml.txt (03_metadata_cleaning, section 7)
-- ---------------------------------------------------------------------
CREATE TABLE homology (
  mouse_ensembl_id      VARCHAR(20)  NOT NULL,
  homolog_ensembl_id    VARCHAR(20)  NOT NULL,
  homology_type         ENUM('ortholog_one2one', 'ortholog_one2many', 'ortholog_many2many') NOT NULL,
  percent_identity      DOUBLE       NOT NULL,
  last_common_ancestor  VARCHAR(30)  NOT NULL,
  PRIMARY KEY (mouse_ensembl_id, homolog_ensembl_id),
  INDEX idx_homolog (homolog_ensembl_id),
  CONSTRAINT fk_hom_mouse   FOREIGN KEY (mouse_ensembl_id)   REFERENCES ensembl_gene (ensembl_gene_id),
  CONSTRAINT fk_hom_homolog FOREIGN KEY (homolog_ensembl_id) REFERENCES ensembl_gene (ensembl_gene_id),
  CONSTRAINT chk_hom_identity CHECK (percent_identity BETWEEN 0 AND 100)
) ENGINE = InnoDB COMMENT = 'Mouse gene -> homolog in another species';

-- ---------------------------------------------------------------------
-- query_gene: the collaborator's genes of interest
-- A "bookmark" table: all genes are kept in the database, and queries
-- join to this table to focus on these genes. Adding a new gene of
-- interest only needs one new row here.
-- Source: group10_query_genes.csv (03_metadata_cleaning, section 8)
-- ---------------------------------------------------------------------
CREATE TABLE query_gene (
  gene_symbol  VARCHAR(30)  NOT NULL,
  mgi_id       VARCHAR(15)  NOT NULL,
  PRIMARY KEY (gene_symbol),
  CONSTRAINT fk_query_gene FOREIGN KEY (mgi_id) REFERENCES gene (mgi_id)
) ENGINE = InnoDB COMMENT = 'The collaborator genes of interest';


-- =====================================================================
-- 3. VIEWS
-- A view is a saved query that looks like a table. These join the
-- split tables back together, so the queries and the Shiny app can
-- read the data in one place without repeating the joins.
-- There is one view per topic whose join is long and used repeatedly:
-- analyses, parameter groups, gene-disease links and homology.
-- Simple joins (e.g. lacz_expression to analysis) are written directly
-- in the queries instead.
-- =====================================================================

-- ---------------------------------------------------------------------
-- v_analysis_detail: each analysis with its gene symbol, parameter name
-- and procedure, plus -log10(p) for plotting
-- ---------------------------------------------------------------------
CREATE VIEW v_analysis_detail AS
SELECT a.analysis_id, a.mgi_id, g.gene_symbol, a.allele_symbol,
       a.strain_name, a.mouse_life_stage,
       a.parameter_id, COALESCE(p.parameter_name, a.parameter_name_unlinked) AS parameter_name,
       pr.procedure_name, a.pvalue,
       -LOG10(GREATEST(a.pvalue, 1e-300)) AS neg_log10_p   -- GREATEST avoids log10(0)
FROM analysis a
JOIN gene g                 ON g.mgi_id = a.mgi_id
LEFT JOIN parameter p       ON p.parameter_id = a.parameter_id      -- LEFT JOIN keeps rows with no parameter_id
LEFT JOIN impc_procedure pr ON pr.procedure_id = p.procedure_id;

-- ---------------------------------------------------------------------
-- v_parameter_groups: each parameter with all its groups in one cell
-- ---------------------------------------------------------------------
CREATE VIEW v_parameter_groups AS
SELECT p.parameter_id, p.parameter_name,
       GROUP_CONCAT(pg.group_name ORDER BY pg.group_name SEPARATOR ', ') AS parameter_groups
FROM parameter p
JOIN parameter_group_map m ON m.parameter_id = p.parameter_id
JOIN parameter_group pg    ON pg.group_id = m.group_id
GROUP BY p.parameter_id, p.parameter_name;

-- ---------------------------------------------------------------------
-- v_gene_disease: each gene-disease pair with the human gene and the
-- number of mouse model genotypes
-- ---------------------------------------------------------------------
CREATE VIEW v_gene_disease AS
SELECT g.mgi_id, g.gene_symbol, hg.hgnc_id, hg.human_symbol, d.doid, d.disease_name,
       COUNT(dmg.genotype_id) AS n_mouse_model_genotypes
FROM gene_disease gd
JOIN gene g                          ON g.mgi_id = gd.mgi_id
JOIN disease d                       ON d.doid = gd.doid
LEFT JOIN human_gene hg              ON hg.mgi_id = gd.mgi_id
LEFT JOIN disease_model_genotype dmg ON dmg.gene_disease_id = gd.gene_disease_id
GROUP BY g.mgi_id, g.gene_symbol, hg.hgnc_id, hg.human_symbol, d.doid, d.disease_name;

-- ---------------------------------------------------------------------
-- v_gene_homology: each mouse gene with its homologs in other species
-- ---------------------------------------------------------------------
CREATE VIEW v_gene_homology AS
SELECT mg.mgi_id, mg.gene_name AS mouse_symbol, h.mouse_ensembl_id,
       sp.common_name AS species, h.homolog_ensembl_id, hg.gene_name AS homolog_symbol,
       h.homology_type, h.percent_identity, h.last_common_ancestor
FROM homology h
JOIN ensembl_gene mg ON mg.ensembl_gene_id = h.mouse_ensembl_id
JOIN ensembl_gene hg ON hg.ensembl_gene_id = h.homolog_ensembl_id
JOIN species sp      ON sp.species_id = hg.species_id;
