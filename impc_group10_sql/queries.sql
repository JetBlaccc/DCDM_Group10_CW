-- =====================================================================
-- queries.sql  |  DCDM Group 10 (7BBG1003)
-- Answers the collaborator's questions about the genes of interest
-- (Cep83, Rimoc1, Aqp11, Itga8, Ppm1m)
-- =====================================================================
--
-- What this script does
-- ---------------------
-- The database stores all 28,424 analyses. Here we focus on the genes in
-- query_gene, by joining every question to that table. To study a
-- different gene, add a row to query_gene; no query needs changing.
--
-- The script has two parts:
--   Part A  creates one view per question (q1_ to q8_). The views are
--           saved in the database, so the Shiny app can read them too.
--   Part B  runs one SELECT per view, giving one result tab each.
--
-- The questions
-- -------------
--   Q1  How many analyses per gene, and how many are significant?
--   Q2  All information for every analysis
--   Q3  The significant phenotypes, strongest first
--   Q4  Which body systems (parameter groups) are affected?
--   Q5  Which human diseases is each gene linked to?
--   Q6  What are each gene's human and macaque homologs? (bespoke task)
--   Q7  In which tissues is each gene expressed (LacZ)?
--   Q8  A one-line summary per gene
--
-- Run after schema.sql and load.sql.
-- =====================================================================

USE impc_group10;

-- GROUP_CONCAT joins several values into one cell (e.g. all diseases of a
-- gene). By default MySQL cuts the result at 1,024 characters without
-- warning, so we raise the limit for this session.
SET SESSION group_concat_max_len = 100000;


-- =====================================================================
-- PART A - ONE VIEW PER QUESTION
-- Each view joins the tables needed for one question and keeps only the
-- genes in query_gene. Saving them as views means the Shiny app and the
-- report can reuse the same answers without rewriting the joins.
-- =====================================================================

-- ---------------------------------------------------------------------
-- Q1: every analysis of the genes of interest
-- LEFT JOIN keeps a gene even if it had no analyses, so no gene is
-- silently missing from the answer.
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q1_gene_overview AS
SELECT q.gene_symbol, q.mgi_id, a.analysis_id, a.parameter_id, a.pvalue
FROM query_gene q
LEFT JOIN analysis a ON a.mgi_id = q.mgi_id;


-- ---------------------------------------------------------------------
-- Q2: all information for each analysis of the genes of interest
-- Builds on v_analysis_detail (gene, parameter and procedure names) and
-- v_parameter_groups (the groups each parameter belongs to).
-- linked_to_disease is 1 if the gene has any human disease association.
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q2_all_results AS
SELECT v.gene_symbol,
       v.allele_symbol,
       v.strain_name,
       v.mouse_life_stage,
       v.parameter_id,
       v.parameter_name,
       pg.parameter_groups,
       v.procedure_name,
       v.pvalue,
       EXISTS (SELECT 1 FROM gene_disease gd WHERE gd.mgi_id = v.mgi_id) AS linked_to_disease
FROM v_analysis_detail v
JOIN query_gene q               ON q.mgi_id = v.mgi_id
LEFT JOIN v_parameter_groups pg ON pg.parameter_id = v.parameter_id;


-- ---------------------------------------------------------------------
-- Q3: the columns needed to describe phenotypes
-- The significance filter (p < @alpha) is applied in Part B, so the
-- threshold can be changed in one place.
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q3_significant_phenotypes AS
SELECT gene_symbol, parameter_name, parameter_groups, procedure_name,
       mouse_life_stage, pvalue
FROM q2_all_results;


-- ---------------------------------------------------------------------
-- Q4: the parameter group (body system) of each analysis
-- Uses the link table, because one parameter can belong to several
-- groups. Analyses with no parameter_id cannot be grouped and drop out.
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q4_affected_body_systems AS
SELECT q.gene_symbol, g.group_name, a.pvalue
FROM query_gene q
JOIN analysis a             ON a.mgi_id = q.mgi_id
JOIN parameter_group_map m  ON m.parameter_id = a.parameter_id
JOIN parameter_group g      ON g.group_id = m.group_id;


-- ---------------------------------------------------------------------
-- Q5: human diseases linked to each gene, with the human ortholog and
-- the number of mouse model genotypes (from v_gene_disease)
-- LEFT JOIN keeps genes with no known disease (shown with NULLs).
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q5_disease_links AS
SELECT q.gene_symbol, d.human_symbol, d.hgnc_id, d.doid, d.disease_name,
       d.n_mouse_model_genotypes
FROM query_gene q
LEFT JOIN v_gene_disease d ON d.mgi_id = q.mgi_id;


-- ---------------------------------------------------------------------
-- Q6 (bespoke task): human and macaque homologs of each gene,
-- with homology type, % identity and last common ancestor
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q6_homologs AS
SELECT q.gene_symbol, h.mouse_ensembl_id, h.species, h.homolog_ensembl_id,
       h.homolog_symbol, h.homology_type, h.percent_identity, h.last_common_ancestor
FROM query_gene q
LEFT JOIN v_gene_homology h ON h.mgi_id = q.mgi_id;


-- ---------------------------------------------------------------------
-- Q7: LacZ reporter expression per tissue for each gene
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q7_lacz_expression AS
SELECT q.gene_symbol, l.tissue, l.expression
FROM query_gene q
JOIN analysis a         ON a.mgi_id = q.mgi_id
JOIN lacz_expression l  ON l.analysis_id = a.analysis_id;


-- ---------------------------------------------------------------------
-- Q8: one-line summary per gene: number of significant analyses,
-- affected body systems, diseases and homologs
-- A view cannot read @alpha, so the threshold is written here as 0.05.
-- ---------------------------------------------------------------------
CREATE OR REPLACE VIEW q8_gene_summary AS
SELECT q.gene_symbol,
       (SELECT COUNT(*) FROM analysis a
         WHERE a.mgi_id = q.mgi_id AND a.pvalue < 0.05)                AS n_significant,
       (SELECT GROUP_CONCAT(DISTINCT g.group_name ORDER BY g.group_name SEPARATOR ', ')
          FROM analysis a
          JOIN parameter_group_map m ON m.parameter_id = a.parameter_id
          JOIN parameter_group g     ON g.group_id = m.group_id
         WHERE a.mgi_id = q.mgi_id AND a.pvalue < 0.05)                AS affected_body_systems,
       (SELECT GROUP_CONCAT(d.disease_name ORDER BY d.disease_name SEPARATOR '; ')
          FROM gene_disease gd JOIN disease d ON d.doid = gd.doid
         WHERE gd.mgi_id = q.mgi_id)                                   AS diseases,
       (SELECT GROUP_CONCAT(CONCAT(h.species, ' ', h.homolog_symbol, ' (',
                                   ROUND(h.percent_identity, 1), '%)')
                            ORDER BY h.species SEPARATOR ', ')
          FROM v_gene_homology h WHERE h.mgi_id = q.mgi_id)            AS homologs
FROM query_gene q;


-- =====================================================================
-- PART B - THE ANSWERS
-- Each SELECT reads one view and gives one result tab.
-- =====================================================================

-- Significance threshold, set once and used by every query below.
-- Note: many parameters are tested per gene, so some p < 0.05 results
-- are expected by chance; the p-values are reported so the reader can
-- judge, and the strongest results are listed first.
SET @alpha = 0.05;

-- Q1. How many analyses per gene, and how many reach significance?
-- title: Q1 gene overview
SELECT gene_symbol,
       mgi_id,
       COUNT(analysis_id)            AS n_analyses,
       COUNT(DISTINCT parameter_id)  AS n_parameters_tested,
       SUM(pvalue < @alpha)          AS n_significant,
       MIN(pvalue)                   AS best_pvalue
FROM q1_gene_overview
GROUP BY gene_symbol, mgi_id
ORDER BY gene_symbol;

-- Q2. All information for every analysis of the genes of interest
-- title: Q2 all results
SELECT q2_all_results.*, (pvalue < @alpha) AS is_significant
FROM q2_all_results
ORDER BY gene_symbol, pvalue;

-- Q3. Significant phenotypes only, strongest first
-- title: Q3 significant phenotypes
SELECT *
FROM q3_significant_phenotypes
WHERE pvalue < @alpha
ORDER BY gene_symbol, pvalue;

-- Q4. Which parameter groups (body systems) are affected for each gene?
-- title: Q4 affected body systems
SELECT gene_symbol,
       group_name,
       COUNT(*)     AS n_significant,
       MIN(pvalue)  AS best_pvalue
FROM q4_affected_body_systems
WHERE pvalue < @alpha
GROUP BY gene_symbol, group_name
ORDER BY gene_symbol, n_significant DESC, best_pvalue;

-- Q5. Which human diseases is each gene linked to?
-- title: Q5 disease links
SELECT *
FROM q5_disease_links
ORDER BY gene_symbol, disease_name;

-- Q6. Bespoke task: what are each gene's human and macaque homologs?
-- title: Q6 homologs (bespoke)
SELECT *
FROM q6_homologs
ORDER BY gene_symbol, species;

-- Q7. LacZ: in which tissues is each gene expressed?
-- 'imageOnly', 'No data' and 'tissue not available' give no answer
-- about expression, so only the three informative values are counted.
-- title: Q7 LacZ expression
SELECT gene_symbol,
       tissue,
       expression,
       COUNT(*) AS n_analyses
FROM q7_lacz_expression
WHERE expression IN ('expression', 'no expression', 'ambiguous')
GROUP BY gene_symbol, tissue, expression
ORDER BY gene_symbol, tissue, n_analyses DESC;

-- Q8. One-line summary per gene (for the report)
-- title: Q8 gene summary
SELECT *
FROM q8_gene_summary
ORDER BY gene_symbol;