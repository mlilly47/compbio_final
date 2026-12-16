-- q2: models with KRAS G12C at VAF >= 0.10 whose CURRENT sotorasib AUC is below the median
-- sotorasib AUC of ALL models of the same tissue that have a current sotorasib AUC.
-- The median is written with ROW_NUMBER so it runs unchanged in DuckDB and BigQuery.
WITH current_soto AS (
  SELECT model_id, auc
  FROM (
    SELECT UPPER(TRIM(model_id)) AS model_id, auc,
           ROW_NUMBER() OVER (PARTITION BY UPPER(TRIM(model_id))
                              ORDER BY released_at DESC NULLS LAST, release_id DESC, auc) AS rn
    FROM drug_response
    WHERE LOWER(TRIM(compound)) = 'sotorasib'
  ) AS x
  WHERE rn = 1
),
soto_by_tissue AS (            -- one row per model, with its tissue (models must exist in models)
  SELECT LOWER(TRIM(m.tissue)) AS tissue, m.model_id AS model_id, c.auc
  FROM current_soto AS c
  JOIN (SELECT UPPER(TRIM(model_id)) AS model_id, MIN(tissue) AS tissue FROM models GROUP BY 1) AS m
    ON m.model_id = c.model_id
  WHERE c.auc IS NOT NULL
),
ranked AS (
  SELECT tissue, auc,
         ROW_NUMBER() OVER (PARTITION BY tissue ORDER BY auc) AS rn,
         COUNT(*)     OVER (PARTITION BY tissue)              AS n
  FROM soto_by_tissue
),
tissue_median AS (
  SELECT tissue, AVG(auc) AS median_auc, MAX(n) AS n_models_in_tissue
  FROM ranked
  WHERE rn IN (FLOOR((n + 1) / 2), FLOOR((n + 2) / 2))
  GROUP BY tissue
),
kras AS (                      -- a model counts once, even if the variant is listed twice
  SELECT UPPER(TRIM(model_id)) AS model_id, MAX(vaf) AS kras_g12c_vaf
  FROM variants
  WHERE UPPER(TRIM(gene)) = 'KRAS'
    AND REGEXP_REPLACE(UPPER(TRIM(protein_change)), '^P[.]', '') = 'G12C'
    AND vaf >= 0.10
  GROUP BY 1
)
SELECT k.model_id, s.tissue, k.kras_g12c_vaf, s.auc AS sotorasib_auc,
       t.median_auc AS tissue_median_sotorasib_auc, t.n_models_in_tissue
FROM kras AS k
JOIN soto_by_tissue AS s ON s.model_id = k.model_id
JOIN tissue_median  AS t ON t.tissue   = s.tissue
WHERE s.auc < t.median_auc
ORDER BY s.tissue, s.auc;
