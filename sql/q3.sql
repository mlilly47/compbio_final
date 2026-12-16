-- q3: per compound, over CURRENT results only (one row per model x compound), models that exist
-- in `models` only. n_models counts distinct models, so every model counts once.
WITH current_results AS (
  SELECT model_id, compound, auc, ic50_censored
  FROM (
    SELECT UPPER(TRIM(model_id)) AS model_id, LOWER(TRIM(compound)) AS compound, auc, ic50_censored,
           ROW_NUMBER() OVER (PARTITION BY UPPER(TRIM(model_id)), LOWER(TRIM(compound))
                              ORDER BY released_at DESC NULLS LAST, release_id DESC, auc) AS rn
    FROM drug_response
  ) AS x
  WHERE rn = 1
    AND model_id IN (SELECT UPPER(TRIM(model_id)) FROM models)
),
ranked AS (
  SELECT compound, auc,
         ROW_NUMBER() OVER (PARTITION BY compound ORDER BY auc) AS rn,
         COUNT(auc)   OVER (PARTITION BY compound)              AS n
  FROM current_results
  WHERE auc IS NOT NULL
),
med AS (
  SELECT compound, AVG(auc) AS median_auc
  FROM ranked
  WHERE rn IN (FLOOR((n + 1) / 2), FLOOR((n + 2) / 2))
  GROUP BY compound
)
SELECT c.compound,
       COUNT(DISTINCT c.model_id)                                         AS n_models_tested,
       COUNT(DISTINCT CASE WHEN c.ic50_censored THEN c.model_id END)      AS n_censored_ic50,
       COUNT(c.auc)                                                       AS n_with_auc,
       m.median_auc
FROM current_results AS c
LEFT JOIN med AS m ON m.compound = c.compound
GROUP BY c.compound, m.median_auc
ORDER BY c.compound;
