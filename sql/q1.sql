-- q1: current result per model x compound = the record from the most recent data release.
-- Keys are normalised (TRIM/UPPER, TRIM/LOWER) so ' org-cr-031' and 'ORG-CR-031' are the same model.
-- Ties on released_at are broken by release_id (highest wins) so exactly one row survives.
SELECT model_id, compound, auc, ic50_um, ic50_censored, release_id, released_at
FROM (
  SELECT UPPER(TRIM(model_id))  AS model_id,
         LOWER(TRIM(compound))  AS compound,
         auc, ic50_um, ic50_censored, release_id, released_at,
         ROW_NUMBER() OVER (
           PARTITION BY UPPER(TRIM(model_id)), LOWER(TRIM(compound))
           ORDER BY released_at DESC NULLS LAST, release_id DESC, auc) AS rn
  FROM drug_response
) AS latest
WHERE rn = 1
ORDER BY model_id, compound;
