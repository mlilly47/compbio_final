-- q4: data-quality findings that would break or distort q1-q3. One row per check that finds
-- something is NOT hidden: every check is listed with n_records (0 = clean).
WITH m  AS (SELECT * FROM models),
     dr AS (SELECT *, UPPER(TRIM(model_id)) AS nid, LOWER(TRIM(compound)) AS ncomp FROM drug_response),
     known AS (SELECT UPPER(TRIM(model_id)) AS nid FROM models),
     latest AS (SELECT nid, ncomp, MAX(released_at) AS max_at FROM dr GROUP BY nid, ncomp)
SELECT * FROM (
  SELECT 'models: duplicate model_id' AS check_name, COUNT(*) AS n_records, MIN(model_id) AS example
  FROM (SELECT model_id FROM m GROUP BY model_id HAVING COUNT(*) > 1) AS d
  UNION ALL SELECT 'models: id has spaces or lower case', COUNT(*), MIN(model_id)
  FROM m WHERE model_id <> UPPER(TRIM(model_id))
  UNION ALL SELECT 'models: id does not match ORG-XX-nnn', COUNT(*), MIN(model_id)
  FROM m WHERE NOT REGEXP_MATCHES(UPPER(TRIM(model_id)), '^ORG-[A-Z]{2}-[0-9]{3}$')
  UNION ALL SELECT 'models: patient_id not in patients', COUNT(*), MIN(model_id)
  FROM m WHERE patient_id IS NULL OR patient_id NOT IN (SELECT patient_id FROM patients)
  UNION ALL SELECT 'models: established_date in the future', COUNT(*), MIN(model_id)
  FROM m WHERE CAST(established_date AS DATE) > CURRENT_DATE
  UNION ALL SELECT 'models: tissue spelled several ways (case/space)', COUNT(*), MIN(k)
  FROM (SELECT LOWER(TRIM(tissue)) AS k FROM m GROUP BY 1 HAVING COUNT(DISTINCT tissue) > 1) AS d
  UNION ALL SELECT 'patients: duplicate patient_id', COUNT(*), MIN(patient_id)
  FROM (SELECT patient_id FROM patients GROUP BY patient_id HAVING COUNT(*) > 1) AS d
  UNION ALL SELECT 'patients: age outside 0-110 or missing', COUNT(*), MIN(patient_id)
  FROM patients WHERE age_at_collection IS NULL OR age_at_collection < 0 OR age_at_collection > 110
  UNION ALL SELECT 'variants: model_id not in models', COUNT(*), MIN(model_id)
  FROM variants WHERE UPPER(TRIM(model_id)) NOT IN (SELECT nid FROM known)
  UNION ALL SELECT 'variants: id only matches after trim/upper', COUNT(*), MIN(model_id)
  FROM variants WHERE model_id <> UPPER(TRIM(model_id)) AND UPPER(TRIM(model_id)) IN (SELECT nid FROM known)
  UNION ALL SELECT 'variants: duplicate model/gene/change', COUNT(*), MIN(model_id)
  FROM (SELECT model_id, gene, protein_change FROM variants GROUP BY 1, 2, 3 HAVING COUNT(*) > 1) AS d
  UNION ALL SELECT 'variants: vaf missing or outside 0-1', COUNT(*), MIN(model_id)
  FROM variants WHERE vaf IS NULL OR vaf < 0 OR vaf > 1
  UNION ALL SELECT 'variants: protein_change written p.G12C style', COUNT(*), MIN(model_id)
  FROM variants WHERE UPPER(TRIM(protein_change)) LIKE 'P.%'
  UNION ALL SELECT 'copy_number: model_id not in models', COUNT(*), MIN(model_id)
  FROM copy_number WHERE UPPER(TRIM(model_id)) NOT IN (SELECT nid FROM known)
  UNION ALL SELECT 'copy_number: duplicate model/gene', COUNT(*), MIN(model_id)
  FROM (SELECT model_id, gene FROM copy_number GROUP BY 1, 2 HAVING COUNT(*) > 1) AS d
  UNION ALL SELECT 'copy_number: negative copy number', COUNT(*), MIN(model_id)
  FROM copy_number WHERE copy_number < 0
  UNION ALL SELECT 'expression: model_id not in models', COUNT(*), MIN(model_id)
  FROM expression WHERE UPPER(TRIM(model_id)) NOT IN (SELECT nid FROM known)
  UNION ALL SELECT 'expression: duplicate model/gene', COUNT(*), MIN(model_id)
  FROM (SELECT model_id, gene FROM expression GROUP BY 1, 2 HAVING COUNT(*) > 1) AS d
  UNION ALL SELECT 'expression: negative or missing tpm', COUNT(*), MIN(model_id)
  FROM expression WHERE tpm IS NULL OR tpm < 0
  UNION ALL SELECT 'drug_response: model_id not in models', COUNT(*), MIN(model_id)
  FROM dr WHERE nid NOT IN (SELECT nid FROM known)
  UNION ALL SELECT 'drug_response: id only matches after trim/upper', COUNT(*), MIN(model_id)
  FROM dr WHERE model_id <> nid AND nid IN (SELECT nid FROM known)
  UNION ALL SELECT 'drug_response: compound name differs by case/space', COUNT(*), MIN(compound)
  FROM dr WHERE compound <> ncomp
  UNION ALL SELECT 'drug_response: duplicate model/compound/release', COUNT(*), MIN(nid)
  FROM (SELECT nid, ncomp, release_id FROM dr GROUP BY 1, 2, 3 HAVING COUNT(*) > 1) AS d
  UNION ALL SELECT 'drug_response: two releases share the latest released_at', COUNT(*), MIN(nid)
  FROM (SELECT d.nid, d.ncomp FROM dr AS d JOIN latest AS l
          ON l.nid = d.nid AND l.ncomp = d.ncomp AND l.max_at = d.released_at
        GROUP BY d.nid, d.ncomp HAVING COUNT(DISTINCT d.release_id) > 1) AS t
  UNION ALL SELECT 'drug_response: released_at missing or in the future', COUNT(*), MIN(model_id)
  FROM dr WHERE released_at IS NULL OR CAST(released_at AS DATE) > CURRENT_DATE
  UNION ALL SELECT 'drug_response: auc missing or negative', COUNT(*), MIN(model_id)
  FROM dr WHERE auc IS NULL OR auc < 0
  UNION ALL SELECT 'drug_response: ic50 <= 0', COUNT(*), MIN(model_id)
  FROM dr WHERE ic50_um IS NOT NULL AND ic50_um <= 0
  UNION ALL SELECT 'drug_response: ic50 missing but not marked censored', COUNT(*), MIN(model_id)
  FROM dr WHERE ic50_um IS NULL AND NOT COALESCE(ic50_censored, FALSE)
  UNION ALL SELECT 'models with no drug_response', COUNT(*), MIN(model_id)
  FROM models WHERE UPPER(TRIM(model_id)) NOT IN (SELECT nid FROM dr)
) AS checks
ORDER BY n_records DESC, check_name;
