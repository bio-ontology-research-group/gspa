#!/usr/bin/env python3
"""DEV-ONLY schema & exact vocabulary reconciliation check for Step 4A (ZERO sealed rows ever read!)."""
from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
DUCKDB = "/project/k10018/sw/bin/duckdb"

TARGETS_SYS = ROOT / "gspa-v9.6/eval/stage_b/targets_systems.tsv"
VOCAB_DEV = ROOT / "gspa-v9.6/eval/stage_b/systems_vocabulary_dev.tsv"
V81_CANON = ROOT / "gspa-v8.1/release/v81_canon_amr_def_master.parquet"
V81_DARK = ROOT / "gspa-v8.1/release/v81_dark_honest_master.parquet"
V81_PHMM = ROOT / "gspa-v8.1/release/v81_p_novel_profile_hmm_master.parquet"
V93_VOCAB = ROOT / "gspa-v9.3/release/v93_16p7m_fam_vocab.parquet"

sql = f"""
SET threads = 16;
CREATE TEMP TABLE dev_sys AS
SELECT fam_id FROM read_csv('{TARGETS_SYS}', delim='\t', header=true) WHERE part = 'dev';

SELECT '=== Sample DEV rows in v81_canon_amr_def_master (non-empty df/padloc/amr) ===' AS s;
SELECT fam_id, has_padloc, padloc_name, has_df, df_name, has_amrfinder, has_amrprot, amr_type, amr_gene_symbol, amrprot_pident, amrprot_qcov
FROM read_parquet('{V81_CANON}')
WHERE fam_id IN (SELECT fam_id FROM dev_sys) AND (has_df = 1 OR has_padloc = 1)
LIMIT 15;

SELECT '=== Missing 157 DEV rows not in v81_canon: check v81_dark_honest_master schema & hits ===' AS s;
DESCRIBE SELECT * FROM read_parquet('{V81_DARK}');
SELECT COUNT(DISTINCT d.fam_id) AS n_missing_dev_in_dark
FROM dev_sys s
LEFT JOIN read_parquet('{V81_CANON}') c USING (fam_id)
INNER JOIN read_parquet('{V81_DARK}') d USING (fam_id)
WHERE c.fam_id IS NULL;

SELECT d.fam_id, d.bakta_expert_title, d.bakta_expert_pident, d.bakta_expert_qcov
FROM dev_sys s
LEFT JOIN read_parquet('{V81_CANON}') c USING (fam_id)
INNER JOIN read_parquet('{V81_DARK}') d USING (fam_id)
WHERE c.fam_id IS NULL
LIMIT 10;

SELECT '=== DESCRIBE v93_16p7m_fam_vocab ===' AS s;
DESCRIBE SELECT * FROM read_parquet('{V93_VOCAB}');
SELECT * FROM read_parquet('{V93_VOCAB}') LIMIT 5;
"""
subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
