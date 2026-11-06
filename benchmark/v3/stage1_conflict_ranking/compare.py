#!/usr/bin/env python3
"""Streamed paired comparison of two GSPA integrated TSV outputs for stage1_conflict_ranking.

Re-exports `gapfix_regression.compare` so callers can invoke
`python -m stage1_conflict_ranking.compare` or import from `stage1_conflict_ranking.compare`.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
if str(V3) not in sys.path:
    sys.path.insert(0, str(V3))

from gapfix_regression.compare import (  # noqa: E402,F401
    EC_TOP_CAP,
    EC_TOP_HEADER,
    PAIR_TSV_HEADER,
    PLACEHOLDER,
    REQUIRED_COLUMNS,
    TIMING_KEYS,
    compare_pair,
    files_identical,
    ledger_equal,
    load_protein_ids_file,
    main,
    sha256_file,
)

if __name__ == '__main__':
    sys.exit(main())
