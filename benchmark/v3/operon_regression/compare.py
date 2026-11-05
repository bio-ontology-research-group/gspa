#!/usr/bin/env python3
"""Re-export paired comparison utilities from `gapfix_regression.compare`."""
from __future__ import annotations

from gapfix_regression.compare import (  # noqa: F401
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
    import sys

    sys.exit(main())
