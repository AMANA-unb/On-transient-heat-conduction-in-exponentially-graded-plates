#!/usr/bin/env python3
"""Reproduce Table 1, preserving numerical values before display rounding."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY / "src"))

from graded_plate.high_precision import generate_table1  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=REPOSITORY / "output",
                        help="Destination for CSV, JSON and LaTeX (default: repository/output).")
    args = parser.parse_args()
    result = generate_table1(args.output_dir)
    print(json.dumps(result, indent=2))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
