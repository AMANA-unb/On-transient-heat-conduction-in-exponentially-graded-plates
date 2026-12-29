#!/usr/bin/env python3
"""Generate figures and CSV data, computing Figure 2 verification data if absent.

The printed JSON report uses filenames relative to the output directory.

Examples:
    python scripts/figures.py
    python scripts/figures.py --output-dir output --fig2-json path/to/verification_fig2.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import shutil
import sys
from typing import Any


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT / "src"))

from graded_plate.plots import generate_figures  # noqa: E402


def _run_verifier(output_path: Path) -> dict[str, Any]:
    source = Path(__file__).with_name("verify_fig2.py")
    spec = importlib.util.spec_from_file_location("graded_plate_verify_fig2", source)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to import the Figure 2 verifier at {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module.run_verification(output_path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=REPOSITORY_ROOT / "output",
                        help="Destination for figures and data (default: repository/output)")
    parser.add_argument("--fig2-json", type=Path,
                        help="Existing verification JSON; copied into the output directory")
    args = parser.parse_args()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    verification_path = output_dir / "verification_fig2.json"
    if args.fig2_json is not None:
        source = args.fig2_json.resolve()
        if not source.is_file():
            parser.error(f"Figure 2 JSON does not exist: {source}")
        if source != verification_path:
            shutil.copy2(source, verification_path)
    if not verification_path.is_file():
        print("Computing the Figure 2 verification data...", file=sys.stderr)
        _run_verifier(verification_path)
    report = generate_figures(output_dir)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
