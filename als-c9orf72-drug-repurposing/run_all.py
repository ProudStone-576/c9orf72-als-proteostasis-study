#!/usr/bin/env python
"""run_all: single entrypoint for the reproducible pipeline.

Currently runs the SYNTHETIC end-to-end demo. Real-data stages are gated and
must be enabled only after datasets are manually reviewed and approved
(see protocol/research_protocol.md and data/ access rules).

Usage:
    python run_all.py            # run synthetic demo
    python run_all.py --version  # print package versions and exit
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from src.config import Config
from src.pipeline import run_synthetic_demo
from src.utils import log_versions


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="ALS C9orf72 drug-repurposing pipeline")
    parser.add_argument("--version", action="store_true", help="print package versions and exit")
    parser.add_argument("--quiet", action="store_true", help="reduce logging")
    parser.add_argument("--real", action="store_true",
                        help="run the REAL data pipeline (GSE67196 -> DE -> LINCS "
                             "reversal -> prioritization). Needs network.")
    args = parser.parse_args(argv)

    if args.version:
        print(log_versions())
        return 0

    if args.real:
        # Real pipeline: each stage is its own reproducible script.
        import subprocess
        root = Path(__file__).resolve().parent
        steps = [
            [sys.executable, str(root/"scripts"/"prep_real_data.py")],
            [sys.executable, str(root/"run_real_analysis.py")],
            [sys.executable, str(root/"run_compound_reversal.py")],
            [sys.executable, str(root/"run_prioritization_real.py")],
            [sys.executable, str(root/"run_replication.py")],
            [sys.executable, str(root/"run_c9_specific_analysis.py")],
            [sys.executable, str(root/"run_discovery_deep.py")],
            [sys.executable, str(root/"run_module_validation.py")],
        ]
        for cmd in steps:
            print(f"\n=== RUN {cmd[-1]} ===")
            rc = subprocess.call(cmd, cwd=str(root))
            if rc != 0:
                print(f"step failed ({rc}): {cmd[-1]}")
                return rc
        print("\n=== REAL PIPELINE COMPLETE ===")
        print("See reports/final/FINAL_REPORT.md. HYPOTHESIS ONLY — no clinical claims.")
        return 0

    config = Config.load()
    summary = run_synthetic_demo(config, verbose=not args.quiet)
    print("\n=== SYNTHETIC DEMO COMPLETE ===")
    print(f"Top reversal compound: {summary['top_reversal_compound']}")
    print(f"Top prioritized candidate: {summary['top_candidate']}")
    print("Reminder: all results are SYNTHETIC. No biological/clinical conclusions.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
