#!/usr/bin/env python
"""reproduce.py - ONE command that regenerates every figure, table, and JSON
result in this project from public data.

    python reproduce.py            # run the full pipeline in order
    python reproduce.py --list     # print the ordered stage list and exit
    python reproduce.py --from 7   # resume from stage 7

Requires network access (downloads public GEO data; queries Enrichr + mygene).
Nothing here makes clinical claims; hypothesis generation only. A result that
cannot be rerun is just a confident-looking folder - this makes it rerunnable.
"""
from __future__ import annotations
import argparse, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable

# (stage_name, script, needs_network)
STAGES = [
    ("synthetic self-test",             "run_all.py",                    False),
    ("fetch + prep GSE67196",           "scripts/prep_real_data.py",     True),
    ("real DE + signatures + reversal", "run_real_analysis.py",          True),
    ("C9-specific proteostasis module", "run_c9_specific_analysis.py",   True),
    ("deep characterization",           "run_discovery_deep.py",         False),
    ("iPSC-neuron replication",         "run_replication.py",            True),
    ("external module validation",      "run_module_validation.py",      True),
    ("TDP-43 KD causal signature",      "scripts/build_tdp43_signature.py", True),
    ("C9->TDP-43 discovery+replication","run_c9_tdp43_discovery.py",      True),
    ("program dissociation test",       "run_dissociation_analysis.py",  False),
    ("Step-5 sorted-cell replication",  "run_step5_replication.py",      True),
    ("evidence graph figure",           "scripts/make_evidence_graph.py", False),
    ("visual abstract + figure set",    "scripts/make_figure_set.py",    False),
    ("package HTML report",             "scripts/build_report_html.py",  False),
]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true", help="list stages and exit")
    ap.add_argument("--from", dest="start", type=int, default=1,
                    help="resume from stage N (1-indexed)")
    args = ap.parse_args(argv)

    if args.list:
        for i, (name, script, net) in enumerate(STAGES, 1):
            print(f"  {i:2d}. {name:34s} [{script}]{'  (network)' if net else ''}")
        return 0

    print("=" * 70)
    print("REPRODUCING als-c9orf72-drug-repurposing  (hypothesis generation only)")
    print("=" * 70)
    t0 = time.time()
    for i, (name, script, net) in enumerate(STAGES, 1):
        if i < args.start:
            print(f"[skip] {i:2d}. {name}")
            continue
        path = ROOT / script
        if not path.exists():
            print(f"[warn] {i:2d}. {name}: {script} missing, skipping")
            continue
        print(f"\n{'='*70}\n[{i:2d}/{len(STAGES)}] {name}  ({script}){'  [network]' if net else ''}\n{'='*70}")
        rc = subprocess.call([PY, str(path)], cwd=str(ROOT))
        if rc != 0:
            print(f"\n[FAIL] stage {i} ({script}) exit={rc}. Fix and resume: "
                  f"python reproduce.py --from {i}")
            return rc
    print(f"\n{'='*70}\nDONE in {time.time()-t0:.0f}s. Outputs in reports/figures, "
          f"reports/tables, reports/final.\nHypothesis generation only; no clinical claims.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
