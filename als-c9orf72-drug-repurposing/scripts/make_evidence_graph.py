#!/usr/bin/env python
"""Directed EVIDENCE graph for the C9 dissociation association claim.

Wording is association-based; "causal" is reserved for the TDP-43 knockdown
reference only. Edges are labelled by evidence class, including REFUTED edges.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

FIG = Path(__file__).resolve().parents[1] / "reports" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

nodes = {
    "expansion": (0.5, 0.92, "C9orf72 GGGGCC\nrepeat expansion"),
    "dose":      (0.5, 0.73, "C9orf72 expression LOSS\n(dose-graded)"),
    "prot":      (0.24, 0.50, "PROTEOSTASIS-STRESS program\nchaperone + UPR + CHOP/GADD34 ISR\n(C9-SELECTIVE)"),
    "tdp":       (0.76, 0.50, "TDP-43 loss-of-function\ntranscriptomic program\n(NOT C9-selective)"),
    "region":    (0.24, 0.27, "regional / cell-state\nvulnerability"),
    "path":      (0.5, 0.08, "motor-neuron degeneration\n(pathological outcome)"),
}
colors = {"expansion": "#3b3b3b", "dose": "#256074", "prot": "#B23A48",
          "tdp": "#6b7280", "region": "#7a5ca8", "path": "#333"}

# edges: (a, b, evidence_class, label)
edges = [
    ("expansion", "dose", "literature", "known: expansion lowers expression"),
    ("dose", "prot", "associated", "associated, dose-graded within-C9 (rho -0.74)"),
    ("dose", "tdp", "refuted", "tested: association NOT C9-selective"),
    ("prot", "region", "inferred", "aged brain, not young iPSC"),
    ("tdp", "prot", "refuted", "inverse / dissociated (rho -0.84)"),
    ("region", "path", "literature", "established ALS biology"),
    ("prot", "path", "hypothesized", "to be tested"),
]
estyle = {
    "associated":  ("#1a7a4c", "-", 2.4),
    "inferred":    ("#256074", (0, (5, 2)), 2.0),
    "literature":  ("#8a8f98", (0, (1, 2)), 1.8),
    "hypothesized": ("#c08a2a", (0, (1, 3)), 1.6),
    "refuted":     ("#b23a48", (0, (6, 3)), 2.0),
}

fig, ax = plt.subplots(figsize=(10, 8.6))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

def center(n):
    return nodes[n][0], nodes[n][1]

for a, b, ec, lab in edges:
    xa, ya = center(a); xb, yb = center(b)
    col, ls, lw = estyle[ec]
    ax.add_patch(FancyArrowPatch((xa, ya - 0.045), (xb, yb + 0.05),
                 arrowstyle="-|>", mutation_scale=16, color=col, lw=lw,
                 linestyle=ls, connectionstyle="arc3,rad=0.05", zorder=1))
    mx, my = (xa + xb) / 2, (ya + yb) / 2
    ax.text(mx, my, lab, fontsize=7.4, color=col, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85), zorder=3)

for n, (x, y, label) in nodes.items():
    w, h = 0.30, 0.11
    ax.add_patch(FancyBboxPatch((x - w/2, y - h/2), w, h, boxstyle="round,pad=0.012",
                 fc=colors[n], ec="none", alpha=0.93, zorder=2))
    ax.text(x, y, label, fontsize=8.2, color="white", ha="center", va="center",
            weight="bold", zorder=4)

leg = [Line2D([0], [0], color=estyle[k][0], lw=2.2, linestyle=estyle[k][1], label=k)
       for k in ["associated", "inferred", "literature", "hypothesized", "refuted"]]
ax.legend(handles=leg, loc="upper right", frameon=False, fontsize=8.5,
          title="evidence class", title_fontsize=9)
ax.set_title("C9orf72-ALS evidence graph — C9orf72-associated proteostasis program,\n"
             "transcriptionally dissociated from TDP-43 loss-of-function  "
             "(associations; not proof of causality)", fontsize=11, weight="bold")
fig.savefig(FIG / "c9_causal_evidence_graph.png", dpi=150, bbox_inches="tight")
print("wrote", FIG / "c9_causal_evidence_graph.png")
