"""Structured literature / mechanism evidence map for C9orf72 ALS.

This is a curated, transparent scaffold for hypothesis framing -- NOT an
automated claim generator. Each row records the mechanism, key genes, molecular
consequence, evidence model, evidence strength, source, and limitations.
Sources are placeholders to be filled with real citations during review.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import List

import pandas as pd


@dataclass
class MechanismEvidence:
    mechanism: str
    key_genes: str
    molecular_consequence: str
    evidence_model: str          # e.g. iPSC-MN, mouse, postmortem, cell line
    evidence_strength: str       # {strong, moderate, limited, hypothesis}
    source: str                  # citation / accession placeholder
    limitations: str


def c9orf72_mechanism_map() -> pd.DataFrame:
    """Return the curated C9orf72 ALS mechanism evidence map."""
    rows: List[MechanismEvidence] = [
        MechanismEvidence(
            "RNA toxicity",
            "C9orf72, HNRNPA1, HNRNPH1, PURA, ADARB2",
            "GGGGCC repeat RNA foci sequester RNA-binding proteins, altering splicing.",
            "iPSC-MN, postmortem CNS",
            "strong",
            "REVIEW: add primary refs (e.g. repeat-RNA foci studies)",
            "Foci abundance vs toxicity link is correlative; tissue heterogeneity.",
        ),
        MechanismEvidence(
            "Dipeptide-repeat (DPR) toxicity",
            "C9orf72, poly-GR/PR targets, RPS/RPL genes",
            "RAN translation yields toxic DPRs disrupting translation and LLPS.",
            "iPSC-MN, Drosophila, mouse",
            "strong",
            "REVIEW: add DPR toxicity refs",
            "DPR levels in models may exceed human; species differences.",
        ),
        MechanismEvidence(
            "Nucleocytoplasmic transport dysfunction",
            "RANGAP1, NUP205, NUP62, KPNB1, XPO1, RAN",
            "poly-GR/PR and RNA disrupt nuclear pore and Ran gradient.",
            "iPSC-MN, Drosophila",
            "moderate",
            "REVIEW: add NCT refs",
            "Directionality (cause vs consequence) debated.",
        ),
        MechanismEvidence(
            "Stress granules / TDP-43",
            "TARDBP, G3BP1, TIA1, ATXN2",
            "Aberrant SG dynamics and TDP-43 mislocalization/aggregation.",
            "iPSC-MN, postmortem",
            "strong",
            "REVIEW: add TDP-43 refs",
            "TDP-43 pathology is shared across ALS subtypes, not C9-specific.",
        ),
        MechanismEvidence(
            "Autophagy-lysosome",
            "C9orf72, SQSTM1, OPTN, TBK1, ULK1",
            "C9orf72 haploinsufficiency impairs autophagy initiation.",
            "iPSC-MN, mouse KO",
            "moderate",
            "REVIEW: add autophagy refs",
            "Haploinsufficiency vs gain-of-function contributions unresolved.",
        ),
        MechanismEvidence(
            "Mitochondrial dysfunction",
            "CHCHD10, SOD1, PINK1, NDUFS1",
            "Bioenergetic failure and mitochondrial damage.",
            "iPSC-MN, postmortem",
            "moderate",
            "REVIEW: add mito refs",
            "May be downstream/secondary; hard to time.",
        ),
        MechanismEvidence(
            "Protein homeostasis",
            "VCP, UBQLN2, HSPB1, SQSTM1",
            "UPS/chaperone overload; protein aggregation.",
            "iPSC-MN, cell line",
            "moderate",
            "REVIEW: add proteostasis refs",
            "Overlaps with familial ALS genes beyond C9.",
        ),
        MechanismEvidence(
            "Neuroinflammation",
            "TREM2, TYROBP, C1QA, GFAP, IL6",
            "Microglial/astrocytic activation and inflammatory signaling.",
            "postmortem, mouse",
            "moderate",
            "REVIEW: add neuroinflammation refs",
            "Bulk tissue confounds cell-type composition.",
        ),
        MechanismEvidence(
            "Axonal transport",
            "KIF5A, DCTN1, TUBA4A, NEFH",
            "Impaired cargo transport along axons.",
            "mouse, iPSC-MN",
            "limited",
            "REVIEW: add axonal-transport refs",
            "Mostly from other ALS genes; C9-specific evidence thinner.",
        ),
        MechanismEvidence(
            "Synaptic dysfunction / excitotoxicity",
            "GRIA1, GRIN1, SLC1A2, HOMER1",
            "Glutamate excitotoxicity and synaptic loss.",
            "iPSC-MN, postmortem",
            "limited",
            "REVIEW: add synaptic refs",
            "Cross-sectional; causality unclear.",
        ),
    ]
    return pd.DataFrame([asdict(r) for r in rows])
