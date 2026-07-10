"""Data access: dataset inventory templates, placeholder public-source
adapters, and a synthetic expression-data generator for the demo.

DATA ACCESS RULES (enforced here):
- No automatic download of restricted data.
- Public adapters are placeholders that DOCUMENT the manual download step
  instead of silently fetching or fabricating values.
- Synthetic data is always clearly labelled synthetic.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

# Access-status vocabulary used across the project.
ACCESS_STATUSES = ("public", "registration_required", "controlled_access", "unavailable")


# --------------------------------------------------------------------------- #
# Dataset inventory
# --------------------------------------------------------------------------- #
@dataclass
class DatasetRecord:
    """One row of the dataset inventory. Never fabricate sample values here."""

    dataset_id: str
    source: str                 # GEO, ArrayExpress, AnswerALS, ...
    title: str
    tissue_or_celltype: str
    platform: str
    n_c9_als: Optional[int]     # None = unknown until reviewed
    n_control: Optional[int]
    genotype_info: str          # e.g. "C9orf72 confirmed", "mixed ALS", "unknown"
    metadata_quality: str       # {high, medium, low, unknown}
    access_status: str          # one of ACCESS_STATUSES
    url: str
    relevance_score: Optional[float] = None  # 0..1, filled during triage
    notes: str = ""

    def __post_init__(self) -> None:
        if self.access_status not in ACCESS_STATUSES:
            raise ValueError(
                f"access_status must be one of {ACCESS_STATUSES}, "
                f"got {self.access_status!r}"
            )


def empty_inventory() -> pd.DataFrame:
    """Return an empty, correctly-typed inventory table for manual curation."""
    cols = list(DatasetRecord.__dataclass_fields__.keys())
    return pd.DataFrame(columns=cols)


def inventory_from_records(records: List[DatasetRecord]) -> pd.DataFrame:
    return pd.DataFrame([asdict(r) for r in records])


def seed_inventory_candidates() -> pd.DataFrame:
    """Known public C9orf72-ALS-relevant datasets as leads to REVIEW manually.

    Sample counts are intentionally None: they must be confirmed by a human
    from the source record, not guessed. URLs are provided for verification.
    """
    leads = [
        DatasetRecord(
            dataset_id="GSE67196", source="GEO",
            title="Prudencio et al. 2015 — C9-ALS vs sALS vs control brain RNA-seq",
            tissue_or_celltype="postmortem frontal cortex + cerebellum",
            platform="RNA-seq (HTSeq gene counts)",
            n_c9_als=16, n_control=17,  # 8+8 c9ALS, 9+8 control across two tissues
            genotype_info="c9ALS / sALS / Healthy (from series matrix)",
            metadata_quality="high", access_status="public",
            url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67196",
            relevance_score=0.9,
            notes="VERIFIED + USED. 53 samples (also 20 sALS, excluded from the "
                  "C9-specific contrast). C9orf72 down-regulated in both tissues "
                  "(internal positive control). See reports/final/FINAL_REPORT.md.",
        ),
        DatasetRecord(
            dataset_id="GSE_PLACEHOLDER_1", source="GEO",
            title="iPSC-derived motor neurons: C9orf72 ALS vs control (REVIEW)",
            tissue_or_celltype="iPSC-derived motor neurons",
            platform="RNA-seq", n_c9_als=None, n_control=None,
            genotype_info="C9orf72 (to confirm)", metadata_quality="unknown",
            access_status="public",
            url="https://www.ncbi.nlm.nih.gov/geo/",
            notes="Placeholder lead. Confirm accession, counts, genotype before use.",
        ),
        DatasetRecord(
            dataset_id="GSE_PLACEHOLDER_2", source="GEO",
            title="Frontal cortex / spinal cord: C9orf72 ALS vs control (REVIEW)",
            tissue_or_celltype="postmortem CNS (cortex/spinal cord)",
            platform="RNA-seq", n_c9_als=None, n_control=None,
            genotype_info="C9orf72 (to confirm)", metadata_quality="unknown",
            access_status="public",
            url="https://www.ncbi.nlm.nih.gov/geo/",
            notes="Placeholder lead. Postmortem tissue; watch RIN/PMI covariates.",
        ),
        DatasetRecord(
            dataset_id="ANSWERALS_PLACEHOLDER", source="AnswerALS",
            title="Answer ALS multi-omics (registration/controlled)",
            tissue_or_celltype="iPSN, blood, clinical",
            platform="RNA-seq + multi-omics", n_c9_als=None, n_control=None,
            genotype_info="genotyped cohort", metadata_quality="unknown",
            access_status="registration_required",
            url="https://www.answerals.org/",
            notes="Requires data-use agreement / registration. Do not auto-download.",
        ),
        DatasetRecord(
            dataset_id="EMTAB_PLACEHOLDER", source="ArrayExpress",
            title="ArrayExpress C9orf72 ALS candidate (REVIEW)",
            tissue_or_celltype="fibroblasts / blood",
            platform="microarray or RNA-seq", n_c9_als=None, n_control=None,
            genotype_info="to confirm", metadata_quality="unknown",
            access_status="public",
            url="https://www.ebi.ac.uk/biostudies/arrayexpress",
            notes="Placeholder lead. Confirm platform and normalization needs.",
        ),
    ]
    return inventory_from_records(leads)


# --------------------------------------------------------------------------- #
# Placeholder public-source adapters
# --------------------------------------------------------------------------- #
class DownloadNotPermitted(RuntimeError):
    """Raised when code is asked to auto-fetch data it must not fetch."""


def geo_adapter(accession: str, allow_download: bool = False) -> Dict[str, str]:
    """Placeholder GEO adapter.

    Does NOT download by default. Returns the manual steps a human must take.
    Wire a real fetch (e.g. GEOparse) behind allow_download=True only after a
    human has reviewed and approved the dataset.
    """
    manual_steps = {
        "accession": accession,
        "status": "manual_download_required",
        "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}",
        "instructions": (
            f"1) Open the GEO record for {accession} and confirm C9orf72 genotype, "
            "tissue/cell type, platform, and control definition. "
            "2) Download the series matrix / supplementary counts manually into "
            "data/raw/. 3) Record provenance in data/metadata/. "
            "4) Only then enable a real loader."
        ),
    }
    if allow_download:
        raise DownloadNotPermitted(
            "Real GEO download is intentionally not implemented in the demo. "
            "Implement + review before enabling."
        )
    return manual_steps


def arrayexpress_adapter(accession: str, allow_download: bool = False) -> Dict[str, str]:
    """Placeholder ArrayExpress/BioStudies adapter (no auto-download)."""
    steps = {
        "accession": accession,
        "status": "manual_download_required",
        "url": f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{accession}",
        "instructions": (
            f"Review {accession} on ArrayExpress; confirm design and platform; "
            "download processed matrices manually to data/raw/; log provenance."
        ),
    }
    if allow_download:
        raise DownloadNotPermitted("Real download not implemented in the demo.")
    return steps


# --------------------------------------------------------------------------- #
# Synthetic data generator (clearly labelled synthetic)
# --------------------------------------------------------------------------- #
@dataclass
class SyntheticDataset:
    """Container for a synthetic expression dataset. IS_SYNTHETIC is always True."""

    expression: pd.DataFrame          # genes x samples (log2-scale-ish)
    sample_metadata: pd.DataFrame     # index = sample, columns incl. 'condition'
    true_up_genes: List[str]          # ground-truth up-in-disease genes
    true_down_genes: List[str]        # ground-truth down-in-disease genes
    IS_SYNTHETIC: bool = True


def make_synthetic_expression(
    n_genes: int = 2000,
    n_disease: int = 20,
    n_control: int = 20,
    n_signature_genes: int = 150,
    effect_size: float = 1.5,
    noise_sd: float = 1.0,
    seed: int = 42,
) -> SyntheticDataset:
    """Generate a labelled-synthetic bulk expression dataset with a known signature.

    Half of the signature genes are up-regulated in disease, half down. Values
    are on a log2-like continuous scale so downstream code treats them as
    already-normalized expression. NO real patient data is involved.
    """
    rng = np.random.default_rng(seed)
    gene_names = [f"GENE_{i:04d}" for i in range(n_genes)]
    sample_names = (
        [f"CTRL_{i:02d}" for i in range(n_control)]
        + [f"DIS_{i:02d}" for i in range(n_disease)]
    )
    conditions = (["control"] * n_control) + (["disease"] * n_disease)

    baseline = rng.normal(loc=6.0, scale=1.5, size=(n_genes, 1))
    noise = rng.normal(loc=0.0, scale=noise_sd, size=(n_genes, n_control + n_disease))
    expr = baseline + noise

    # Inject a signature into the disease columns.
    sig_idx = rng.choice(n_genes, size=min(n_signature_genes, n_genes), replace=False)
    half = len(sig_idx) // 2
    up_idx, down_idx = sig_idx[:half], sig_idx[half:]
    dis_cols = np.arange(n_control, n_control + n_disease)
    expr[np.ix_(up_idx, dis_cols)] += effect_size
    expr[np.ix_(down_idx, dis_cols)] -= effect_size

    expression = pd.DataFrame(expr, index=gene_names, columns=sample_names)
    sample_metadata = pd.DataFrame(
        {
            "condition": conditions,
            "tissue": "synthetic_motor_neuron",
            "platform": "synthetic",
            "cohort": "synthetic_demo",
        },
        index=sample_names,
    )
    return SyntheticDataset(
        expression=expression,
        sample_metadata=sample_metadata,
        true_up_genes=[gene_names[i] for i in up_idx],
        true_down_genes=[gene_names[i] for i in down_idx],
    )


def make_second_synthetic_cohort(
    base: SyntheticDataset,
    seed: int = 7,
    dropout_frac: float = 0.25,
    batch_shift: float = 0.5,
) -> SyntheticDataset:
    """Create an independent-ish second cohort sharing MOST of the true signature.

    Used to demo replication: it reuses the same gene universe, keeps most true
    signature genes (dropping a fraction), and adds a batch shift so the two
    cohorts are not trivially identical. Still fully synthetic.
    """
    rng = np.random.default_rng(seed)
    n_genes = base.expression.shape[0]
    n_control = int((base.sample_metadata["condition"] == "control").sum())
    n_disease = int((base.sample_metadata["condition"] == "disease").sum())

    keep_up = [g for g in base.true_up_genes if rng.random() > dropout_frac]
    keep_down = [g for g in base.true_down_genes if rng.random() > dropout_frac]

    baseline = rng.normal(loc=6.0 + batch_shift, scale=1.5, size=(n_genes, 1))
    noise = rng.normal(loc=0.0, scale=1.0, size=(n_genes, n_control + n_disease))
    expr = baseline + noise
    gene_names = list(base.expression.index)
    idx = {g: i for i, g in enumerate(gene_names)}
    dis_cols = np.arange(n_control, n_control + n_disease)
    for g in keep_up:
        expr[idx[g], dis_cols] += 1.4
    for g in keep_down:
        expr[idx[g], dis_cols] -= 1.4

    sample_names = (
        [f"C2_CTRL_{i:02d}" for i in range(n_control)]
        + [f"C2_DIS_{i:02d}" for i in range(n_disease)]
    )
    conditions = (["control"] * n_control) + (["disease"] * n_disease)
    expression = pd.DataFrame(expr, index=gene_names, columns=sample_names)
    sample_metadata = pd.DataFrame(
        {
            "condition": conditions,
            "tissue": "synthetic_cortex",
            "platform": "synthetic",
            "cohort": "synthetic_demo_2",
        },
        index=sample_names,
    )
    return SyntheticDataset(
        expression=expression,
        sample_metadata=sample_metadata,
        true_up_genes=keep_up,
        true_down_genes=keep_down,
    )
