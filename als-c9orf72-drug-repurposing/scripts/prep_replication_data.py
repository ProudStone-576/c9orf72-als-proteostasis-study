#!/usr/bin/env python
"""Fetch + prepare an INDEPENDENT replication dataset: GEO GSE219281.

"Divergent impacts of C9orf72 repeat expansion on neurons and glia in ALS/FTD."
Independent lab, tissue prep, and platform vs the discovery set (GSE67196),
with explicit C9orf72 genotype + disease labels -> a genuine replication test.

Writes:
  data/processed/GSE219281_logcpm.parquet
  data/metadata/GSE219281_sample_metadata.csv

Public data only. No fabricated values. HYPOTHESIS GENERATION ONLY.
"""
from __future__ import annotations
import argparse, gzip, io, re, tarfile, sys
from pathlib import Path
import numpy as np, pandas as pd, requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/"data"/"raw"; PROC = ROOT/"data"/"processed"; META = ROOT/"data"/"metadata"
for d in (RAW, PROC, META):
    d.mkdir(parents=True, exist_ok=True)

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219281/"
MATRIX = BASE + "matrix/GSE219281_series_matrix.txt.gz"
RAW_TAR = BASE + "suppl/GSE219281_RAW.tar"
TAR_LOCAL = RAW/"GSE219281_RAW.tar"


def fetch(url: str, dest: Path, force: bool) -> Path:
    if dest.exists() and not force:
        print(f"[skip] {dest.name} exists ({dest.stat().st_size} bytes)")
        return dest
    print(f"[get ] {url}")
    with requests.get(url, stream=True, timeout=600) as r:
        r.raise_for_status()
        with dest.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    print(f"[ok  ] {dest.name} ({dest.stat().st_size} bytes)")
    return dest


def parse_metadata() -> pd.DataFrame:
    txt = gzip.decompress(requests.get(MATRIX, timeout=120).content).decode("utf-8", "replace")
    rows = {}
    for line in txt.splitlines():
        if line.startswith("!Sample_title"):
            rows["title"] = [v.strip('"') for v in line.split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            rows["gsm"] = [v.strip('"') for v in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [v.strip('"') for v in line.split("\t")[1:]]
            field = vals[0].split(":")[0].strip()
            rows.setdefault(field, [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals])
    meta = pd.DataFrame(rows)
    return meta


def build_counts_from_tar(gsm_order) -> pd.DataFrame:
    """Extract per-sample count files from the RAW tar and assemble a matrix.

    GEO RAW tars store one file per GSM. We read each, find a gene-id column and
    a count column, and align on GSM accession.
    """
    fetch(RAW_TAR, TAR_LOCAL, force=False)
    series = {}
    with tarfile.open(TAR_LOCAL) as tar:
        members = [m for m in tar.getmembers() if m.isfile()]
        print(f"[tar ] {len(members)} member files")
        for m in members:
            gsm = re.match(r"(GSM\d+)", Path(m.name).name)
            if not gsm:
                continue
            gsm = gsm.group(1)
            raw = tar.extractfile(m).read()
            if m.name.endswith(".gz"):
                raw = gzip.decompress(raw)
            df = pd.read_csv(io.BytesIO(raw), sep="\t", header=None, comment="!")
            # heuristics: first col = gene id/symbol, last numeric col = counts
            df = df.dropna(axis=1, how="all")
            gene_col = df.columns[0]
            num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
            if not num_cols:
                # try coercing the last column
                df[df.columns[-1]] = pd.to_numeric(df[df.columns[-1]], errors="coerce")
                num_cols = [df.columns[-1]]
            count_col = num_cols[-1]
            s = df.set_index(gene_col)[count_col]
            s = s[~s.index.duplicated(keep="first")]
            series[gsm] = s
    counts = pd.DataFrame(series)
    counts = counts.loc[:, [g for g in gsm_order if g in counts.columns]]
    counts = counts.dropna(how="all")
    return counts


def classify(meta: pd.DataFrame) -> pd.DataFrame:
    """Derive a clean condition column: 'disease' (C9-ALS) vs 'control'."""
    # find disease + genotype-ish fields
    dcol = next((c for c in meta.columns if c.lower() in ("disease", "diagnosis", "sample group")), None)
    gcol = next((c for c in meta.columns if "geno" in c.lower()), None)
    cell = next((c for c in meta.columns if c.lower() in ("cell type", "cell", "region", "cns subregion")), None)
    meta = meta.copy()
    dis = meta[dcol].str.lower() if dcol else pd.Series([""] * len(meta))
    gen = meta[gcol].str.lower() if gcol else pd.Series([""] * len(meta))

    def label(i):
        d, g = dis.iloc[i], gen.iloc[i]
        is_c9 = ("c9" in d) or ("c9orf72" in g) or ("c9orf72+" in g)
        if ("als" in d) and is_c9:
            return "disease"
        if "control" in d or "non-neuro" in d or "healthy" in d:
            return "control"
        return "other"

    meta["condition"] = [label(i) for i in range(len(meta))]
    meta["_disease_field"] = dis.values
    meta["_genotype_field"] = gen.values
    if cell:
        meta["cell_or_region"] = meta[cell]
    return meta


def main(force: bool = False):
    meta = parse_metadata()
    meta = classify(meta)
    print("condition counts:\n", meta["condition"].value_counts().to_string())
    if "cell_or_region" in meta:
        print("by cell/region x condition:\n",
              meta.groupby(["cell_or_region", "condition"]).size().to_string())

    counts = build_counts_from_tar(list(meta["gsm"]))
    print(f"[counts] {counts.shape[0]} genes x {counts.shape[1]} samples")

    # keep only samples we could load AND that are disease/control
    meta = meta[meta["gsm"].isin(counts.columns)].reset_index(drop=True)
    keep_samples = meta[meta["condition"].isin(["disease", "control"])]["gsm"].tolist()
    counts = counts[keep_samples]
    meta = meta[meta["gsm"].isin(keep_samples)].reset_index(drop=True)

    counts = counts.fillna(0)
    counts = counts[(counts.sum(axis=1) > 0)]
    lib = counts.sum(axis=0)
    cpm = counts.divide(lib, axis=1) * 1e6
    logcpm = np.log2(cpm + 1.0)
    keep = (cpm > 1).mean(axis=1) >= 0.30
    logcpm = logcpm.loc[keep]

    logcpm.columns = list(meta.set_index("gsm").loc[logcpm.columns].index)
    logcpm.to_parquet(PROC/"GSE219281_logcpm.parquet")
    meta.to_csv(META/"GSE219281_sample_metadata.csv", index=False)
    print(f"[done] genes kept {logcpm.shape[0]}, samples {logcpm.shape[1]}")
    print(meta["condition"].value_counts().to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    main(**vars(ap.parse_args()))
