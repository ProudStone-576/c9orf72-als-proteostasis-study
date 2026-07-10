#!/usr/bin/env python
"""Fetch and prepare the real GSE67196 (Prudencio et al. 2015) dataset.

Downloads public GEO files into data/raw/ (never overwrites if present unless
--force), joins counts to genotype/tissue metadata, CPM+log2 normalizes, filters
low-expression genes, and writes:
  data/processed/GSE67196_logcpm.parquet
  data/metadata/GSE67196_sample_metadata.csv

Public data only. No fabricated values. HYPOTHESIS GENERATION ONLY.
"""
from __future__ import annotations
import argparse, gzip, re, sys
from pathlib import Path
import numpy as np, pandas as pd, requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/"data"/"raw"; PROC = ROOT/"data"/"processed"; META = ROOT/"data"/"metadata"
for d in (RAW, PROC, META):
    d.mkdir(parents=True, exist_ok=True)

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/"
FILES = {
    "GSE67196_counts.txt.gz":
        GEO + "suppl/GSE67196_Petrucelli2015_ALS_genes.rawcount.txt.gz",
    "GSE67196_series_matrix.txt.gz":
        GEO + "matrix/GSE67196_series_matrix.txt.gz",
}


def download(force: bool = False) -> None:
    for name, url in FILES.items():
        dest = RAW/name
        if dest.exists() and not force:
            print(f"[skip] {dest} exists")
            continue
        print(f"[get ] {url}")
        r = requests.get(url, timeout=180); r.raise_for_status()
        dest.write_bytes(r.content)
        print(f"[ok  ] {dest} ({len(r.content)} bytes)")


def parse_metadata() -> pd.DataFrame:
    rows = {}
    with gzip.open(RAW/"GSE67196_series_matrix.txt.gz", "rt",
                   encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                rows["title"] = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                rows["gsm"] = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
                key = vals[0].split(":")[0].strip()
                rows[key] = [v.split(":", 1)[1].strip() for v in vals]
    meta = pd.DataFrame({"title": rows["title"], "gsm": rows["gsm"],
                         "tissue_raw": rows["tissue"], "genotype": rows["genotype"]})

    def to_col(title):
        num = int(re.match(r"(\d+)", title).group(1))
        suf = "fcx" if "FCX" in title.upper() else "cereb"
        return f"ALS{num:03d}_{suf}"

    meta["count_col"] = meta["title"].map(to_col)
    meta["tissue"] = meta["tissue_raw"].map(
        {"Frontal Cortex": "frontal_cortex", "Cerebellum": "cerebellum"})
    meta["genotype"] = meta["genotype"].replace({"Healthy": "control"})
    return meta


def main(force: bool = False) -> None:
    download(force=force)
    meta = parse_metadata()

    counts = pd.read_csv(RAW/"GSE67196_counts.txt.gz", sep="\t")
    counts = counts.drop(columns=["Chr"]).groupby("GeneID").sum()

    missing = [c for c in meta["count_col"] if c not in counts.columns]
    extra = [c for c in counts.columns if c not in set(meta["count_col"])]
    assert not missing, f"metadata cols missing in counts: {missing}"
    assert not extra, f"count cols missing in metadata: {extra}"
    print(f"[join] all {len(meta)} samples matched")

    meta = meta.set_index("count_col").loc[counts.columns].reset_index()
    meta = meta.rename(columns={"index": "count_col"})
    meta.to_csv(META/"GSE67196_sample_metadata.csv", index=False)

    lib = counts.sum(axis=0)
    cpm = counts.divide(lib, axis=1) * 1e6
    logcpm = np.log2(cpm + 1.0)
    keep = (cpm > 1).mean(axis=1) >= 0.30
    logcpm = logcpm.loc[keep]
    logcpm.to_parquet(PROC/"GSE67196_logcpm.parquet")

    print(f"[done] genes kept {logcpm.shape[0]}/{counts.shape[0]}, "
          f"samples {counts.shape[1]}")
    print(meta.groupby(["tissue", "genotype"]).size().to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-download even if files exist")
    main(**vars(ap.parse_args()))
