# Reproducibility Checklist

Tick each item before reporting any result.

## Environment
- [ ] Python 3.11 environment created from `environment.yml` or `requirements.txt`.
- [ ] Package versions logged (`python run_all.py --version` →
      `reports/environment_versions.txt`).

## Randomness
- [ ] Seed set from `configs/project_config.yaml` via `src.utils.set_seed`.
- [ ] No un-seeded RNG in analysis code.

## Data
- [ ] Source URL + access status recorded for every dataset.
- [ ] Raw data untouched in `data/raw/`; intermediates in `data/processed/`.
- [ ] No fabricated values; unknown counts left as `None`.
- [ ] Datasets combined only with justified, batch-aware processing.

## Analysis
- [ ] QC run and thresholds documented before DE.
- [ ] Normalization matches the platform and is documented.
- [ ] DE reports effect size + adjusted p + per-group N (not p alone).
- [ ] Replication metrics computed across ≥2 datasets; non-replication reported.
- [ ] Consensus signature built only from replicated/strong signals.

## Compounds & scoring
- [ ] Reversal score reported with gene-overlap counts.
- [ ] Thin-overlap signatures penalized.
- [ ] Molecular reversal kept separate from biological evidence.
- [ ] All weights read from `configs/scoring_weights.yaml`.
- [ ] Scoring functions covered by unit tests (`pytest` green).

## Outputs
- [ ] Every figure saved to `reports/figures/`.
- [ ] Every table saved to `reports/tables/`.
- [ ] `run_all.py` reproduces the pipeline end to end.

## Boundaries
- [ ] Report contains explicit "requires experimental validation and clinical
      evaluation" statement.
- [ ] No clinical/dosing/treatment claims anywhere.
