"""Configuration loading. All tunables come from configs/*.yaml."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict

import yaml

# Repository root = parent of this file's parent (src/ -> repo root).
REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = REPO_ROOT / "configs"


def _read_yaml(path: str | Path) -> Dict[str, Any]:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    with path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


@dataclass
class Config:
    """Bundle of all project configuration dictionaries.

    Attributes are plain dicts mirroring the YAML files, so nothing is hidden.
    """

    project: Dict[str, Any] = field(default_factory=dict)
    scoring_weights: Dict[str, Any] = field(default_factory=dict)
    gene_sets: Dict[str, Any] = field(default_factory=dict)
    repo_root: Path = REPO_ROOT

    @classmethod
    def load(cls, config_dir: str | Path = CONFIG_DIR) -> "Config":
        config_dir = Path(config_dir)
        return cls(
            project=_read_yaml(config_dir / "project_config.yaml"),
            scoring_weights=_read_yaml(config_dir / "scoring_weights.yaml"),
            gene_sets=_read_yaml(config_dir / "gene_sets.yaml"),
        )

    # Convenience accessors -------------------------------------------------
    @property
    def seed(self) -> int:
        return int(self.project.get("reproducibility", {}).get("random_seed", 42))

    def path(self, key: str) -> Path:
        """Resolve a configured relative path against the repo root."""
        rel = self.project.get("paths", {}).get(key)
        if rel is None:
            raise KeyError(f"No configured path named '{key}'")
        return self.repo_root / rel

    def weights(self) -> Dict[str, float]:
        return dict(self.scoring_weights.get("weights", {}))

    def mechanism_genes(self) -> Dict[str, list[str]]:
        mechs = self.gene_sets.get("mechanisms", {})
        return {name: list(v.get("genes", [])) for name, v in mechs.items()}
