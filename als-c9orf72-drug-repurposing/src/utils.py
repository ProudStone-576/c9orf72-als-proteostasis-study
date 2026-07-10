"""Utility helpers: seeding, versions logging, and small IO helpers.

Keep this module dependency-light so it imports cleanly everywhere.
"""
from __future__ import annotations

import importlib
import os
import platform
import random
from pathlib import Path
from typing import Iterable

import numpy as np


def set_seed(seed: int = 42) -> None:
    """Seed all RNGs we use so runs are reproducible."""
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


def ensure_dir(path: str | os.PathLike) -> Path:
    """Create a directory (and parents) if missing; return it as Path."""
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def log_versions(
    packages: Iterable[str] | None = None,
    out_path: str | os.PathLike | None = None,
) -> str:
    """Return (and optionally write) a report of Python and package versions.

    Never fails on a missing package; records it as 'not installed'.
    """
    if packages is None:
        packages = [
            "numpy", "pandas", "scipy", "sklearn", "statsmodels",
            "matplotlib", "seaborn", "yaml", "gseapy", "mygene",
            "scanpy", "anndata", "requests", "pyarrow",
        ]
    lines = [
        f"python: {platform.python_version()}",
        f"platform: {platform.platform()}",
        "",
    ]
    for name in packages:
        try:
            mod = importlib.import_module(name)
            ver = getattr(mod, "__version__", "unknown")
            lines.append(f"{name}: {ver}")
        except Exception:  # noqa: BLE001 - report, do not raise
            lines.append(f"{name}: not installed")
    text = "\n".join(lines) + "\n"
    if out_path is not None:
        p = Path(out_path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    return text


def minmax_scale(values: np.ndarray) -> np.ndarray:
    """Scale a 1D array to 0..1. Constant arrays map to 0.5 (neutral)."""
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return values
    lo, hi = np.nanmin(values), np.nanmax(values)
    if not np.isfinite(lo) or not np.isfinite(hi) or hi == lo:
        return np.full_like(values, 0.5)
    return (values - lo) / (hi - lo)
