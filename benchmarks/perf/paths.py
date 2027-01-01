"""Locate suite configuration and shared benchmark results independently of cwd."""
from __future__ import annotations
from pathlib import Path
import tomllib

BENCHMARK_DIR = Path(__file__).resolve().parent.parent


def config_file(path: str | Path | None = None) -> Path:
    if path is not None:
        return Path(path).expanduser().resolve()
    with (BENCHMARK_DIR.parent / "pyproject.toml").open("rb") as f:
        project = tomllib.load(f)["project"]["name"]
    return BENCHMARK_DIR / project / "metrics.toml"


def results_dir(path: str | Path | None = None) -> Path:
    return Path(path).expanduser().resolve() if path is not None else BENCHMARK_DIR / "results"
