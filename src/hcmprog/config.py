"""Locations and parameters of the analysis.

Two YAML files hold everything that is specific to an installation or to a design choice:

``config/paths.yaml``     where the inputs are and where the outputs go (relative paths only)
``config/analysis.yaml``  seed, thresholds, numbers of random gene sets, gene panels, cohorts

Environment variables (all optional):

``HCMPROG_ROOT``     repository root (default: the directory that holds ``config/``)
``HCMPROG_PATHS``    another copy of ``paths.yaml``
``HCMPROG_PARAMS``   another copy of ``analysis.yaml``
``HCMPROG_DATA``     root of the inputs (overrides ``roots.data``)
``HCMPROG_RESULTS``  root of the outputs (overrides ``roots.results``)
"""

from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

PATHS_FILE = Path("config") / "paths.yaml"
PARAMS_FILE = Path("config") / "analysis.yaml"


@lru_cache(maxsize=None)
def repo_root() -> Path:
    """Repository root: ``HCMPROG_ROOT``, else the checkout this file belongs to, else the working directory."""
    candidates = [os.environ.get("HCMPROG_ROOT"), Path(__file__).resolve().parents[2], Path.cwd()]
    for candidate in candidates:
        if candidate and (Path(candidate) / PATHS_FILE).is_file():
            return Path(candidate).resolve()
    raise FileNotFoundError(
        f"{PATHS_FILE} not found: run from the repository root or set HCMPROG_ROOT to the repository root"
    )


def _read_yaml(env_variable: str, default: Path) -> dict:
    path = Path(os.environ.get(env_variable) or repo_root() / default)
    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)


@lru_cache(maxsize=None)
def paths() -> dict:
    """Content of ``paths.yaml``."""
    return _read_yaml("HCMPROG_PATHS", PATHS_FILE)


@lru_cache(maxsize=None)
def params() -> dict:
    """Content of ``analysis.yaml``."""
    return _read_yaml("HCMPROG_PARAMS", PARAMS_FILE)


def _lookup(tree: dict, dotted_key: str, what: str) -> Any:
    node: Any = tree
    for part in dotted_key.split("."):
        if not isinstance(node, dict) or part not in node:
            raise KeyError(f"{what} '{dotted_key}' is not defined in the configuration")
        node = node[part]
    return node


def _root(name: str, env_variable: str) -> Path:
    path = Path(os.environ.get(env_variable) or paths()["roots"][name])
    return path if path.is_absolute() else repo_root() / path


def param(dotted_key: str) -> Any:
    """A value of ``analysis.yaml``, for example ``param("scoring.max_nuclei_per_donor")``."""
    return _lookup(params(), dotted_key, "parameter")


def seed() -> int:
    """Seed of every random number generator of the analysis."""
    return int(param("seed"))


def input_path(dotted_key: str) -> Path:
    """Location of an input, for example ``input_path("discovery.cardiomyocyte_counts")``."""
    path = Path(_lookup(paths()["inputs"], dotted_key, "input"))
    return path if path.is_absolute() else _root("data", "HCMPROG_DATA") / path


def result_dir(key: str, create: bool = True) -> Path:
    """Directory of one group of result tables, for example ``result_dir("program_axis")``."""
    path = Path(_lookup(paths()["results"], key, "result directory"))
    path = path if path.is_absolute() else _root("results", "HCMPROG_RESULTS") / path
    if create:
        path.mkdir(parents=True, exist_ok=True)
    return path


def result_path(key: str, *parts: str) -> Path:
    """A file inside a result directory."""
    return result_dir(key).joinpath(*parts)


def resource_path(name: str) -> Path:
    """A gene list or table shipped with the repository (``resources/``)."""
    return _root("resources", "HCMPROG_RESOURCES") / name
