"""Repository-relative paths shared by the plotting and experiment scripts."""

import os
from pathlib import Path


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def data_path(*parts: str) -> Path:
    return repo_root().joinpath("data", *parts)


def results_root() -> Path:
    """Root folder for generated figures.

    Defaults to ``<repo>/results``; set ``SOFTROBOT_RESULTS_DIR`` to write elsewhere
    (the test-suite uses this so it never overwrites the committed figures).
    """
    override = os.environ.get("SOFTROBOT_RESULTS_DIR")
    return Path(override) if override else repo_root() / "results"


def results_path(*parts: str) -> Path:
    path = results_root().joinpath(*parts)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path
