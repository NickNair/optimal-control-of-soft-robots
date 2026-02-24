from pathlib import Path


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def data_path(*parts: str) -> Path:
    return repo_root().joinpath("data", *parts)


def results_path(*parts: str) -> Path:
    path = repo_root().joinpath("results", *parts)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path
