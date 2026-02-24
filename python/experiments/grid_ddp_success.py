import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

sys.path.append(str(Path(__file__).resolve().parents[1]))
from utils.paths import data_path, results_path  # noqa: E402


FILENAME_RE = re.compile(r"sim_m_(?P<m>[-0-9.]+)_k_(?P<k>[-0-9.]+)\.mat$")


def parse_filename(name: str) -> tuple[str, str] | None:
    match = FILENAME_RE.search(name)
    if not match:
        return None
    return match.group("m"), match.group("k")


def build_index(files: list[Path]) -> tuple[list[str], list[str], dict[tuple[str, str], Path]]:
    m_vals = {}
    k_vals = {}
    index = {}
    for path in files:
        parsed = parse_filename(path.name)
        if not parsed:
            continue
        m_str, k_str = parsed
        index[(m_str, k_str)] = path
        m_vals[m_str] = float(m_str)
        k_vals[k_str] = float(k_str)
    m_list = [m for _, m in sorted((v, k) for k, v in m_vals.items())]
    k_list = [k for _, k in sorted((v, k) for k, v in k_vals.items())]
    return m_list, k_list, index


def load_success(path: Path) -> float:
    data = loadmat(path)
    x_sim = data.get("X_sim")
    if x_sim is None:
        return float("nan")
    end_state = x_sim[-1, :]
    if np.linalg.norm(end_state[:4]) == 0:
        return 0.0
    if np.linalg.norm(end_state[:2]) < 1e-3:
        return 1.0
    return 0.0


def main() -> None:
    ddp_dir = data_path("comparison_data", "DDP")
    files = sorted(ddp_dir.glob("sim_m_*_k_*.mat"))
    if not files:
        raise SystemExit(f"No DDP result files found in {ddp_dir}")

    m_strs, k_strs, index = build_index(files)
    m_vals = [float(s) for s in m_strs]
    k_vals = [float(s) for s in k_strs]
    m_index = {s: i for i, s in enumerate(m_strs)}
    k_index = {s: i for i, s in enumerate(k_strs)}

    z = np.full((len(k_vals), len(m_vals)), np.nan)
    for (m_str, k_str), path in index.items():
        i = k_index.get(k_str)
        j = m_index.get(m_str)
        if i is None or j is None:
            continue
        z[i, j] = load_success(path)

    inv_k_vals = [1.0 / k for k in k_vals]
    y_vals = np.log10(inv_k_vals)

    fig, ax = plt.subplots(figsize=(10, 7))
    cmap = plt.matplotlib.colors.ListedColormap(
        [
            (1.0, 0.6, 0.6),  # fail
            (0.6, 1.0, 0.6),  # success
        ]
    )
    bounds = [-0.5, 0.5, 1.5]
    norm = plt.matplotlib.colors.BoundaryNorm(bounds, cmap.N)

    x_grid, y_grid = np.meshgrid(m_vals, y_vals)
    mesh = ax.pcolormesh(x_grid, y_grid, z, cmap=cmap, norm=norm, shading="auto")
    ax.set_xlabel("Mass (m)")
    ax.set_ylabel("log10(1/k)")
    ax.set_title("DDP Controller Success Heatmap (data-driven)")
    cbar = fig.colorbar(mesh, ax=ax, ticks=[0, 1])
    cbar.ax.set_yticklabels(["Fail", "Success"])

    out_path = results_path("plots", "ddp_success_heatmap.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
