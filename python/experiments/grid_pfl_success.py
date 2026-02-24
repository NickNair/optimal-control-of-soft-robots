import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

sys.path.append(str(Path(__file__).resolve().parents[1]))
from utils.paths import data_path, results_path  # noqa: E402


FILENAME_RE = re.compile(r"sim_(?:pfl_|npfl_)?m_(?P<m>[-0-9.]+)_k_(?P<k>[-0-9.]+)\.mat$")


def parse_filename(name: str) -> tuple[str, str] | None:
    match = FILENAME_RE.search(name)
    if not match:
        return None
    return match.group("m"), match.group("k")


def collect_files(base: Path) -> dict[tuple[str, str], Path]:
    index = {}
    for path in base.glob("sim_*_m_*_k_*.mat"):
        parsed = parse_filename(path.name)
        if not parsed:
            continue
        index[parsed] = path
    return index


def build_axis(pfl_index: dict, npfl_index: dict) -> tuple[list[str], list[str]]:
    m_vals = {}
    k_vals = {}
    for m_str, k_str in list(pfl_index.keys()) + list(npfl_index.keys()):
        m_vals[m_str] = float(m_str)
        k_vals[k_str] = float(k_str)
    m_list = [m for _, m in sorted((v, k) for k, v in m_vals.items())]
    k_list = [k for _, k in sorted((v, k) for k, v in k_vals.items())]
    return m_list, k_list


def load_success(path: Path, threshold: float = 1e-2) -> float:
    data = loadmat(path)
    x_sim = data.get("X_sim")
    if x_sim is None:
        return float("nan")
    end_state = x_sim[-1, :]
    if np.linalg.norm(end_state[:4]) == 0:
        return 0.0
    err = np.linalg.norm(x_sim[:, :2], axis=1)
    return 1.0 if np.any(err < threshold) else 0.0


def fill_grid(index: dict, m_strs: list[str], k_strs: list[str]) -> np.ndarray:
    m_index = {s: i for i, s in enumerate(m_strs)}
    k_index = {s: i for i, s in enumerate(k_strs)}
    z = np.full((len(k_strs), len(m_strs)), np.nan)
    for (m_str, k_str), path in index.items():
        i = k_index.get(k_str)
        j = m_index.get(m_str)
        if i is None or j is None:
            continue
        z[i, j] = load_success(path)
    return z


def plot_heatmap(ax, z, m_vals, k_vals, title: str) -> None:
    inv_k_vals = [1.0 / k for k in k_vals]
    y_vals = np.log10(inv_k_vals)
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
    ax.set_title(title)
    return mesh


def main() -> None:
    pfl_dir = data_path("comparison_data", "PFL")
    npfl_dir = data_path("comparison_data", "NPFL")

    pfl_index = collect_files(pfl_dir)
    npfl_index = collect_files(npfl_dir)

    if not pfl_index and not npfl_index:
        raise SystemExit("No PFL/NPFL result files found in data/comparison_data.")

    m_strs, k_strs = build_axis(pfl_index, npfl_index)
    m_vals = [float(s) for s in m_strs]
    k_vals = [float(s) for s in k_strs]

    z_pfl = fill_grid(pfl_index, m_strs, k_strs)
    z_npfl = fill_grid(npfl_index, m_strs, k_strs)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)
    mesh = plot_heatmap(axes[0], z_pfl, m_vals, k_vals, "PFL Success Heatmap (data-driven)")
    plot_heatmap(axes[1], z_npfl, m_vals, k_vals, "NPFL Success Heatmap (data-driven)")
    cbar = fig.colorbar(mesh, ax=axes, ticks=[0, 1])
    cbar.ax.set_yticklabels(["Fail", "Success"])

    out_path = results_path("plots", "pfl_npfl_success_heatmaps.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
