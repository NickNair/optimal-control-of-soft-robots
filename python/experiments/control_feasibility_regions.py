import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat
from scipy.linalg import eigvals

sys.path.append(str(Path(__file__).resolve().parents[1]))
sys.path.append(str(Path(__file__).resolve().parents[1] / "plots"))
from models.sip.dg_dq import dG_dq  # noqa: E402
from utils.paths import data_path, results_path  # noqa: E402
from style import set_style  # noqa: E402


def load_success_mats() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pfl = loadmat(data_path("mat", "success_PFL.mat"))
    ddp = loadmat(data_path("mat", "success_DDP.mat"))
    success_collocated = np.asarray(pfl["success_collocated"])
    success_noncollocated = np.asarray(pfl["success_noncollocated"])
    success_ddp = np.asarray(ddp["success_DDP"])
    return success_collocated, success_noncollocated, success_ddp


def combine_success(success_collocated, success_noncollocated, success_ddp) -> np.ndarray:
    success_combined = success_collocated + success_noncollocated + success_ddp
    z = np.zeros_like(success_combined, dtype=float)
    z[success_combined < 0] = 1
    z[success_combined == 3] = 2
    z[success_combined == 2] = 3
    z[success_combined == 1] = 4
    z[success_combined == 0] = 5
    return z.T


def main() -> None:
    set_style()
    success_collocated, success_noncollocated, success_ddp = load_success_mats()

    m_vals = np.linspace(1, 9, 9)
    inv_k_vals = np.logspace(np.log10(0.1), np.log10(100), 20)
    z = combine_success(success_collocated, success_noncollocated, success_ddp)

    y_vals = np.log10(inv_k_vals)
    x_grid, y_grid = np.meshgrid(m_vals, y_vals)

    cmap = plt.matplotlib.colors.ListedColormap(
        [
            (0.98, 0.92, 0.62),  # open-loop stable
            (0.74, 0.95, 0.74),  # PFL collocated
            (0.50, 0.85, 0.50),  # PFL non-collocated
            (0.20, 0.70, 0.20),  # DDP
            (0.95, 0.35, 0.35),  # fail
        ]
    )
    bounds = [0.5, 1.5, 2.5, 3.5, 4.5, 5.5]
    norm = plt.matplotlib.colors.BoundaryNorm(bounds, cmap.N)

    fig, ax = plt.subplots(figsize=(12, 8))
    mesh = ax.pcolormesh(
        x_grid,
        y_grid,
        z,
        cmap=cmap,
        norm=norm,
        shading="auto",
        linewidth=0.35,
        edgecolors=(1, 1, 1, 0.25),
    )
    ax.set_axisbelow(True)
    ax.grid(True, linestyle="--", alpha=0.6)

    # Theoretical boundary curves using SIP dynamics
    prop = SimpleNamespace()
    prop.analytical = 1
    prop.L = 1.0
    prop.ndof = 2
    prop.np = 10
    prop.h = 0.01
    prop.xi_star = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    prop.g_X_init = np.eye(4)
    prop.g_X_init[:, 0] = np.array([0.0, 0.0, 1.0, 0.0])
    prop.g_X_init[:, 2] = np.array([-1.0, 0.0, 0.0, 0.0])
    prop.r = 0.05
    jy = (np.pi / 4.0) * prop.r**4
    jz = jy
    jx = jy + jz
    area = np.pi * prop.r**2
    prop.G_bar = np.array([0.0, 0.0, 0.0, 0.0, 0.0, -9.81])
    prop.B = lambda x: np.array(
        [
            [0.0, 0.0],
            [1.0, x],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, 0.0],
            [0.0, 0.0],
        ]
    )

    h_mat = np.array([[1.0, 0.5], [0.5, 1.0 / 3.0]])
    h_inv = np.linalg.inv(h_mat)

    m_vals_dense = np.linspace(1.0, 9.0, 200)
    k_min_vals = np.zeros_like(m_vals_dense)
    k22_min_vals = np.zeros_like(m_vals_dense)

    for i, mass in enumerate(m_vals_dense):
        prop.mass_density = mass / (np.pi * prop.r**2 * prop.L)
        prop.M_bar = prop.mass_density * np.diag([jx, jy, jz, area, area, area])
        dgdq = dG_dq(np.zeros(prop.ndof), prop)
        d_g_dz = h_inv @ dgdq @ h_inv

        k22_min_vals[i] = -d_g_dz[1, 1] / 12.0
        eigs = eigvals(dgdq, h_mat)
        k_min_vals[i] = max(0.0, -np.min(np.real(eigs))) + 1e-6

    inv_k_min = 1.0 / k_min_vals
    inv_k22 = 1.0 / k22_min_vals

    print("k22_min_vals: min={}, max={}".format(np.nanmin(k22_min_vals), np.nanmax(k22_min_vals)))
    print("inv_k22: min={}, max={}".format(np.nanmin(inv_k22), np.nanmax(inv_k22)))

    def safe_log10(values: np.ndarray) -> np.ndarray:
        out = np.full_like(values, np.nan, dtype=float)
        mask = values > 0
        out[mask] = np.log10(values[mask])
        return out

    ax.plot(
        m_vals_dense,
        safe_log10(inv_k_min),
        color="#1f5fbf",
        linewidth=2.5,
        label="Minimum stiffness for open-loop instability",
    )
    k22_log = safe_log10(inv_k22)
    k22_mask = np.isfinite(k22_log)
    ax.plot(
        m_vals_dense[k22_mask],
        k22_log[k22_mask],
        color="#c23b22",
        linewidth=2.5,
        label="Maximum stiffness for zero dynamics stability",
    )

    ax.set_xlabel("Mass (kg)")
    ax.set_ylabel(r"Compliance $1/k$ (log scale)")
    ax.set_title("Control Feasibility Regions for the SIP", pad=14, fontweight="bold")

    def format_inv_k(val: float) -> str:
        if val >= 10 or val <= 0.1:
            return f"{val:.2f}".rstrip("0").rstrip(".")
        return f"{val:.2f}"

    ax.set_yticks(y_vals)
    ax.set_yticklabels([format_inv_k(val) for val in inv_k_vals])

    cbar = fig.colorbar(mesh, ax=ax, ticks=[1, 2, 3, 4, 5])
    cbar.ax.set_yticklabels(
        [
            "Open-loop stable",
            "PFL collocated",
            "PFL non-collocated",
            "DDP",
            "Fail",
        ]
    )

    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.95)

    out_path = results_path("python_plots", "control_feasibility_regions.png")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
