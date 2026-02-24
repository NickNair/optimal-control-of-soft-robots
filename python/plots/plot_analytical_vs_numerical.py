import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[1]))
sys.path.append(str(Path(__file__).resolve().parent))
from utils.paths import data_path, results_path  # noqa: E402
from style import PALETTE, set_style  # noqa: E402


def save_figure(fig: plt.Figure, filename: str) -> Path:
    out_path = results_path("python_plots", filename)
    for ax in fig.axes:
        ax.minorticks_on()
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    return out_path


def load_csv(path: Path) -> np.ndarray:
    data = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    if data.ndim == 0:
        data = np.array([data])
    return data


def main() -> None:
    set_style()
    summary_path = data_path("analytical_vs_numerical_summary.csv")
    detailed_path = data_path("analytical_vs_numerical_detailed.csv")

    if not summary_path.exists():
        raise SystemExit(f"Missing data file: {summary_path}")

    summary = load_csv(summary_path)
    detailed = load_csv(detailed_path) if detailed_path.exists() else None

    methods = list(summary["method"])
    uses_numerical = summary["uses_numerical_diff"].astype(bool)
    avg_solve_times = summary["avg_solve_time_ms"]

    colors = [PALETTE["green"], PALETTE["red"]]
    fig_cols = 2 if detailed is not None and len(detailed) > 0 else 1
    fig, axes = plt.subplots(1, fig_cols, figsize=(12, 5))
    if fig_cols == 1:
        axes = [axes]

    axes[0].bar(range(len(methods)), avg_solve_times, color=colors[: len(methods)])
    axes[0].set_xticks(range(len(methods)))
    axes[0].set_xticklabels(["Analytical" if not flag else "Numerical" for flag in uses_numerical])
    axes[0].set_ylabel("Average Solve Time (ms)")
    axes[0].set_title("Solve Time Comparison")

    if detailed is not None and len(detailed) > 0:
        analytical_data = detailed[~detailed["uses_numerical_diff"].astype(bool)]
        numerical_data = detailed[detailed["uses_numerical_diff"].astype(bool)]

        ax = axes[1]
        if len(analytical_data) > 0:
            ax.plot(
                analytical_data["iteration"],
                analytical_data["solve_time_ms"],
                color=colors[0],
                label="Analytical",
            )
        if len(numerical_data) > 0:
            ax.plot(
                numerical_data["iteration"],
                numerical_data["solve_time_ms"],
                color=colors[1],
                label="Numerical",
            )
        ax.set_title("Solve Time Evolution")
        ax.set_xlabel("NMPC Iteration")
        ax.set_ylabel("Solve Time (ms)")
        ax.legend(frameon=False)

    fig.suptitle("Analytical vs Numerical Gradients", fontsize=14, fontweight="bold")
    print(f"Saved: {save_figure(fig, 'analytical_vs_numerical_comparison.png')}")


if __name__ == "__main__":
    main()
