import re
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


def safe_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


def main() -> None:
    set_style()
    summary_path = data_path("solver_comparison_summary.csv")
    cost_path = data_path("solver_cost_vs_iter.csv")

    if not summary_path.exists() or not cost_path.exists():
        missing = [str(p) for p in [summary_path, cost_path] if not p.exists()]
        raise SystemExit(f"Missing data files: {', '.join(missing)}")

    summary_data = load_csv(summary_path)
    cost_data = load_csv(cost_path)
    traj_path = data_path("solver_trajectories.csv")
    traj_data = load_csv(traj_path) if traj_path.exists() else None

    solvers = list(summary_data["solver_name"])
    num_solvers = len(solvers)
    base_colors = [
        PALETTE["blue"],
        PALETTE["orange"],
        PALETTE["green"],
        PALETTE["red"],
        PALETTE["purple"],
        PALETTE["brown"],
        PALETTE["gray"],
    ]
    colors = base_colors[:num_solvers]
    markers = ["o", "s", "^", "d", "v", ">", "<"]
    line_styles = ["-", "--", "-.", ":", "-"]

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    ax = axes[0]
    legend_entries = []
    for i, solver_name in enumerate(solvers):
        mask = cost_data["solver_name"] == solver_name
        if np.any(mask):
            solver_costs = cost_data["cost"][mask]
            if np.any(~np.isnan(solver_costs)):
                ax.semilogy(
                    cost_data["iteration"][mask],
                    solver_costs,
                    color=colors[i],
                    marker=markers[i % len(markers)],
                    linestyle=line_styles[i % len(line_styles)],
                    markersize=5,
                    label=solver_name,
                )
                legend_entries.append(solver_name)
    ax.set_title("Cost Convergence Comparison")
    ax.set_xlabel("Iteration")
    ax.set_ylabel("Cost")
    if legend_entries:
        ax.legend(frameon=False)

    ax = axes[1]
    metrics = np.column_stack(
        [
            summary_data["iterations"],
            summary_data["solve_time_ms"] / 1000.0,
            summary_data["final_state_norm"] * 100.0,
            summary_data["control_effort"],
        ]
    )
    labels = ["Iterations", "Time (s)", "State Norm x100", "Control Effort"]
    x = np.arange(metrics.shape[1])
    width = 0.8 / num_solvers
    for i in range(num_solvers):
        ax.bar(
            x + i * width,
            metrics[i],
            width,
            color=colors[i],
            edgecolor="white",
            label=solvers[i],
        )
    ax.set_xticks(x + width * (num_solvers - 1) / 2)
    ax.set_xticklabels(labels)
    ax.set_title("Performance Metrics Comparison")
    ax.set_ylabel("Value")
    ax.legend(frameon=False, ncol=2)

    fig.suptitle("Solver Comparison for Soft Robot Control", fontsize=14, fontweight="bold")
    print(f"Saved: {save_figure(fig, 'solver_comparison_results.png')}")

    fig, axes = plt.subplots(2, 3, figsize=(14, 9))
    axes = axes.ravel()

    axes[0].bar(solvers, summary_data["iterations"], color=colors[:num_solvers], edgecolor="white")
    axes[0].set_title("Iterations to Convergence")
    axes[0].set_ylabel("Iterations")

    axes[1].bar(solvers, summary_data["solve_time_ms"], color=colors[:num_solvers], edgecolor="white")
    axes[1].set_title("Computation Time")
    axes[1].set_ylabel("Time (ms)")

    axes[2].bar(solvers, summary_data["final_state_norm"], color=colors[:num_solvers], edgecolor="white")
    axes[2].set_title("Target Accuracy")
    axes[2].set_ylabel("Final State Norm")
    axes[2].set_yscale("log")
    axes[2].axhline(1e-2, color="red", linestyle="--", linewidth=1.5)

    axes[3].bar(solvers, summary_data["control_effort"], color=colors[:num_solvers], edgecolor="white")
    axes[3].set_title("Control Effort Comparison")
    axes[3].set_ylabel("Integrated Control Effort")

    success = summary_data["converged_to_target"].astype(bool)
    axes[4].bar(solvers, success.astype(int), color=colors[:num_solvers], edgecolor="white")
    axes[4].set_title("Success Rate")
    axes[4].set_ylabel("Target Reached (1=Yes)")
    axes[4].set_ylim(0, 1.2)
    for i, ok in enumerate(success):
        label = "OK" if ok else "FAIL"
        color = "green" if ok else "red"
        axes[4].text(i, 1.05, label, ha="center", color=color, fontweight="bold")

    successful = success
    if successful.any():
        scatter_colors = np.array(colors)[successful]
        axes[5].scatter(
            summary_data["solve_time_ms"][successful],
            summary_data["final_state_norm"][successful],
            s=80,
            color=scatter_colors,
        )
        for i, ok in enumerate(successful):
            if ok:
                axes[5].text(
                    summary_data["solve_time_ms"][i],
                    summary_data["final_state_norm"][i],
                    f" {solvers[i]}",
                    fontsize=8,
                    fontweight="bold",
                )
    axes[5].set_title("Time vs Accuracy Trade-off")
    axes[5].set_xlabel("Computation Time (ms)")
    axes[5].set_ylabel("Final State Norm")
    axes[5].set_xscale("log")
    axes[5].set_yscale("log")

    fig.suptitle("Detailed Solver Performance Analysis", fontsize=14, fontweight="bold")
    print(f"Saved: {save_figure(fig, 'solver_detailed_metrics.png')}")

    if traj_data is not None and len(traj_data) > 0:
        for solver_name in sorted(np.unique(traj_data["solver_name"])):
            solver_mask = traj_data["solver_name"] == solver_name
            solver_traj = traj_data[solver_mask]
            if len(solver_traj) == 0:
                continue

            fig, axes = plt.subplots(2, 2, figsize=(10, 8))
            axes = axes.ravel()
            axes[0].plot(solver_traj["time_step"], solver_traj["q1"], color="#1f77b4")
            axes[0].set_title("q1")
            axes[0].set_xlabel("Time (s)")
            axes[0].set_ylabel("q1")

            axes[1].plot(solver_traj["time_step"], solver_traj["q2"], color="#ff7f0e")
            axes[1].set_title("q2")
            axes[1].set_xlabel("Time (s)")
            axes[1].set_ylabel("q2")

            axes[2].plot(solver_traj["time_step"], solver_traj["u1"], color="#2ca02c")
            axes[2].set_title("u1")
            axes[2].set_xlabel("Time (s)")
            axes[2].set_ylabel("u1")

            state_norm = np.sqrt(
                solver_traj["q1"] ** 2
                + solver_traj["q2"] ** 2
                + solver_traj["q1_dot"] ** 2
                + solver_traj["q2_dot"] ** 2
            )
            axes[3].plot(solver_traj["time_step"], state_norm, color="#d62728")
            axes[3].set_title("State Norm")
            axes[3].set_xlabel("Time (s)")
            axes[3].set_ylabel("||x||")
            axes[3].set_yscale("log")
            axes[3].axhline(1e-2, color="red", linestyle="--", linewidth=1)

            fig.suptitle(f"Solver Trajectories - {solver_name}", fontsize=14, fontweight="bold")
            out_name = f"solver_{safe_name(solver_name)}_trajectories.png"
            out_path = results_path("python_plots", out_name)
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            fig.savefig(out_path, dpi=300)
            plt.close(fig)
            print(f"Saved: {out_path}")

        if len(np.unique(traj_data["solver_name"])) > 1:
            fig, axes = plt.subplots(2, 2, figsize=(14, 9))
            axes = axes.ravel()
            legend_entries = []
            for i, solver_name in enumerate(solvers):
                solver_mask = traj_data["solver_name"] == solver_name
                solver_traj = traj_data[solver_mask]
                if len(solver_traj) == 0:
                    continue
                color = colors[i]
                legend_entries.append(solver_name)
                axes[0].plot(solver_traj["time_step"], solver_traj["q1"], color=color)
                axes[1].plot(solver_traj["time_step"], solver_traj["q2"], color=color)
                axes[2].plot(solver_traj["time_step"], solver_traj["u1"], color=color)
                state_norm = np.sqrt(
                    solver_traj["q1"] ** 2
                    + solver_traj["q2"] ** 2
                    + solver_traj["q1_dot"] ** 2
                    + solver_traj["q2_dot"] ** 2
                )
                axes[3].plot(solver_traj["time_step"], state_norm, color=color)

            axes[0].set_title("Joint 1 Comparison")
            axes[0].set_xlabel("Time (s)")
            axes[0].set_ylabel("q1")
            axes[1].set_title("Joint 2 Comparison")
            axes[1].set_xlabel("Time (s)")
            axes[1].set_ylabel("q2")
            axes[2].set_title("Control Input Comparison")
            axes[2].set_xlabel("Time (s)")
            axes[2].set_ylabel("u1")
            axes[3].set_title("State Norm Evolution")
            axes[3].set_xlabel("Time (s)")
            axes[3].set_ylabel("||x||")
            axes[3].set_yscale("log")
            axes[3].axhline(1e-2, color="red", linestyle="--", linewidth=1)
            for ax in axes:
                if legend_entries:
                    ax.legend(legend_entries, frameon=False)

            fig.suptitle("Trajectory Comparison - All Solvers", fontsize=14, fontweight="bold")
            print(f"Saved: {save_figure(fig, 'solver_trajectory_comparison.png')}")


if __name__ == "__main__":
    main()
