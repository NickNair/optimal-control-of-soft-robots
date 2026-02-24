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
    summary_path = data_path("ndof_computation_time_summary.csv")
    detailed_path = data_path("ndof_solve_times_detailed.csv")

    if not summary_path.exists():
        raise SystemExit(f"Missing data file: {summary_path}")

    summary = load_csv(summary_path)
    detailed = load_csv(detailed_path) if detailed_path.exists() else None

    ndof_values = summary["ndof"]
    avg_solve_times = summary["avg_solve_time_ms"]
    total_sim_times = summary["total_simulation_time_ms"]
    avg_costs = summary["avg_cost"]
    final_norms = summary["final_state_norm"]
    converged = summary["converged"].astype(bool)

    fig, axes = plt.subplots(2, 3, figsize=(14, 9))
    axes = axes.ravel()

    successful = converged
    if successful.any():
        axes[0].loglog(ndof_values[successful], avg_solve_times[successful], "o-", markersize=6)
        if np.sum(successful) >= 3:
            log_ndof = np.log(ndof_values[successful])
            log_times = np.log(avg_solve_times[successful])
            p = np.polyfit(log_ndof, log_times, 1)
            ndof_fit = np.linspace(ndof_values.min(), ndof_values.max(), 100)
            time_fit = np.exp(p[1]) * (ndof_fit**p[0])
            axes[0].loglog(ndof_fit, time_fit, "--", color="red", linewidth=1.8)
    axes[0].set_title("Average Solve Time vs NDOF")
    axes[0].set_xlabel("NDOF")
    axes[0].set_ylabel("Average Solve Time (ms)")

    if successful.any():
        axes[1].semilogy(
            ndof_values[successful],
            total_sim_times[successful],
            "s-",
            color=PALETTE["orange"],
        )
    axes[1].set_title("Total Simulation Time")
    axes[1].set_xlabel("NDOF")
    axes[1].set_ylabel("Total Time (ms)")

    if successful.any():
        scatter = axes[2].scatter(
            avg_solve_times[successful],
            final_norms[successful],
            c=ndof_values[successful],
            s=80,
            cmap="viridis",
        )
        fig.colorbar(scatter, ax=axes[2], label="NDOF")
    axes[2].set_title("Speed vs Accuracy Trade-off")
    axes[2].set_xlabel("Average Solve Time (ms)")
    axes[2].set_ylabel("Final State Norm")
    axes[2].set_yscale("log")

    efficiency = 1.0 / (avg_solve_times * ndof_values)
    axes[3].bar(ndof_values, efficiency, color=PALETTE["green"], edgecolor="white")
    axes[3].set_title("Computational Efficiency")
    axes[3].set_xlabel("NDOF")
    axes[3].set_ylabel("1 / (ms * NDOF)")

    if detailed is not None and len(detailed) > 0:
        axes[4].set_title("Cost Evolution During NMPC")
        for ndof_val in sorted(np.unique(detailed["ndof"])):
            mask = detailed["ndof"] == ndof_val
            ndof_data = detailed[mask]
            iterations = ndof_data["iteration"]
            costs = ndof_data["cost"]
            step = max(1, len(iterations) // 200)
            axes[4].semilogy(iterations[::step], costs[::step], label=f"NDOF={ndof_val}")
        axes[4].set_xlabel("NMPC Iteration")
        axes[4].set_ylabel("Cost")
        axes[4].legend(frameon=False)
    else:
        axes[4].bar(ndof_values, avg_costs, color=PALETTE["blue"], edgecolor="white")
        axes[4].set_yscale("log")
        axes[4].set_title("Average Cost by NDOF")
        axes[4].set_xlabel("NDOF")
        axes[4].set_ylabel("Average Cost")

    success_rate = converged.astype(int) * 100
    axes[5].bar(ndof_values, success_rate, color=PALETTE["brown"], edgecolor="white")
    axes[5].set_title("NMPC Convergence Success")
    axes[5].set_xlabel("NDOF")
    axes[5].set_ylabel("Success Rate (%)")
    axes[5].set_ylim(0, 120)
    for i, ok in enumerate(converged):
        label = "SUCCESS" if ok else "FAILED"
        color = "green" if ok else "red"
        axes[5].text(ndof_values[i], 60, label, ha="center", color=color, fontweight="bold")

    fig.suptitle("NDOF vs Computation Time Analysis", fontsize=14, fontweight="bold")
    print(f"Saved: {save_figure(fig, 'ndof_computation_analysis.png')}")

    if detailed is not None and len(detailed) > 0:
        unique_ndof = sorted(np.unique(detailed["ndof"]))
        ncols = 2
        nrows = int(np.ceil(len(unique_ndof) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(12, 4 * nrows))
        axes = np.array(axes).reshape(-1)
        for ax, ndof_val in zip(axes, unique_ndof):
            mask = detailed["ndof"] == ndof_val
            solve_times = detailed["solve_time_ms"][mask]
            ax.hist(solve_times, bins=30, density=True, alpha=0.7, color="#1f77b4")
            mean_time = np.mean(solve_times)
            median_time = np.median(solve_times)
            ax.axvline(mean_time, color="red", linewidth=1.5)
            ax.axvline(median_time, color="green", linestyle="--", linewidth=1.5)
            ax.set_title(f"NDOF={ndof_val}: Solve Time Distribution")
            ax.set_xlabel("Solve Time (ms)")
            ax.set_ylabel("Probability")
        for ax in axes[len(unique_ndof) :]:
            ax.axis("off")
        fig.suptitle("Solve Time Distribution Analysis", fontsize=14, fontweight="bold")
        print(f"Saved: {save_figure(fig, 'ndof_timing_distributions.png')}")

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    axes = axes.ravel()

    if successful.any():
        axes[0].loglog(ndof_values[successful], avg_solve_times[successful], "o-", label="Measured")
        if np.sum(successful) >= 2:
            ndof_theory = np.arange(1, 11)
            scale_idx = np.where(successful)[0][0]
            scale_factor = avg_solve_times[scale_idx] / (ndof_values[scale_idx] ** 3)
            axes[0].loglog(ndof_theory, scale_factor * ndof_theory, "--", label="O(n)")
            axes[0].loglog(ndof_theory, scale_factor * ndof_theory**2, "-.", label="O(n^2)")
            axes[0].loglog(ndof_theory, scale_factor * ndof_theory**3, ":", label="O(n^3)")
        axes[0].legend(frameon=False)
    axes[0].set_title("Computational Scaling Comparison")
    axes[0].set_xlabel("NDOF")
    axes[0].set_ylabel("Solve Time (ms)")

    if successful.any():
        estimated_memory = (2 * ndof_values) ** 2
        axes[1].loglog(ndof_values[successful], estimated_memory[successful], "s-")
    axes[1].set_title("Memory Scaling Estimate")
    axes[1].set_xlabel("NDOF")
    axes[1].set_ylabel("Estimated Memory (elements)")

    if successful.any():
        throughput = 1000.0 / avg_solve_times
        axes[2].plot(ndof_values[successful], throughput[successful], "d-")
    axes[2].set_title("NMPC Throughput")
    axes[2].set_xlabel("NDOF")
    axes[2].set_ylabel("Iterations per Second")

    if successful.any():
        normalized_cost = avg_costs[successful] / np.min(avg_costs[successful])
        normalized_time = avg_solve_times[successful] / np.min(avg_solve_times[successful])
        scatter = axes[3].scatter(
            normalized_time,
            normalized_cost,
            c=ndof_values[successful],
            s=80,
            cmap="viridis",
        )
        fig.colorbar(scatter, ax=axes[3], label="NDOF")
    axes[3].set_title("Cost vs Time Trade-off")
    axes[3].set_xlabel("Normalized Solve Time")
    axes[3].set_ylabel("Normalized Cost")

    fig.suptitle("Computational Scaling Analysis", fontsize=14, fontweight="bold")
    print(f"Saved: {save_figure(fig, 'ndof_scaling_analysis.png')}")

    print("=== COMPUTATIONAL PERFORMANCE SUMMARY ===")
    print("NDOF  AvgSolve(ms)  TotalSim(s)  Speedup  FinalNorm  Success")
    print("-" * 70)
    baseline_time = np.min(avg_solve_times[successful]) if successful.any() else np.nan
    for i in range(len(ndof_values)):
        speedup = baseline_time / avg_solve_times[i] if successful.any() else np.nan
        success_label = "YES" if converged[i] else "NO"
        print(
            f"{ndof_values[i]:<5d} {avg_solve_times[i]:<13.3f} "
            f"{total_sim_times[i] / 1000.0:<12.2f} {speedup:<7.2f} "
            f"{final_norms[i]:<9.2e} {success_label}"
        )


if __name__ == "__main__":
    main()
