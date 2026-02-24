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
    csv_path = data_path("nominal_results.csv")
    if not csv_path.exists():
        raise SystemExit(f"Missing data file: {csv_path}")

    data = load_csv(csv_path)
    time = data["time"]
    q1 = data["q1"]
    q2 = data["q2"]
    q1_dot = data["q1_dot"]
    q2_dot = data["q2_dot"]
    pos_error_norm = data["position_error_norm"]
    vel_error_norm = data["velocity_error_norm"]
    u1 = data["u1"]
    total_cost = data["total_cost"]
    iterations = data["iterations"]
    solve_time_ms = data["solve_time_ms"]

    print("=== NOMINAL SIMULATION SUMMARY ===")
    print(f"Simulation duration: {time[-1]:.2f} s")
    print(f"Number of time steps: {len(time)}")
    print(f"Timestep: {time[1] - time[0]:.4f} s")
    print(f"Final position error: {pos_error_norm[-1]:.6f}")
    print(f"Final velocity error: {vel_error_norm[-1]:.6f}")
    print(f"Maximum |control|: {np.max(np.abs(u1)):.3f}")
    print(f"RMS control effort: {np.sqrt(np.mean(u1**2)):.3f}")
    print(f"Final cost: {total_cost[-1]:.3f}")
    print(f"Average solve time: {np.mean(solve_time_ms):.2f} ms")
    print(f"Max solve time: {np.max(solve_time_ms):.2f} ms")

    settling_threshold = 0.05 * pos_error_norm[0]
    settling_idx = np.where(pos_error_norm < settling_threshold)[0]
    if settling_idx.size:
        print(f"Settling time (5% of initial): {time[settling_idx[0]]:.2f} s")
    else:
        print("System did not settle within simulation time")

    tail_count = min(100, len(pos_error_norm) - 1)
    final_error_avg = np.mean(pos_error_norm[-tail_count:])
    print(f"Final average position error: {final_error_avg:.6f}")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].plot(time, q1, label="q1", color=PALETTE["blue"])
    axes[0].plot(time, q2, label="q2", color=PALETTE["green"])
    axes[0].plot(time, np.zeros_like(time), linestyle="--", color=PALETTE["black"], label="target")
    axes[0].set_title("State Evolution")
    axes[0].set_xlabel("Time (s)")
    axes[0].set_ylabel("States")
    axes[0].legend()

    axes[1].plot(time[9:], u1[9:], color=PALETTE["red"])
    axes[1].set_title("Control Input Over Time")
    axes[1].set_xlabel("Time (s)")
    axes[1].set_ylabel("u(t)")

    print(f"Saved: {save_figure(fig, 'nominal_states_control.png')}")

    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    axes[0].semilogy(time, pos_error_norm, color=PALETTE["blue"])
    axes[0].set_ylabel("Position Error Norm")
    axes[0].set_title("Tracking Error Evolution")

    axes[1].semilogy(time, vel_error_norm, color=PALETTE["red"])
    axes[1].set_xlabel("Time (s)")
    axes[1].set_ylabel("Velocity Error Norm")
    print(f"Saved: {save_figure(fig, 'nominal_errors.png')}")

    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.plot(time, total_cost, color=PALETTE["purple"])
    ax.set_title("Cost Evolution Over Time")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Total Cost")
    print(f"Saved: {save_figure(fig, 'nominal_cost.png')}")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].plot(time, solve_time_ms, color=PALETTE["orange"])
    axes[0].set_title("Solver Performance")
    axes[0].set_xlabel("Time (s)")
    axes[0].set_ylabel("Solve Time (ms)")

    axes[1].plot(time, iterations, color=PALETTE["blue"])
    axes[1].set_title("Solver Iterations")
    axes[1].set_xlabel("Time (s)")
    axes[1].set_ylabel("Iterations")
    print(f"Saved: {save_figure(fig, 'nominal_solver_stats.png')}")

    fig = plt.figure(figsize=(14, 8))
    gs = fig.add_gridspec(2, 3)

    ax = fig.add_subplot(gs[0, 0])
    ax.plot(time, q1, label="q1", color=PALETTE["blue"])
    ax.plot(time, q2, label="q2", color=PALETTE["green"])
    ax.set_title("State Evolution")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("States")
    ax.legend(frameon=False)

    ax = fig.add_subplot(gs[0, 1])
    ax.plot(time[9:], u1[9:], color=PALETTE["red"])
    ax.set_title("Control Input")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("u(t)")

    ax = fig.add_subplot(gs[0, 2])
    ax.semilogy(time, pos_error_norm, label="Position", color=PALETTE["blue"])
    ax.semilogy(time, vel_error_norm, label="Velocity", color=PALETTE["red"])
    ax.set_title("Error Norms")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Error")
    ax.legend(frameon=False)

    ax = fig.add_subplot(gs[1, 0])
    ax.plot(time, total_cost, color=PALETTE["purple"])
    ax.set_title("Total Cost")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Cost")

    ax = fig.add_subplot(gs[1, 1])
    ax.plot(time[1:], solve_time_ms[1:], color=PALETTE["orange"])
    ax.set_title("Solve Time")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Solve Time (ms)")

    ax = fig.add_subplot(gs[1, 2])
    ax.plot(q1, q2, color=PALETTE["blue"])
    ax.scatter([q1[0]], [q2[0]], color="green", s=40, label="start")
    ax.scatter([q1[-1]], [q2[-1]], color="red", s=40, label="end")
    ax.scatter([0], [0], color="black", marker="x", s=60, label="target")
    ax.set_title("Phase Portrait")
    ax.set_xlabel("q1")
    ax.set_ylabel("q2")
    ax.axis("equal")
    ax.legend(frameon=False)

    print(f"Saved: {save_figure(fig, 'nominal_simulation_summary.png')}")


if __name__ == "__main__":
    main()
