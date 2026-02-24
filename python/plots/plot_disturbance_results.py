import sys
from pathlib import Path

import csv
import matplotlib.pyplot as plt
import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[1]))
sys.path.append(str(Path(__file__).resolve().parent))
from utils.paths import data_path, results_path  # noqa: E402
from style import PALETTE, set_style  # noqa: E402


def safe_span(ax: plt.Axes, start: float, end: float) -> None:
    ax.axvspan(start, end, color=PALETTE["red"], alpha=0.15, linewidth=0)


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
    test_cases = [
        {
            "id": 1,
            "name": "Small_Force_Tip",
            "description": "Small Force at Tip (3N)",
            "gp": 9,
            "force": 3.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 2,
            "name": "Medium_Force_Tip",
            "description": "Medium Force at Tip (8N)",
            "gp": 9,
            "force": 8.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 3,
            "name": "Large_Force_Tip",
            "description": "Large Force at Tip (15N)",
            "gp": 9,
            "force": 15.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 4,
            "name": "Medium_Force_Middle",
            "description": "Medium Force at Middle (8N)",
            "gp": 5,
            "force": 8.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 5,
            "name": "Medium_Force_Base",
            "description": "Medium Force at Base (8N)",
            "gp": 1,
            "force": 8.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 6,
            "name": "Moment_Tip",
            "description": "Moment at Tip (5Nm)",
            "gp": 9,
            "force": 5.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 7,
            "name": "Combined_Force_Moment_Tip",
            "description": "Combined Force+Moment",
            "gp": 9,
            "force": 6.0,
            "start_time": 5.0,
            "end_time": 5.5,
        },
        {
            "id": 8,
            "name": "Long_Duration_Force",
            "description": "Long Duration (1s)",
            "gp": 7,
            "force": 10.0,
            "start_time": 5.0,
            "end_time": 6.0,
        },
        {
            "id": 9,
            "name": "Multiple_Pulses",
            "description": "Multiple Pulses",
            "gp": 8,
            "force": 12.0,
            "start_time": 4.0,
            "end_time": 4.2,
        },
        {
            "id": 10,
            "name": "Late_Disturbance",
            "description": "Late Disturbance",
            "gp": 6,
            "force": 8.0,
            "start_time": 12.0,
            "end_time": 12.5,
        },
    ]

    all_data: dict[int, np.ndarray] = {}
    valid_cases: list[int] = []

    for idx, case in enumerate(test_cases):
        filename = data_path(f"disturbance_case_{case['id']}_{case['name']}.csv")
        if filename.exists():
            all_data[idx] = load_csv(filename)
            valid_cases.append(idx)
            print(f"Loaded case {case['id']}: {case['description']}")
        else:
            print(f"Warning: missing file for case {case['id']} ({case['name']})")

    if not valid_cases:
        raise SystemExit("No valid disturbance test case data found.")

    plots_dir = results_path("python_plots", "disturbance_cases")
    summary_rows = []

    for case_num in valid_cases:
        case = test_cases[case_num]
        data = all_data[case_num]

        time = data["time"]
        q1 = data["q1"]
        q2 = data["q2"]
        q1_dot = data["q1_dot"]
        q2_dot = data["q2_dot"]
        pos_error_norm = data["position_error_norm"]
        vel_error_norm = data["velocity_error_norm"]
        u1 = data["u1"]
        total_cost = data["total_cost"]
        disturbance_active = data["disturbance_active"]

        dist_start = case["start_time"]
        dist_end = case["end_time"]
        dist_start2 = dist_end2 = None
        if case["name"] == "Multiple_Pulses":
            dist_start2, dist_end2 = 8.0, 8.2

        fig = plt.figure(figsize=(14, 9))
        gs = fig.add_gridspec(2, 3)

        ax = fig.add_subplot(gs[0, 0])
        ax.plot(time, q1, label="q1", color=PALETTE["blue"])
        ax.plot(time, q2, label="q2", color=PALETTE["orange"])
        ax.plot(time, np.zeros_like(time), linestyle="--", color=PALETTE["black"], label="target")
        safe_span(ax, dist_start, dist_end)
        if dist_start2 is not None:
            safe_span(ax, dist_start2, dist_end2)
        ax.set_title("State Evolution")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("States")
        ax.legend(frameon=False)

        ax = fig.add_subplot(gs[0, 1])
        ax.plot(time, u1, color=PALETTE["green"])
        safe_span(ax, dist_start, dist_end)
        if dist_start2 is not None:
            safe_span(ax, dist_start2, dist_end2)
        ax.set_title("Control Response")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("u(t)")

        ax = fig.add_subplot(gs[0, 2])
        ax.plot(time, total_cost, color=PALETTE["purple"])
        safe_span(ax, dist_start, dist_end)
        if dist_start2 is not None:
            safe_span(ax, dist_start2, dist_end2)
        ax.set_title("Cost Evolution")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Total Cost")

        ax = fig.add_subplot(gs[1, 0])
        ax.semilogy(time, pos_error_norm, label="Position", color=PALETTE["blue"])
        ax.semilogy(time, vel_error_norm, label="Velocity", color=PALETTE["red"])
        ax.axvline(dist_start, color="black", linestyle="--", linewidth=1.2)
        ax.axvline(dist_end, color="black", linestyle="--", linewidth=1.2)
        if dist_start2 is not None:
            ax.axvline(dist_start2, color="black", linestyle="--", linewidth=1.2)
            ax.axvline(dist_end2, color="black", linestyle="--", linewidth=1.2)
        ax.set_title("Tracking Error Evolution")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Error Norm")
        ax.legend(frameon=False)

        ax = fig.add_subplot(gs[1, 1])
        ax.plot(q1, q2, color=PALETTE["blue"])
        ax.scatter([q1[0]], [q2[0]], color="green", s=40, label="start")
        ax.scatter([q1[-1]], [q2[-1]], color="red", s=40, label="end")
        ax.scatter([0], [0], color="black", marker="x", s=60, label="target")
        dist_indices = np.where(disturbance_active > 0)[0]
        if dist_indices.size:
            ax.plot(q1[dist_indices], q2[dist_indices], color=PALETTE["red"], linewidth=3)
        ax.set_title("Phase Portrait")
        ax.set_xlabel("q1")
        ax.set_ylabel("q2")
        ax.axis("equal")
        ax.legend(frameon=False)

        ax = fig.add_subplot(gs[1, 2])
        ax.plot(time, pos_error_norm, color=PALETTE["blue"], label="Position Error")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Position Error")
        ax2 = ax.twinx()
        ax2.plot(time, disturbance_active * case["force"], color=PALETTE["red"], label="Disturbance")
        ax2.set_ylabel("Disturbance Magnitude")
        ax.set_title("Disturbance vs Error Response")

        fig.suptitle(f"Case {case['id']}: {case['description']}", fontsize=14, fontweight="bold")
        out_name = f"disturbance_case_{case['id']}_{case['name']}.png"
        out_path = results_path("python_plots", "disturbance_cases", out_name)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(out_path, dpi=300)
        plt.close(fig)
        print(f"Saved: {out_path}")

        disturb_indices = np.where(disturbance_active > 0)[0]
        if disturb_indices.size:
            disturb_start_idx = disturb_indices[0]
            disturb_end_idx = disturb_indices[-1]
            disturb_end_time = time[disturb_end_idx]
            max_error = np.max(pos_error_norm[disturb_start_idx:])
            recovery_threshold = 0.1 * max_error
            post_disturb_idx = np.where(time > disturb_end_time + 0.5)[0]
            if post_disturb_idx.size:
                recovery_candidates = post_disturb_idx[
                    np.where(pos_error_norm[post_disturb_idx] < recovery_threshold)[0]
                ]
                recovery_time = (
                    time[recovery_candidates[0]] - disturb_end_time
                    if recovery_candidates.size
                    else np.nan
                )
            else:
                recovery_time = np.nan
        else:
            max_error = np.max(pos_error_norm)
            recovery_time = np.nan

        settling_threshold = 0.05 * pos_error_norm[0]
        settling_idx = np.where(pos_error_norm < settling_threshold)[0]
        settling_time = time[settling_idx[0]] if settling_idx.size else np.nan

        summary_rows.append(
            {
                "Case": case["description"],
                "MaxError": max_error,
                "RecoveryTime": recovery_time,
                "MaxControl": np.max(np.abs(u1)),
                "RMSControl": np.sqrt(np.mean(u1**2)),
                "FinalError": pos_error_norm[-1],
                "SettlingTime": settling_time,
            }
        )

    summary_path = results_path("python_plots", "summary", "disturbance_analysis_summary.csv")
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_rows[0].keys())
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"Saved summary: {summary_path}")


if __name__ == "__main__":
    main()
