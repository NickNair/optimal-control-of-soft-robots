import sys
from pathlib import Path

import csv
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
    eq_path = data_path("equilibrium_positions.csv")
    if not eq_path.exists():
        raise SystemExit(f"Missing data file: {eq_path}")

    eq_table = load_csv(eq_path)
    num_cases = len(eq_table)
    print(f"Found {num_cases} robustness test cases")

    all_data: dict[int, np.ndarray] = {}
    valid_cases: list[int] = []

    for i in range(num_cases):
        case_id = int(eq_table["case_id"][i])
        case_name = eq_table["case_name"][i]
        filename = data_path(f"robustness_case_{case_id}_{case_name}.csv")
        if filename.exists():
            all_data[i] = load_csv(filename)
            valid_cases.append(i)
            print(f"Loaded case {case_id}: {eq_table['description'][i]}")
        else:
            print(f"Warning: missing file for case {case_id} ({case_name})")

    if not valid_cases:
        raise SystemExit("No valid robustness test data found.")

    plots_dir = results_path("python_plots", "robustness_cases")
    summary_rows = []

    for case_idx in valid_cases:
        case_info = {name: eq_table[name][case_idx] for name in eq_table.dtype.names}
        data = all_data[case_idx]

        time = data["time"]
        q1 = data["q1"]
        q2 = data["q2"]
        q1_dot = data["q1_dot"]
        q2_dot = data["q2_dot"]
        pos_error_norm = data["position_error_norm"]
        vel_error_norm = data["velocity_error_norm"]
        u1 = data["u1"]
        total_cost = data["total_cost"]

        fig = plt.figure(figsize=(14, 9))
        gs = fig.add_gridspec(2, 3)

        ax = fig.add_subplot(gs[0, 0])
        ax.plot(time, q1, label="q1", color=PALETTE["blue"])
        ax.plot(time, q2, label="q2", color=PALETTE["orange"])
        ax.plot(time, np.zeros_like(time), linestyle="--", color=PALETTE["black"], label="target")
        ax.set_title("State Evolution")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("States")
        ax.legend(frameon=False)

        ax = fig.add_subplot(gs[0, 1])
        ax.plot(time, u1, color=PALETTE["green"])
        ax.set_title("Control Response")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("u(t)")

        ax = fig.add_subplot(gs[0, 2])
        ax.semilogy(time, pos_error_norm, label="Position", color=PALETTE["blue"])
        ax.semilogy(time, vel_error_norm, label="Velocity", color=PALETTE["red"])
        ax.set_title("Error Evolution")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Error Norm")
        ax.legend(frameon=False)

        ax = fig.add_subplot(gs[1, 0])
        ax.plot(time, total_cost, color=PALETTE["purple"])
        ax.set_title("Cost Evolution")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Total Cost")

        ax = fig.add_subplot(gs[1, 1])
        ax.plot(q1, q2, color=PALETTE["blue"])
        ax.scatter([q1[0]], [q2[0]], color="green", s=40, label="start")
        ax.scatter([q1[-1]], [q2[-1]], color="red", s=40, label="end")
        ax.scatter([0], [0], color="black", marker="x", s=60, label="target")
        ax.set_title("Phase Portrait")
        ax.set_xlabel("q1")
        ax.set_ylabel("q2")
        ax.axis("equal")
        ax.legend(frameon=False)

        ax = fig.add_subplot(gs[1, 2])
        metrics_idx = slice(0, min(len(time), 500))
        ax.semilogy(time[metrics_idx], pos_error_norm[metrics_idx], color=PALETTE["blue"])
        ax.set_ylabel("Position Error")
        ax2 = ax.twinx()
        ax2.plot(time[metrics_idx], np.abs(u1[metrics_idx]), color=PALETTE["red"])
        ax2.set_ylabel("|Control|")
        ax.set_title("Performance vs Control Effort")
        ax.set_xlabel("Time (s)")

        mismatch_str = ""
        if case_info["error_level"] > 0:
            mismatch_str = f" ({case_info['error_level'] * 100:.0f}% mismatch)"
        fig.suptitle(
            f"Robustness Case {case_info['case_id']}: {case_info['description']}{mismatch_str}",
            fontsize=14,
            fontweight="bold",
        )

        out_name = f"robustness_case_{case_info['case_id']}_{case_info['case_name']}.png"
        out_path = results_path("python_plots", "robustness_cases", out_name)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(out_path, dpi=300)
        plt.close(fig)
        print(f"Saved: {out_path}")

        settling_threshold = 0.05 * pos_error_norm[0]
        settling_idx = np.where(pos_error_norm < settling_threshold)[0]
        settling_time = time[settling_idx[0]] if settling_idx.size else np.nan

        summary_rows.append(
            {
                "Case": case_info["description"],
                "FinalError": float(pos_error_norm[-1]),
                "MaxError": float(np.max(pos_error_norm)),
                "MaxControl": float(np.max(np.abs(u1))),
                "RMSControl": float(np.sqrt(np.mean(u1**2))),
                "SettlingTime": float(settling_time),
                "ParamType": case_info["param_type"],
                "ErrorLevel": float(case_info["error_level"] * 100.0),
            }
        )

    summary = {
        "Case": [row["Case"] for row in summary_rows],
        "FinalError": np.array([row["FinalError"] for row in summary_rows]),
        "MaxError": np.array([row["MaxError"] for row in summary_rows]),
        "MaxControl": np.array([row["MaxControl"] for row in summary_rows]),
        "RMSControl": np.array([row["RMSControl"] for row in summary_rows]),
        "SettlingTime": np.array([row["SettlingTime"] for row in summary_rows]),
        "ParamType": np.array([row["ParamType"] for row in summary_rows]),
        "ErrorLevel": np.array([row["ErrorLevel"] for row in summary_rows]),
    }
    summary_path = results_path("python_plots", "summary", "robustness_analysis_summary.csv")
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_rows[0].keys())
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"Saved summary: {summary_path}")

    param_types = np.unique(summary["ParamType"])
    mass_inc_idx = np.where(summary["ParamType"] == "mass_increase")[0].tolist()
    mass_dec_idx = np.where(summary["ParamType"] == "mass_decrease")[0].tolist()
    stiff_inc_idx = np.where(summary["ParamType"] == "stiffness_increase")[0].tolist()
    stiff_dec_idx = np.where(summary["ParamType"] == "stiffness_decrease")[0].tolist()

    mass_color = PALETTE["blue"]
    stiff_color = PALETTE["red"]

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    ax = axes[0]
    if mass_inc_idx:
        ax.plot(
            summary["ErrorLevel"][mass_inc_idx],
            summary["RMSControl"][mass_inc_idx],
            "o-",
            color=mass_color,
            label="Mass +",
        )
    if mass_dec_idx:
        ax.plot(
            summary["ErrorLevel"][mass_dec_idx],
            summary["RMSControl"][mass_dec_idx],
            "s--",
            color=mass_color,
            label="Mass -",
        )
    if stiff_inc_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_inc_idx],
            summary["RMSControl"][stiff_inc_idx],
            "^-",
            color=stiff_color,
            label="Stiffness +",
        )
    if stiff_dec_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_dec_idx],
            summary["RMSControl"][stiff_dec_idx],
            "v--",
            color=stiff_color,
            label="Stiffness -",
        )
    ax.set_title("RMS Control vs Parameter Mismatch")
    ax.set_xlabel("Parameter Mismatch (%)")
    ax.set_ylabel("RMS Control Effort")
    ax.legend(frameon=False)

    ax = axes[1]
    if mass_inc_idx:
        ax.plot(
            summary["ErrorLevel"][mass_inc_idx],
            summary["SettlingTime"][mass_inc_idx],
            "o-",
            color=mass_color,
            label="Mass +",
        )
    if mass_dec_idx:
        ax.plot(
            summary["ErrorLevel"][mass_dec_idx],
            summary["SettlingTime"][mass_dec_idx],
            "s--",
            color=mass_color,
            label="Mass -",
        )
    if stiff_inc_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_inc_idx],
            summary["SettlingTime"][stiff_inc_idx],
            "^-",
            color=stiff_color,
            label="Stiffness +",
        )
    if stiff_dec_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_dec_idx],
            summary["SettlingTime"][stiff_dec_idx],
            "v--",
            color=stiff_color,
            label="Stiffness -",
        )
    ax.set_title("Settling Time vs Parameter Mismatch")
    ax.set_xlabel("Parameter Mismatch (%)")
    ax.set_ylabel("Settling Time (s)")
    ax.legend(frameon=False)

    fig.suptitle("Model Robustness Analysis", fontsize=14, fontweight="bold")
    print(f"Saved: {save_figure(fig, 'robustness_comprehensive_analysis.png')}")

    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(2, 2)

    ax = fig.add_subplot(gs[0, 0])
    if mass_inc_idx:
        ax.plot(
            summary["ErrorLevel"][mass_inc_idx],
            summary["MaxControl"][mass_inc_idx],
            "o-",
            color=mass_color,
            label="Mass +",
        )
    if mass_dec_idx:
        ax.plot(
            summary["ErrorLevel"][mass_dec_idx],
            summary["MaxControl"][mass_dec_idx],
            "s--",
            color=mass_color,
            label="Mass -",
        )
    if stiff_inc_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_inc_idx],
            summary["MaxControl"][stiff_inc_idx],
            "^-",
            color=stiff_color,
            label="Stiffness +",
        )
    if stiff_dec_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_dec_idx],
            summary["MaxControl"][stiff_dec_idx],
            "v--",
            color=stiff_color,
            label="Stiffness -",
        )
    ax.set_title("Peak Control Effort")
    ax.set_xlabel("Parameter Mismatch (%)")
    ax.set_ylabel("Maximum |Control|")
    ax.legend(frameon=False)

    ax = fig.add_subplot(gs[0, 1])
    if mass_inc_idx:
        ax.plot(
            summary["ErrorLevel"][mass_inc_idx],
            summary["RMSControl"][mass_inc_idx],
            "o-",
            color=mass_color,
            label="Mass +",
        )
    if mass_dec_idx:
        ax.plot(
            summary["ErrorLevel"][mass_dec_idx],
            summary["RMSControl"][mass_dec_idx],
            "s--",
            color=mass_color,
            label="Mass -",
        )
    if stiff_inc_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_inc_idx],
            summary["RMSControl"][stiff_inc_idx],
            "^-",
            color=stiff_color,
            label="Stiffness +",
        )
    if stiff_dec_idx:
        ax.plot(
            summary["ErrorLevel"][stiff_dec_idx],
            summary["RMSControl"][stiff_dec_idx],
            "v--",
            color=stiff_color,
            label="Stiffness -",
        )
    ax.set_title("Average Control Effort")
    ax.set_xlabel("Parameter Mismatch (%)")
    ax.set_ylabel("RMS Control Effort")
    ax.legend(frameon=False)

    ax = fig.add_subplot(gs[1, :])
    if mass_inc_idx:
        efficiency = summary["FinalError"][mass_inc_idx] / summary["RMSControl"][mass_inc_idx]
        ax.semilogy(
            summary["ErrorLevel"][mass_inc_idx],
            efficiency,
            "o-",
            color=mass_color,
            label="Mass +",
        )
    if mass_dec_idx:
        efficiency = summary["FinalError"][mass_dec_idx] / summary["RMSControl"][mass_dec_idx]
        ax.semilogy(
            summary["ErrorLevel"][mass_dec_idx],
            efficiency,
            "s--",
            color=mass_color,
            label="Mass -",
        )
    if stiff_inc_idx:
        efficiency = summary["FinalError"][stiff_inc_idx] / summary["RMSControl"][stiff_inc_idx]
        ax.semilogy(
            summary["ErrorLevel"][stiff_inc_idx],
            efficiency,
            "^-",
            color=stiff_color,
            label="Stiffness +",
        )
    if stiff_dec_idx:
        efficiency = summary["FinalError"][stiff_dec_idx] / summary["RMSControl"][stiff_dec_idx]
        ax.semilogy(
            summary["ErrorLevel"][stiff_dec_idx],
            efficiency,
            "v--",
            color=stiff_color,
            label="Stiffness -",
        )
    ax.set_title("Control Efficiency (Error / RMS Control)")
    ax.set_xlabel("Parameter Mismatch (%)")
    ax.set_ylabel("Efficiency (log scale)")
    ax.legend(frameon=False)

    fig.suptitle(
        "Control Effort Analysis: Mass vs Stiffness Variations",
        fontsize=14,
        fontweight="bold",
    )
    print(f"Saved: {save_figure(fig, 'robustness_control_effort_analysis.png')}")


if __name__ == "__main__":
    main()
