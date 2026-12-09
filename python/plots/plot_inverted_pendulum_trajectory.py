"""Plot (and optionally animate) the rigid inverted-pendulum trajectory.

The CSV is written by the C++ example ``cpp/examples/inverted_pendulum_fddp.cpp``.

Usage:
    python3 python/plots/plot_inverted_pendulum_trajectory.py [path/to/trajectory.csv] [--animate]
"""

import sys
from pathlib import Path

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.append(str(Path(__file__).resolve().parents[1]))
from utils.paths import data_path, results_path  # noqa: E402

PENDULUM_LENGTH = 1.0  # [m]


def plot_states(df: pd.DataFrame) -> plt.Figure:
    fig, axes = plt.subplots(3, 1, figsize=(10, 6), sharex=True)
    axes[0].plot(df["t"], df["theta"])
    axes[0].set_ylabel("Theta [rad]")
    axes[1].plot(df["t"], df["theta_dot"], color="orange")
    axes[1].set_ylabel("Theta dot [rad/s]")
    axes[2].plot(df["t"][:-1], df["u"][:-1], color="green")
    axes[2].set_ylabel("Torque [Nm]")
    axes[2].set_xlabel("Time [s]")
    for ax in axes:
        ax.grid(True)
    fig.tight_layout()
    return fig


def animate(df: pd.DataFrame) -> None:
    theta = df["theta"].to_numpy()
    x = PENDULUM_LENGTH * np.sin(theta)
    y = -PENDULUM_LENGTH * np.cos(theta)
    fig, ax = plt.subplots()
    ax.set_aspect("equal")
    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.2, 1.2)
    (line,) = ax.plot([], [], "o-", lw=3)

    def update(i):
        line.set_data([0, x[i]], [0, y[i]])
        return (line,)

    fig._anim = animation.FuncAnimation(fig, update, frames=len(theta), interval=30, blit=True)
    ax.set_title("Pendulum Animation")
    plt.show()


def main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    csv = Path(next((a for a in args if not a.startswith("--")), data_path("inverted_pendulum_trajectory.csv")))
    df = pd.read_csv(csv)
    fig = plot_states(df)
    out = results_path("python_plots", "inverted_pendulum_trajectory.png")
    fig.savefig(out)
    print(f"Saved {out}")
    if "--animate" in args:
        animate(df)


if __name__ == "__main__":
    main()
