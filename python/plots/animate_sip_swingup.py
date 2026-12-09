"""Animate the soft inverted pendulum (SIP) swing-up from data/nominal_results.csv.

The SIP has affine curvature k(s) = q1 + q2 * s on a rod of length 1, so its bending
angle is theta(s) = q1 * s + q2 * s^2 / 2. The rod starts curled up under gravity and the
NMPC/DDP controller (tip torque u) brings it to the unstable upright equilibrium q = 0.

Usage:
    python3 python/plots/animate_sip_swingup.py   # writes results/animations/sip_swingup.gif
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402

sys.path.append(str(Path(__file__).resolve().parents[1]))
sys.path.append(str(Path(__file__).resolve().parent))
from style import PALETTE, set_style  # noqa: E402
from utils.paths import data_path, results_path  # noqa: E402

DURATION = 4.0  # seconds of simulation to show (swing-up settles in 1.7 s)
STRIDE = 4  # simulation steps per frame (dt = 0.01 s -> 25 fps in real time)
S = np.linspace(0.0, 1.0, 60)


def rod_shape(q1: float, q2: float) -> tuple[np.ndarray, np.ndarray]:
    """Planar centre-line of the rod; base at the origin, upright = +z."""
    theta = q1 * S + 0.5 * q2 * S**2
    ds = S[1] - S[0]
    # trapezoidal integration of (sin theta, cos theta)
    x = np.concatenate(([0.0], np.cumsum(0.5 * (np.sin(theta[1:]) + np.sin(theta[:-1])) * ds)))
    z = np.concatenate(([0.0], np.cumsum(0.5 * (np.cos(theta[1:]) + np.cos(theta[:-1])) * ds)))
    return x, z


def main() -> None:
    set_style()
    df = pd.read_csv(data_path("nominal_results.csv"))
    df = df[df["time"] <= DURATION].iloc[::STRIDE].reset_index(drop=True)
    shapes = [rod_shape(a, b) for a, b in zip(df["q1"], df["q2"])]

    fig, (ax_rod, ax_u) = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={"width_ratios": [1, 1.25]})

    ax_rod.set_aspect("equal")
    ax_rod.set_xlim(-0.75, 0.75)
    ax_rod.set_ylim(-0.72, 1.12)
    ax_rod.axhline(0.0, color=PALETTE["gray"], lw=0.8)
    ax_rod.plot([0, 0], [0, 1], ls="--", color=PALETTE["gray"], lw=1)
    ax_rod.plot([-0.08, 0.08], [0, 0], color=PALETTE["black"], lw=5, solid_capstyle="butt")
    (rod,) = ax_rod.plot([], [], color=PALETTE["blue"], lw=4, solid_capstyle="round")
    (tip,) = ax_rod.plot([], [], "o", color=PALETTE["red"], ms=6)
    (trace,) = ax_rod.plot([], [], color=PALETTE["red"], lw=0.8, alpha=0.5)
    stamp = ax_rod.text(0.03, 0.04, "", transform=ax_rod.transAxes, va="bottom")
    ax_rod.set_xticks([])
    ax_rod.set_yticks([])
    ax_rod.set_title("Soft inverted pendulum")
    ax_rod.text(-0.06, 1.0, "upright\ntarget", fontsize=7, color=PALETTE["gray"], va="top", ha="right")

    ax_u.plot(df["time"], df["q1"], color=PALETTE["blue"], label=r"$q_1$")
    ax_u.plot(df["time"], df["q2"], color=PALETTE["green"], label=r"$q_2$")
    ax_u.plot(df["time"], df["u1"], color=PALETTE["orange"], label=r"$u$ [Nm]")
    ax_u.axhline(0.0, color=PALETTE["gray"], lw=0.8)
    cursor = ax_u.axvline(0.0, color=PALETTE["black"], lw=1)
    ax_u.set_xlim(0, DURATION)
    ax_u.set_xlabel("time [s]")
    ax_u.set_title("States and torque (NMPC/DDP)")
    ax_u.legend(loc="lower right", fontsize=8, frameon=False)
    fig.tight_layout()

    tip_x, tip_z = [], []

    def update(i):
        x, z = shapes[i]
        rod.set_data(x, z)
        tip.set_data([x[-1]], [z[-1]])
        if i == 0:
            tip_x.clear()
            tip_z.clear()
        tip_x.append(x[-1])
        tip_z.append(z[-1])
        trace.set_data(tip_x, tip_z)
        t = df["time"][i]
        stamp.set_text(f"t = {t:.2f} s")
        cursor.set_xdata([t, t])
        return rod, tip, trace, stamp, cursor

    anim = FuncAnimation(fig, update, frames=len(shapes), blit=False)
    out = results_path("animations", "sip_swingup.gif")
    anim.save(out, writer=PillowWriter(fps=25), dpi=80)
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
