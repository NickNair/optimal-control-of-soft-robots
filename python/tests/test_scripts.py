"""Smoke tests: every plotting/analysis script runs on the committed data and writes figures.

Figures go to a temporary directory (SOFTROBOT_RESULTS_DIR), never to results/.
"""

import runpy
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

PYTHON_DIR = Path(__file__).resolve().parents[1]

SCRIPTS = [
    "plots/plot_nominal_results.py",
    "plots/plot_disturbance_results.py",
    "plots/plot_robustness_results.py",
    "plots/plot_solver_comparison.py",
    "plots/plot_ndof_computation_time.py",
    "plots/plot_analytical_vs_numerical.py",
    "plots/animate_sip_swingup.py",
    "experiments/control_feasibility_regions.py",
    "experiments/grid_ddp_success.py",
    "experiments/grid_pfl_success.py",
]


@pytest.fixture(autouse=True)
def results_dir(tmp_path, monkeypatch):
    monkeypatch.setenv("SOFTROBOT_RESULTS_DIR", str(tmp_path))
    yield tmp_path
    plt.close("all")


@pytest.mark.parametrize("script", SCRIPTS)
def test_script_produces_figures(script, results_dir):
    runpy.run_path(str(PYTHON_DIR / script), run_name="__main__")
    assert list(results_dir.rglob("*.png")) + list(results_dir.rglob("*.gif")), f"{script} wrote no figures"


def test_inverted_pendulum_plot(tmp_path, results_dir):
    t = np.linspace(0, 1, 11)
    csv = tmp_path / "trajectory.csv"
    pd.DataFrame({"t": t, "theta": np.cos(t), "theta_dot": -np.sin(t), "u": t}).to_csv(csv, index=False)
    module = runpy.run_path(str(PYTHON_DIR / "plots/plot_inverted_pendulum_trajectory.py"))
    module["main"]([str(csv)])
    assert (results_dir / "python_plots" / "inverted_pendulum_trajectory.png").exists()
