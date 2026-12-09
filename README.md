# Stabilizing Low-Stiffness Soft Robots at Unstable Equilibria

Code, data and figures for

> **Stabilizing Low-Stiffness Soft Robots at Unstable Equilibria: A Model-Based Optimal Control Approach**
> Nikhil Nair, Daniele Caradonna, Anup Teejo Mathew, Federico Renda, Cosimo Della Santina, Daniel Feliu-Talegon
> arXiv:2610.17295, 2026. [[paper]](https://arxiv.org/abs/2610.17295) · [[MSc thesis]](https://repository.tudelft.nl/record/uuid:cc50c41d-1f8d-4328-adda-f1b2e3117635)

We stabilize underactuated, low-stiffness soft robots (where gravity dominates elasticity)
around unstable equilibria. The method is a nonlinear MPC built on Differential Dynamic
Programming (DDP). It uses a reduced-order Geometric Variable Strain (GVS) model with
analytical derivatives and runs in real time (50–150 Hz). It succeeds in mass–stiffness
regimes where collocated and non-collocated partial feedback linearization (PFL) fail. We
validate it on a Franka Emika Panda swinging up a deformable cable.

<p align="center">
  <img src="results/python_plots/control_feasibility_regions.png" width="48%" alt="Control feasibility regions">
  <img src="results/python_plots/nominal_states_control.png" width="48%" alt="Nominal SIP swing-up">
</p>

## Repository layout

| Folder | What it holds |
|---|---|
| [`matlab/`](matlab) | Prototype: GVS models (SIP, R-SIP, Soft Furuta, …), DDP/iLQR/PFL controllers, simulation and analysis scripts |
| [`cpp/`](cpp) | Real-time C++ implementation: Crocoddyl action models with analytical derivatives, NMPC examples, paper experiments, unit tests |
| [`ros/soft_crocoddyl_ros/`](ros/soft_crocoddyl_ros) | ROS 1 package used for the Franka + cable hardware experiment (NMPC service node, simulator, Franka bridge) |
| [`python/`](python) | Plotting and analysis of the paper figures, a Python port of the SIP gravity model, test suite |
| [`data/`](data) | Simulation output (CSV / MAT) used by the figures, plus motion-capture data from the experiment |
| [`results/`](results) | Generated figures, run summaries (`results/notes/`), simulation videos |
| [`docs/`](docs) | Figures for the thesis and slides |

This repository merges three earlier repositories, and their full git history is kept:
`optimal-control-of-soft-robots` (MATLAB + figures), `soft-crocoddyl` (now `cpp/`) and
`soft_crocoddyl_ros` (now `ros/soft_crocoddyl_ros/`).

## Paper ↔ code

| Paper | Generate data | Plot |
|---|---|---|
| Sec. IV-A, Fig. 1a: SIP swing-up | `cpp` → `nominal_simulation` · `matlab/scripts/DDP_SIP.m` | `python/plots/plot_nominal_results.py` |
| Fig. 1b–c: disturbance rejection | `cpp` → `disturbance_rejection` | `python/plots/plot_disturbance_results.py` |
| Fig. 2: analytical vs numerical derivatives | `cpp` → `analytical_vs_numerical` | `python/plots/plot_analytical_vs_numerical.py` |
| Sec. IV-B, Fig. 3: feasibility over (m, k) | `matlab/experiments/grid_DDP_success.m`, `grid_PFL_success.m` | `python/experiments/control_feasibility_regions.py` (also `grid_ddp_success.py`, `grid_pfl_success.py`) |
| Sec. IV-C, Fig. 4: R-SIP and Soft Furuta | `matlab/scripts/DDP_RSIP.m`, `DDP_SoftFuruta.m` | MATLAB figures |
| Sec. IV-C: solve time vs number of DoF | `cpp` → `ndof_computation_time` | `python/plots/plot_ndof_computation_time.py` |
| Sec. V, Figs. 5–6: Franka + cable | `ros/soft_crocoddyl_ros` · system ID: `matlab/experiments/identify_params.m` | — |
| Extra (thesis): model mismatch, solver comparison | `cpp` → `model_robustness`, `solver_comparison` | `plot_robustness_results.py`, `plot_solver_comparison.py` |

Each step reads from and writes to `data/`, so you can re-plot every figure from the committed
data without rebuilding anything.

## Quick start

### Python: figures and tests

```bash
python3 -m pip install -r python/requirements.txt
python3 python/plots/plot_nominal_results.py           # → results/python_plots/
python3 python/experiments/control_feasibility_regions.py
python3 -m pytest                                      # run from the repo root
```

### C++: Crocoddyl NMPC

Requirements: CMake ≥ 3.14, a C++17 compiler, Eigen 3,
[Crocoddyl](https://github.com/loco-3d/crocoddyl) 3.x (`pip install crocoddyl` works too), and (optionally)
[mim_solvers](https://github.com/machines-in-motion/mim_solvers) for the SQP/CSQP comparisons.

```bash
cmake -S cpp -B build
cmake --build build -j
ctest --test-dir build --output-on-failure   # unit tests (need only Eigen)
./build/nominal_simulation                   # writes CSVs into data/
```

Without Crocoddyl, CMake still builds and runs the Eigen-only unit tests. See [`cpp/README.md`](cpp/README.md).

### MATLAB: prototype

Every script sets its own path. Open one in `matlab/scripts/` and run it:

```matlab
run matlab/scripts/DDP_SIP.m
```

Scripts call `add_repo_paths('<model>')`, which puts the shared folders and **one** model on
the path (`SIP`, `RSIP`, `CDM`, `ClosedSIP`, `SoftFuruta`, `SoftRigid`). The model folders
reuse function names (`FK`, `computeK`, …), so only one model may be on the path at a time.

### ROS: hardware experiment

See [`ros/soft_crocoddyl_ros/README.md`](ros/soft_crocoddyl_ros/README.md).

## Tests

| Suite | Command | What it checks |
|---|---|---|
| C++ | `ctest --test-dir build` | Eigen only: SE(3)/se(3) operator identities, exp and tangent maps against the matrix exponential and finite differences, Gauss quadrature, Legendre basis, Magnus step. With Crocoddyl: analytical action-model derivatives (SIP, R-SIP) against finite differences |
| Python | `python3 -m pytest` | Same Lie-group identities for the Python port; SIP gravity stiffness `dG/dq` against its closed form and a finite-difference Hessian of the potential; every plotting script runs on the committed data |
| MATLAB | `matlab/scripts/validateSIP_model.m`, `validateRSIP_model.m`, `compare_dynamics_and_gradients_implementation.m` | Model and gradient validation against [SoRoSim](https://github.com/SoROSim/SoRoSim) and finite differences |

CI runs the C++ and Python suites on every push (`.github/workflows/tests.yml`).

## Citation

```bibtex
@article{nair2026stabilizing,
  title   = {Stabilizing Low-Stiffness Soft Robots at Unstable Equilibria: A Model-Based Optimal Control Approach},
  author  = {Nair, Nikhil and Caradonna, Daniele and Mathew, Anup Teejo and Renda, Federico and Della Santina, Cosimo and Feliu-Talegon, Daniel},
  journal = {arXiv preprint arXiv:2610.17295},
  year    = {2026}
}
```

## Acknowledgements

Supported in part by the Dutch Research Foundation (NWO) through VENI grant ROSES 20297 (Project
EMERGE), and by the European Union (ERC, RIPLEY, 101165078). The C++ implementation builds on
[Crocoddyl](https://github.com/loco-3d/crocoddyl). The GVS modelling follows
[SoRoSim](https://github.com/SoROSim/SoRoSim) (Mathew et al., IJRR 2025).
