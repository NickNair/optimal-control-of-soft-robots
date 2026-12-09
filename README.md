# Stabilizing Low-Stiffness Soft Robots at Unstable Equilibria

**Nikhil Nair**<sup>1</sup>, **Daniele Caradonna**<sup>2</sup>, **Anup Teejo Mathew**<sup>3</sup>, **Federico Renda**<sup>3</sup>, **Cosimo Della Santina**<sup>1</sup>, **Daniel Feliu-Talegon**<sup>4</sup><br>
<sup>1</sup>TU Delft · <sup>2</sup>Scuola Superiore Sant'Anna · <sup>3</sup>Khalifa University · <sup>4</sup>University of Seville

*[IEEE Conference on Decision and Control (CDC) 2026](https://css.paperplaza.net/conferences/conferences/CDC26/program/CDC26_ContentListWeb_4.html#that6_05)*

[![paper](https://img.shields.io/badge/arXiv-2610.17295-b31b1b)](https://arxiv.org/abs/2610.17295)
[![CDC 2026](https://img.shields.io/badge/CDC-2026-1f4e79)](https://css.paperplaza.net/conferences/conferences/CDC26/program/CDC26_ContentListWeb_4.html#that6_05)
[![thesis](https://img.shields.io/badge/MSc_thesis-TU_Delft-00a6d6)](https://repository.tudelft.nl/record/uuid:cc50c41d-1f8d-4328-adda-f1b2e3117635)
[![license](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![tests](https://github.com/NickNair/optimal-control-of-soft-robots/actions/workflows/tests.yml/badge.svg)](.github/workflows/tests.yml)

Real-time **NMPC with Differential Dynamic Programming** for underactuated soft robots. It uses a
Geometric Variable Strain (GVS) model with **analytical derivatives** and runs at 50–150 Hz. It
stabilizes soft robots in low-stiffness regimes where collocated and non-collocated PFL fail.

<p align="center">
  <a href="results/videos/hardware_experiment.mp4"><img src="results/animations/hardware_experiment.gif" width="80%" alt="Franka arm stabilizing a soft cable upright, with the model prediction alongside"></a>
</p>
<p align="center"><sub>Hardware: a Franka arm holds a soft cable at its unstable upright equilibrium (right), next to the GVS model (left).</sub></p>

## Results

| Swing-up (SIP) | Disturbance rejection | R-SIP and Soft Furuta |
|:-:|:-:|:-:|
| [<img src="results/animations/sip_swingup.gif" width="100%">](results/videos/sip_swingup.mp4) | [<img src="results/animations/disturbance_rejection.gif" width="100%">](results/videos/disturbance_rejection.mp4) | [<img src="results/animations/rsip_softfuruta.gif" width="100%">](results/videos/rsip_softfuruta.mp4) |
| From curled-up to upright in 1.7 s | Tip and mid-rod pushes, recovered in about 1 s | Underactuated: one rigid joint drives the soft link |

<p align="center">
  <img src="results/python_plots/control_feasibility_regions.png" width="55%" alt="Feasibility regions over mass and stiffness">
</p>
<p align="center"><sub>Where each controller stabilizes the SIP across mass and stiffness. NMPC/DDP (dark green) reaches the lowest stiffnesses.
Click a GIF for the full video; all videos are in <a href="results/videos">results/videos</a>.</sub></p>

## Repository

```
cpp/          C++ / Crocoddyl: action models, NMPC examples, paper experiments, tests
ros/          ROS 1 package for the Franka + cable hardware experiment
matlab/       prototype: GVS models (SIP, R-SIP, Soft Furuta, …), DDP/iLQR/PFL controllers
python/       figures, feasibility analysis, Python port of the SIP model, tests
data/         simulation output used by every figure (CSV / MAT)
results/      generated figures, videos, animations and run summaries
```

## Quick start

**Python: figures from the committed data**

```bash
pip install -r python/requirements.txt
python3 python/plots/plot_nominal_results.py        # → results/python_plots/
python3 python/plots/animate_sip_swingup.py         # → results/animations/sip_swingup.gif
```

**C++: NMPC with Crocoddyl 3** (`pip install crocoddyl` works too; see [`cpp/`](cpp))

```bash
cmake -S cpp -B build && cmake --build build -j
./build/sip_nmpc_minimal        # swing-up example below
./build/nominal_simulation      # paper experiment → data/nominal_results.csv
```

**MATLAB: prototype.** Each script loads its own model:

```matlab
run matlab/scripts/DDP_SIP.m           % also DDP_RSIP.m, DDP_SoftFuruta.m, collocated_PFL_SIP.m
```

**ROS: hardware.** `roslaunch soft_crocoddyl_ros nmpc_with_simulator.launch` (see [`ros/`](ros/soft_crocoddyl_ros)).

## Example: SIP swing-up in C++

From [`cpp/examples/sip_nmpc_minimal.cpp`](cpp/examples/sip_nmpc_minimal.cpp) (trimmed):

```cpp
SoftLinkParams<double> p;                       // 1 m rod, r = 3 cm, E = 1 MPa
p.ndof = 2;  p.dt = 0.01;
p.compute_B = [](double s) {                    // affine curvature k(s) = q1 + q2·s
  Eigen::Matrix<double, 6, Eigen::Dynamic> B = Eigen::Matrix<double, 6, Eigen::Dynamic>::Zero(6, 2);
  B(1, 0) = 1;  B(1, 1) = s;  return B;
};

auto running  = std::make_shared<ActionModelSoftLinkTpl<double>>(p);   // analytical derivatives
auto terminal = std::make_shared<ActionModelSoftLinkTpl<double>>(p);
auto problem  = std::make_shared<ShootingProblem>(x, std::vector<std::shared_ptr<ActionModelAbstract>>(100, running), terminal);
SolverFDDP solver(problem);

for (int k = 0; k <= 300; ++k) {                // receding horizon
  problem->set_x0(x);
  solver.solve(solver.get_xs(), solver.get_us(), 1);    // 1 warm-started DDP iteration
  plant->calc(plant_data, x, solver.get_us()[0]);       // apply first control
  x = plant_data->xnext;
}
```

## Paper ↔ code

| Result | Generate | Plot |
|---|---|---|
| Fig. 1: swing-up, disturbance rejection | `nominal_simulation`, `disturbance_rejection` | `plot_nominal_results.py`, `plot_disturbance_results.py` |
| Fig. 2: analytical vs numerical derivatives (4.4× faster) | `analytical_vs_numerical` | `plot_analytical_vs_numerical.py` |
| Fig. 3: feasibility over (m, k) | `matlab/experiments/grid_DDP_success.m`, `grid_PFL_success.m` | `control_feasibility_regions.py` |
| Fig. 4: R-SIP, Soft Furuta | `matlab/scripts/DDP_RSIP.m`, `DDP_SoftFuruta.m` | same scripts (states/input figure + `plot_robot` animation at the end) |
| Solve time vs DoF (7–28 ms) | `ndof_computation_time` | `plot_ndof_computation_time.py` |

C++ programs are in `cpp/experiments/` and write to `data/`. Plot scripts are in `python/plots/` and `python/experiments/`.

## Tests

```bash
python3 -m pytest                                  # Lie-group maths, SIP gravity model, every plot script
ctest --test-dir build --output-on-failure         # Lie-group maths, quadrature; with Crocoddyl: analytical vs finite-difference derivatives
```

## Citation

```bibtex
@article{nair2026stabilizing,
  title   = {Stabilizing Low-Stiffness Soft Robots at Unstable Equilibria: A Model-Based Optimal Control Approach},
  author  = {Nair, Nikhil and Caradonna, Daniele and Mathew, Anup Teejo and Renda, Federico and Della Santina, Cosimo and Feliu-Talegon, Daniel},
  journal = {arXiv preprint arXiv:2610.17295},
  year    = {2026}
}
```

Built on
[Crocoddyl](https://github.com/loco-3d/crocoddyl); GVS modelling follows [SoRoSim](https://github.com/SoROSim/SoRoSim).
Released under the [BSD 3-Clause License](LICENSE).
