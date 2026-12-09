# softrobot: Crocoddyl models for soft and hybrid soft–rigid robots

Real-time C++ implementation of the NMPC/DDP controller from the paper. The robots are
[Crocoddyl](https://github.com/loco-3d/crocoddyl) action models. Their dynamics come from the
Geometric Variable Strain (GVS) model: 4th-order Magnus (Zanna) expansion, Gauss quadrature,
and analytical derivatives from the GVS recursive Newton–Euler algorithm (RNEA).

```
include/softrobot/
  action_model_soft_link.{hpp,hxx}           soft inverted pendulum (SIP): clamped soft link, tip torque
  action_model_r_soft_link.{hpp,hxx}         R-SIP: revolute joint + soft link (Legendre strain basis)
  action_model_inverted_pendulum.{hpp,hxx}   rigid pendulum (sanity check)
  compat.hpp                                 std:: vs boost:: smart pointers (Crocoddyl 3 vs 1.x/2.x)
  utils/                                     header-only GVS maths (Eigen only)
    adjoint_utils.hpp      hat, ad, Ad, co-adjoints, SE(3) inverse
    exp_map_T_map_d.hpp    exponential map, tangent map and its time derivative
    magnus.hpp             4th-order Magnus step
    gauss_quadrature.hpp   Gauss–Legendre nodes/weights, Legendre strain basis
    dynamics_derivatives.hpp  forward-pass terms for analytical derivatives
src/          explicit template instantiations
examples/     NMPC demos (inverted_pendulum, soft_link, r_soft_link, cdm_fddp)
experiments/  programs that produce the paper data (see table below)
tests/        unit tests (Eigen-only) and analytical-vs-finite-difference derivative tests (Crocoddyl)
```

## Build

```bash
cmake -S cpp -B build            # from the repository root
cmake --build build -j
ctest --test-dir build --output-on-failure
```

| Dependency | Needed for |
|---|---|
| Eigen ≥ 3.3 | everything (required) |
| Crocoddyl 3.x | the `softrobot` library, examples, experiments and derivative tests |
| mim_solvers | `r_soft_link` and `solver_comparison` (skipped if not found) |

If CMake can't find Crocoddyl it prints a warning and builds only the Eigen unit tests.
The action models themselves also compile against Crocoddyl 1.x/2.x (`boost::shared_ptr`) through
`softrobot/compat.hpp`; that is how the ROS package uses them. The examples and experiments need 3.x.

Without a system install, the PyPI wheels work: `pip install crocoddyl mim-solvers`, then
configure with `-DCMAKE_PREFIX_PATH=$(cmeel cmake)`. Depending on the wheel versions, CMake
may also ask for `cmeel-urdfdom`, `cmeel-urdfdom-headers`, `cmeel-cereal` and `cmeel-simde` (all on PyPI).
Options: `-DSOFTROBOT_BUILD_EXAMPLES=OFF`, `-DSOFTROBOT_BUILD_EXPERIMENTS=OFF`, `-DSOFTROBOT_BUILD_TESTS=OFF`.

## Experiments

Programs write CSV files to `<repo>/data/` and text summaries to `<repo>/results/notes/`.
Override with `-DSOFTROBOT_DATA_DIR=…` / `-DSOFTROBOT_NOTES_DIR=…`.

| Program | Output | Paper |
|---|---|---|
| `nominal_simulation` | `nominal_*.csv` | Fig. 1a |
| `disturbance_rejection` | `disturbance_case_*.csv` | Fig. 1b–c |
| `analytical_vs_numerical` | `analytical_vs_numerical_*.csv` | Fig. 2 |
| `ndof_computation_time` | `ndof_*.csv` | Sec. IV-C timings |
| `model_robustness` | `robustness_case_*.csv` | thesis (parameter mismatch) |
| `solver_comparison` | `solver_*.csv` | thesis (DDP/FDDP/BoxFDDP/SQP/CSQP) |

Plot them with the scripts in `python/plots/`.

## Tests

| Test | Needs | Checks |
|---|---|---|
| `test_lie_group` | Eigen | se(3)/SE(3) identities; exp map vs matrix exponential; tangent map and its derivative vs finite differences |
| `test_quadrature_and_basis` | Eigen | Gauss quadrature exactness, Legendre strain basis, Magnus step |
| `test_action_model_derivatives` | Crocoddyl | `calcDiff` (Fx, Fu, Lx, Lu) of the pendulum, SIP and R-SIP models vs `ActionModelNumDiff` |

The SIP and R-SIP analytical Jacobians match finite differences to ~2e-4 (relative to the largest
entry). That residual doesn't change with the step size, so it comes from the analytical derivative
formulas. The test tolerance is 1e-3.

The ROS package in `ros/soft_crocoddyl_ros` builds these same sources; there is no second copy.
