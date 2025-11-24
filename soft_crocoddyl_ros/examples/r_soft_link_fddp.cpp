#include "soft_crocoddyl_ros/action_model_r_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <fstream>
#include <cmath>

using namespace crocoddyl;

int main(int argc, char** argv) {
  constexpr bool   CALLBACKS     = false;
  constexpr int    ndof          = 4;

  // --- choose different dts ---
  constexpr double dt_solve      = 0.01;   // controller step (slower, longer dt)
  constexpr double dt_sim        = 0.0001;  // simulation step (faster, smaller dt)
  constexpr double horizon_time  = 1.0;    // seconds
  constexpr double total_time    = 20.0;   // seconds

  // Discretizations
  const std::size_t N  = static_cast<std::size_t>(std::llround(horizon_time / dt_solve)); // shooting nodes
  const std::size_t Tc = static_cast<std::size_t>(std::llround(total_time   / dt_solve)); // NMPC control steps
  const int m = static_cast<int>(std::llround(dt_solve / dt_sim));                         // sim substeps per control

  if (std::abs(dt_solve - m * dt_sim) > 1e-12) {
    std::cerr << "dt_solve must be an integer multiple of dt_sim (got dt_solve=" 
              << dt_solve << ", dt_sim=" << dt_sim << ")\n";
    return 1;
  }

  // ─────────────────────────────────────────────────────────
  // Shared physical parameters (only dt differs)
  // ─────────────────────────────────────────────────────────
  auto make_params = [&](double dt)->RSoftLinkParams<double> {
    RSoftLinkParams<double> p;
    p.ndof          = ndof;
    p.np            = 10;
    p.nu            = 1;
    p.dt            = dt;               // <<<<<<<<<< difference
    p.mass_density  = 1e3;
    p.radius        = 0.03;
    p.length        = 0.5;
    p.stiffness     = 1e6;
    p.damping       = 1e4;
    p.joint_stiffness = 0;
    p.joint_damping = 0;

    Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
    g_init.col(0) <<  0.0, 0.0, 1.0, 0.0;
    g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
    p.g_init = g_init;

    p.compute_B_soft = [](double x) {
      Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 3);
      B.setZero();
      B(1, 0) = 1;
      B(1, 1) = x;
      B(1, 2) = x * x;
      return B;
    };

    

    p.xi_star_soft  << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    p.xi_star_joint << 0.0, 0.0, 0.0, 0.0, 0.0, 0.0;
    p.B_joint       << 0.0, 1.0, 0.0, 0.0, 0.0, 0.0;
    return p;
  };

  const auto params_solver = make_params(dt_solve);
  const auto params_sim    = make_params(dt_sim);

  // Initial state
  Eigen::VectorXd x0(2*ndof);
  x0.setZero();
  x0(0) = M_PI;

  // Weights
  Eigen::VectorXd running_weights(2 * ndof + 1);
  running_weights.setConstant(1);
  running_weights(2 * ndof) = 1e-3;

  Eigen::VectorXd terminal_weights(2 * ndof + 1);
  terminal_weights.head(ndof).setConstant(1e5);
  terminal_weights.segment(ndof, ndof).setConstant(1e4);
  terminal_weights(2 * ndof) = 1.0;

  Eigen::VectorXd umin(1), umax(1);
  umin << -1.0;
  umax <<  1.0;

  // ─────────────────────────────────────────────────────────
  // Solver models (longer dt)  — wrapped with NumDiff as before
  // ─────────────────────────────────────────────────────────
  auto model_run_solver  = boost::make_shared<ActionModelRSoftLinkTpl<double>>(params_solver);
  auto model_term_solver = boost::make_shared<ActionModelRSoftLinkTpl<double>>(params_solver);

  model_run_solver->set_cost_weights(running_weights);
  model_run_solver->set_u_lb(umin);
  model_run_solver->set_u_ub(umax);

  model_term_solver->set_cost_weights(terminal_weights);
  model_term_solver->set_u_lb(umin);
  model_term_solver->set_u_ub(umax);

  // auto running_model = boost::make_shared<ActionModelNumDiff>(model_run_solver,  /*with_gauss_approx=*/false);
  // auto terminal_model = boost::make_shared<ActionModelNumDiff>(model_term_solver, /*with_gauss_approx=*/false);

  // Shooting problem at solver rate
  std::vector<boost::shared_ptr<ActionModelAbstract>> running_models(N, model_run_solver);
  auto problem = boost::make_shared<ShootingProblem>(x0, running_models, model_term_solver);

  // ─────────────────────────────────────────────────────────
  // Simulation model (shorter dt)  — used only to roll plant
  // ─────────────────────────────────────────────────────────
  auto model_sim = boost::make_shared<ActionModelRSoftLinkTpl<double>>(params_sim);
  model_sim->set_cost_weights(running_weights); // irrelevant for plant roll, but harmless
  model_sim->set_u_lb(umin);
  model_sim->set_u_ub(umax);

  // Warm start for solver (solver-rate horizon)
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  // Logging
  std::ofstream csv("../python_scripts/trajectory.csv");
  csv << "t";
  for (int i = 0; i < 2*ndof; ++i) csv << ",x" << i+1;
  csv << ",u\n";

  // ──────────────────────────────────────────────
  // NMPC loop
  // ──────────────────────────────────────────────
  Timer timer_total;
  double t_sim = 0.0;

  for (std::size_t k = 0; k < Tc; ++k) {
    SolverFDDP solver(problem);
    if (CALLBACKS) solver.setCallbacks({boost::make_shared<CallbackVerbose>()});

    Timer timer_solve;
    solver.solve(xs, us, 1);               // short solve / warm-started
    const double solve_ms = timer_solve.get_duration();
    std::cout << "[Step " << k << "] solve time [ms]: " << solve_ms << std::endl;

    // Updated warm start (solver horizon)
    xs = solver.get_xs();
    us = solver.get_us();

    // Control to apply over the next solver interval
    Eigen::VectorXd u_apply = us.front();  // size 1

    // ── Roll the plant for dt_solve using the sim model with m substeps ──
    Eigen::VectorXd x_sim = x0;
    for (int s = 0; s < m; ++s) {
      auto data_sim = model_sim->createData();
      model_sim->calc(data_sim, x_sim, u_apply);   // your model already uses symplectic Euler inside
      const Eigen::VectorXd x_next_sim = data_sim->xnext;

      // log at sim rate
      csv << t_sim;
      for (int i = 0; i < 2*ndof; ++i) csv << ',' << x_sim[i];
      csv << ',' << u_apply[0] << '\n';

      x_sim = x_next_sim;
      t_sim += dt_sim;
    }

    // New initial state for next NMPC iteration is the simulated state at t + dt_solve
    x0 = x_sim;

    // Shift warm start forward by one solver step (standard NMPC trick)
    std::rotate(xs.begin(), xs.begin() + 1, xs.end());
    xs.back() = xs.back();          // keep last as terminal guess
    xs.front() = x0;                // put current state at front

    std::rotate(us.begin(), us.begin() + 1, us.end());
    us.back().setZero();            // fresh control at the end

    // Tell the solver about the new initial state
    problem->set_x0(x0);
  }

  const double total_ms = timer_total.get_duration();
  std::cout << "Total NMPC runtime [ms]: " << total_ms << std::endl;
  csv.close();
  std::cout << "Logged to trajectory.csv\n";
  return 0;
}
