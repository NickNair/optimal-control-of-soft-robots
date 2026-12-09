#include "softrobot/action_model_r_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/fddp.hpp"
#include "crocoddyl/core/solvers/box-fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"
#include <mim_solvers/sqp.hpp>
#include <mim_solvers/csqp.hpp>
#include "softrobot/utils/gauss_quadrature.hpp"

#include <iostream>
#include <fstream>
#include <cmath>

using namespace crocoddyl;

int main(int argc, char** argv) {
  constexpr bool   CALLBACKS     = false;
  constexpr int    ndof          = 4;

  // --- choose different dts ---
  constexpr double dt_solve      = 0.01;   // controller step (slower, longer dt)
  constexpr double dt_sim        = 0.01;  // simulation step (faster, smaller dt)
  constexpr double horizon_time  = 2.0;    // seconds
  constexpr double total_time    = 15.0;   // seconds

  // Discretizations
  const std::size_t N  = static_cast<std::size_t>(std::llround(horizon_time / dt_solve)); // shooting nodes
  const std::size_t Tc = static_cast<std::size_t>(std::llround(total_time   / dt_sim)); // NMPC control steps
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
    p.length        = 1.0;
    p.stiffness     = 2e6;
    p.damping       = 1e4;

    p.joint_stiffness = 0.0;
    p.joint_damping = 0.0;

    // p.mass_density  = 3546.6 ;
    // p.radius        = 0.009;
    // p.length        = 0.6;
    // p.stiffness     = 2.2069e7;
    // p.damping       = 2e4;

 
    Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
    g_init.col(0) <<  0.0, 0.0, 1.0, 0.0;
    g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
    p.g_init = g_init;

    p.compute_B_soft = [](double x) {
      Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 3);
      B.setZero();
      B(1, 0) = 1;
      B(1, 1) = x ;
      B(1, 2) = x * x ;
      return B;
    };

    
    // p.x_goal  << 0.0,0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0;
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

    
  Eigen::Matrix<double, Eigen::Dynamic, 1> w = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(8);
  // w[0] = -M_PI/4;
  // w[1] = 3.0;
  // Weights
  Eigen::VectorXd running_weights(2 * ndof + 1);
  running_weights.setConstant(1);
  running_weights(2 * ndof) = 1e-3;

  Eigen::VectorXd terminal_weights(2 * ndof + 1);
  terminal_weights.head(ndof).setConstant(1e3);
  terminal_weights.segment(ndof, ndof).setConstant(1e2);
  terminal_weights(2 * ndof) = 1.0;

  Eigen::VectorXd umin(1), umax(1);
  umin << -1.0;
  umax <<  1.0;

  // ─────────────────────────────────────────────────────────
  // Solver models (longer dt)  — wrapped with NumDiff as before
  // ─────────────────────────────────────────────────────────

  auto model_run_solver  = std::make_shared<ActionModelRSoftLinkTpl<double>>(params_solver);
  auto model_term_solver = std::make_shared<ActionModelRSoftLinkTpl<double>>(params_solver);

  model_run_solver->set_cost_weights(running_weights);
  model_run_solver->set_u_lb(umin);
  model_run_solver->set_u_ub(umax);
    std::cout<<"Here";
  model_run_solver->set_x_goal(w);
std::cout<<"Here";
  model_term_solver->set_cost_weights(terminal_weights);
  model_term_solver->set_u_lb(umin);
  model_term_solver->set_u_ub(umax);
  model_term_solver->set_x_goal(w);

  // auto running_model = std::make_shared<ActionModelNumDiff>(model_run_solver,  /*with_gauss_approx=*/false);
  // auto terminal_model = std::make_shared<ActionModelNumDiff>(model_term_solver, /*with_gauss_approx=*/false);

  // Shooting problem at solver rate
  std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run_solver);
  auto problem = std::make_shared<ShootingProblem>(x0, running_models, model_term_solver);

  // ─────────────────────────────────────────────────────────
  // Simulation model (shorter dt)  — used only to roll plant
  // ─────────────────────────────────────────────────────────
  auto model_sim = std::make_shared<ActionModelRSoftLinkTpl<double>>(params_sim);
  model_sim->set_cost_weights(running_weights); // irrelevant for plant roll, but harmless
  model_sim->set_u_lb(umin);
  model_sim->set_u_ub(umax);
  model_sim->set_x_goal(w);


  // choose Gauss point and wrench once
  int gp_mid = params_sim.np + 1;                   // midpoint GP
  Eigen::Matrix<double,6,1> wrench; wrench.setZero();
  wrench(3) = 1;                              // Fy = 5 N impulse (tune)
  model_sim->set_disturbance_gauss_point(gp_mid);
  model_sim->set_disturbance_wrench(wrench);
  model_sim->set_disturbance_scale(0.0);

  // Warm start for solver (solver-rate horizon)
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  // Logging
  std::ofstream csv(SOFTROBOT_DATA_DIR "/trajectory_.csv");
  csv << "t";
  for (int i = 0; i < 2*ndof; ++i) csv << ",x" << i+1;
  csv << ",u\n";

  // ──────────────────────────────────────────────
  // NMPC loop
  // ──────────────────────────────────────────────
  Timer timer_total;
  bool flag = true;
  bool flag2 = true;
  double t_sim = 0.0;
  for (std::size_t k = 0; k < Tc; ++k) {
     mim_solvers::SolverSQP solver(problem);
    // SolverFDDP solver(problem);
    // if (CALLBACKS) solver.setCallbacks({std::make_shared<CallbackVerbose>()});

    Timer timer_solve;
    solver.solve(xs, us, 1);               // short solve / warm-started
    const double solve_ms = timer_solve.get_duration();
    std::cout << "[Step " << k << "] solve time [ms]: " << solve_ms << std::endl;

    // Updated warm start (solver horizon)
    xs = solver.get_xs();
    us = solver.get_us();

    // Control to apply over the next solver interval
    Eigen::VectorXd u_apply = us.front();  // size 1
    double t = k * dt_sim;
    // if (t>=5.5 && flag)
    // {
    //   flag = false;
    //   w[0] = M_PI/4;
    //   w[1] = -3.0;
    //   model_run_solver->set_x_goal(w);
    //   model_term_solver->set_x_goal(w);
    //   std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run_solver);

    //   problem = std::make_shared<ShootingProblem>(x0, running_models, model_term_solver);
    // }

    // if (t>=5.0 && flag2)
    // {
    //   flag2 = false;
    //   w[0] = -M_PI;
    //   w[1] = 0.0;
    //   model_run_solver->set_x_goal(w);
    //   model_term_solver->set_x_goal(w);
    //   std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run_solver);

    //   problem = std::make_shared<ShootingProblem>(x0, running_models, model_term_solver);
    // }
    // if (t >=2.5000 && t < 3.0) {
    //         std::cout<<"DIST APPLIED";

    //   model_sim->set_disturbance_scale(1.0);   // ON
    // } else {
    //   model_sim->set_disturbance_scale(0.0);   // OFF
    // }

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
