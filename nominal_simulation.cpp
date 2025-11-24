#include "softrobot/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/box-fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <fstream>
#include <iomanip>

using namespace crocoddyl;

int main(int argc, char** argv) {
  constexpr bool CALLBACKS = false;  // Disable callbacks for cleaner output
  constexpr unsigned int MAXITER = 1000;
  constexpr double dt = 0.01;
  constexpr int ndof = 2;

  constexpr std::size_t N = (int)(1.0/dt);        // Horizon length (1 second)
  constexpr std::size_t T = (int)(20/dt);       // Total simulation time (20 seconds)

  std::cout << "=== NOMINAL SIMULATION STUDY ===" << std::endl;
  std::cout << "Horizon length: " << N << " steps (" << N*dt << " sec)" << std::endl;
  std::cout << "Simulation time: " << T << " steps (" << T*dt << " sec)" << std::endl;
  std::cout << "Timestep: " << dt << " sec" << std::endl;

  // Define soft link parameters
  SoftLinkParams<double> params;
  params.ndof = ndof;
  params.np = 10;
  params.nu = 1;
  params.dt = dt;
  params.mass_density = 1e3;
  params.radius = 0.03;
  params.stiffness = 1e6;
  params.damping = 1e4;

  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
  g_init.col(0) << 0.0, 0.0, 1.0, 0.0;
  g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
  params.g_init = g_init;

  params.compute_B = [](double x) {
    Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 2);
    B.setZero();
    B(1, 0) = 1;
    B(1, 1) = x;
    return B;
  };

  params.xi_star << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;

  Eigen::VectorXd umin(1), umax(1);
  umin << -5.0;
  umax <<  5.0;

  // Initial state
  Eigen::VectorXd x0(2*ndof);
  x0 << 8.5879, -11.5744, 0.0, 0.0;

  // Target state (regulation to origin)
  Eigen::VectorXd x_target(2*ndof);
  x_target.setZero();

  std::cout << "Initial state: [" << x0.transpose() << "]" << std::endl;
  std::cout << "Target state:  [" << x_target.transpose() << "]" << std::endl;

  // Cost weights
  Eigen::VectorXd running_weights(2 * ndof + 2);
  running_weights.setConstant(0.1);
  running_weights(2 * ndof) = 1.0;      // control cost
  running_weights(2 * ndof + 1) = 1.0;  // control cost

  Eigen::VectorXd terminal_weights(2 * ndof + 2);
  terminal_weights.head(ndof).setConstant(1e2);       // position weights
  terminal_weights.segment(ndof, ndof).setConstant(1e1); // velocity weights
  terminal_weights(2 * ndof) = 1.0;
  terminal_weights(2 * ndof + 1) = 1.0;

  // Controller models (NO disturbance for nominal case)
  auto model_run  = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_run->set_cost_weights(running_weights);
  model_run->set_u_lb(umin);
  model_run->set_u_ub(umax);

  auto model_term = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_term->set_cost_weights(terminal_weights);
  model_term->set_u_lb(umin);
  model_term->set_u_ub(umax);
  

  auto running_model  = std::make_shared<ActionModelNumDiff>(model_run,  false);
  auto terminal_model = std::make_shared<ActionModelNumDiff>(model_term, false);

  // Plant model for rollout (same as controller for nominal case)
  auto model_sim = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_sim->set_cost_weights(running_weights);
  // NO disturbance for nominal simulation
  model_sim->set_disturbance_scale(0.0);

  // Warm start
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run);
  auto problem = std::make_shared<ShootingProblem>(x0, running_models, model_term);

  // Create output file for comprehensive logging
  std::ofstream results_file("../results_scripts/nominal_results.csv");

  // Headers
  results_file << "time,q1,q2,q1_dot,q2_dot,position_error_norm,velocity_error_norm,u1,control_effort,total_cost,running_cost,terminal_cost,iterations,solve_time_ms,cost_reduction" << std::endl;

  std::cout << "\nStarting nominal simulation..." << std::endl;

  Timer total_timer;
  Eigen::VectorXd x_current = x0;
  double total_cost_accumulated = 0.0;

  for (std::size_t k = 0; k < T; ++k) {
    double t = k * dt;
    
    // Solve receding-horizon OCP
    SolverFDDP solver(problem);
    if (CALLBACKS) {
      solver.setCallbacks({std::make_shared<CallbackVerbose>()});
    }
    
    Timer solve_timer;
    double cost_before = solver.get_cost();
    solver.solve(xs, us, 1);  // Single iteration for real-time performance
    double solve_time = solve_timer.get_duration();
    double cost_after = solver.get_cost();
    double cost_reduction = cost_before - cost_after;
    
    xs = solver.get_xs();
    us = solver.get_us();
    
    // Calculate costs
    auto data_cost = model_run->createData();
    model_run->calc(data_cost, x_current, us[0]);
    double running_cost = data_cost->cost;
    
    auto data_term = model_term->createData();
    model_term->calc(data_term, x_current, Eigen::VectorXd::Zero(1));
    double terminal_cost = data_term->cost;
    
    double total_cost = running_cost + terminal_cost;
    total_cost_accumulated += running_cost;

    // Apply control and integrate system
    auto data_sim = model_sim->createData();
    model_sim->calc(data_sim, x_current, us[0]);
    Eigen::VectorXd x_next = data_sim->xnext;

    // Calculate error metrics
    Eigen::VectorXd position_error = x_current.head(ndof) - x_target.head(ndof);
    Eigen::VectorXd velocity_error = x_current.tail(ndof) - x_target.tail(ndof);
    double pos_error_norm = position_error.norm();
    double vel_error_norm = velocity_error.norm();
    double control_effort = us[0].norm();

    // Log all data in single file
    results_file << std::fixed << std::setprecision(6) 
                 << t << "," << x_current(0) << "," << x_current(1) 
                 << "," << x_current(2) << "," << x_current(3)
                 << "," << pos_error_norm << "," << vel_error_norm
                 << "," << us[0](0) << "," << control_effort
                 << "," << total_cost << "," << running_cost << "," << terminal_cost
                 << "," << solver.get_iter() << "," << solve_time 
                 << "," << cost_reduction << std::endl;

    // Progress output
    if (k % (T/10) == 0) {
      std::cout << "Progress: " << std::fixed << std::setprecision(1) 
                << (100.0 * k / T) << "% (t=" << t << "s)" 
                << " | State error: " << pos_error_norm 
                << " | Control: " << us[0](0) << std::endl;
    }

    // Shift trajectories for warm-start
    std::rotate(xs.begin(), xs.begin()+1, xs.end());
    xs.back() = xs.back();
    xs.front() = x_next;

    std::rotate(us.begin(), us.begin()+1, us.end());
    us.back().setZero();

    problem->set_x0(x_next);
    x_current = x_next;
  }

  double total_time = total_timer.get_duration();

  // Close file
  results_file.close();

  // Final statistics
  std::cout << "\n=== SIMULATION COMPLETED ===" << std::endl;
  std::cout << "Total simulation time: " << total_time << " ms" << std::endl;
  std::cout << "Average solve time per iteration: " << total_time / T << " ms" << std::endl;
  std::cout << "Final state: [" << x_current.transpose() << "]" << std::endl;
  std::cout << "Final position error: " << (x_current.head(ndof) - x_target.head(ndof)).norm() << std::endl;
  std::cout << "Final velocity error: " << (x_current.tail(ndof) - x_target.tail(ndof)).norm() << std::endl;
  std::cout << "Total accumulated cost: " << total_cost_accumulated << std::endl;

  std::cout << "\nResults saved to:" << std::endl;
  std::cout << "  - results_scripts/nominal_results.csv" << std::endl;

  return 0;
}