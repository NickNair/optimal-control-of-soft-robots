#include "softrobot/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/box-fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <sstream>

using namespace crocoddyl;

struct DisturbanceCase {
  int gauss_point;
  Eigen::Matrix<double,6,1> wrench;
  double start_time;
  double end_time;
  std::string description;
};

int main(int argc, char** argv) {
  constexpr bool CALLBACKS = false;
  constexpr unsigned int MAXITER = 1000;
  constexpr double dt = 0.01;
  constexpr int ndof = 2;

  constexpr std::size_t N = (int)(1/dt);        // Horizon length (1 second)
  constexpr std::size_t T = (int)(20/dt);       // Total simulation time (20 seconds)

  std::cout << "=== DISTURBANCE REJECTION STUDY ===" << std::endl;
  std::cout << "Testing multiple disturbance cases..." << std::endl;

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

  // Initial state
  Eigen::VectorXd x0(2*ndof);
  x0 << 8.5879, -11.5744, 0.0, 0.0;

  // Target state
  Eigen::VectorXd x_target(2*ndof);
  x_target.setZero();

  // Cost weights
  Eigen::VectorXd running_weights(2 * ndof + 2);
  running_weights.setConstant(0.1);
  running_weights(2 * ndof) = 1.0;
  running_weights(2 * ndof + 1) = 1.0;

  Eigen::VectorXd terminal_weights(2 * ndof + 2);
  terminal_weights.head(ndof).setConstant(1e2);
  terminal_weights.segment(ndof, ndof).setConstant(1e1);
  terminal_weights(2 * ndof) = 1.0;
  terminal_weights(2 * ndof + 1) = 1.0;

  // === DEFINE DISTURBANCE TEST CASES ===
  std::vector<DisturbanceCase> test_cases;
  
  // Case 1: Small force at tip (GP 9)
  DisturbanceCase case1;
  case1.gauss_point = 11;
  case1.wrench.setZero();
  case1.wrench(3) = 3.0;  // Fy = 3N
  case1.start_time = 5.0;
  case1.end_time = 5.5;
  case1.description = "Small_Force_Tip";
  test_cases.push_back(case1);

  // Case 2: Medium force at tip
  DisturbanceCase case2;
  case2.gauss_point = 11;
  case2.wrench.setZero();
  case2.wrench(3) = 8.0;  // Fy = 8N
  case2.start_time = 5.0;
  case2.end_time = 5.5;
  case2.description = "Medium_Force_Tip";
  test_cases.push_back(case2);

  // Case 3: Large force at tip
  DisturbanceCase case3;
  case3.gauss_point = 11;
  case3.wrench.setZero();
  case3.wrench(3) = 15.0;  // Fy = 15N
  case3.start_time = 5.0;
  case3.end_time = 5.5;
  case3.description = "Large_Force_Tip";
  test_cases.push_back(case3);

  // Case 4: Medium force at middle (GP 5)
  DisturbanceCase case4;
  case4.gauss_point = 5;
  case4.wrench.setZero();
  case4.wrench(3) = 8.0;  // Fy = 8N
  case4.start_time = 5.0;
  case4.end_time = 5.5;
  case4.description = "Medium_Force_Middle";
  test_cases.push_back(case4);

  // Case 5: Medium force at base (GP 1)
  DisturbanceCase case5;
  case5.gauss_point = 1;
  case5.wrench.setZero();
  case5.wrench(3) = 8.0;  // Fy = 8N
  case5.start_time = 5.0;
  case5.end_time = 5.5;
  case5.description = "Medium_Force_Base";
  test_cases.push_back(case5);

  // Case 6: Moment at tip
  DisturbanceCase case6;
  case6.gauss_point = 11;
  case6.wrench.setZero();
  case6.wrench(1) = 5.0;  // Mz = 5 Nm
  case6.start_time = 5.0;
  case6.end_time = 5.5;
  case6.description = "Moment_Tip";
  test_cases.push_back(case6);

  // Case 7: Combined force and moment at tip
  DisturbanceCase case7;
  case7.gauss_point = 11;
  case7.wrench.setZero();
  case7.wrench(3) = 6.0;  // Fy = 6N
  case7.wrench(1) = 3.0;  // Mz = 3 Nm
  case7.start_time = 5.0;
  case7.end_time = 5.5;
  case7.description = "Combined_Force_Moment_Tip";
  test_cases.push_back(case7);

  // Case 8: Longer duration disturbance
  DisturbanceCase case8;
  case8.gauss_point = 11;
  case8.wrench.setZero();
  case8.wrench(3) = 10.0;  // Fy = 10N
  case8.start_time = 5.0;
  case8.end_time = 6.0;   // 1 second duration
  case8.description = "Long_Duration_Force";
  test_cases.push_back(case8);

  // Case 9: Multiple pulses
  DisturbanceCase case9;
  case9.gauss_point = 11;
  case9.wrench.setZero();
  case9.wrench(3) = 12.0;  // Fy = 12N
  case9.start_time = 4.0;
  case9.end_time = 4.2;    // Will add second pulse in simulation loop
  case9.description = "Multiple_Pulses";
  test_cases.push_back(case9);

  // Case 10: Late disturbance (after settling)
  DisturbanceCase case10;
  case10.gauss_point = 6;
  case10.wrench.setZero();
  case10.wrench(3) = 8.0;  // Fy = 8N
  case10.start_time = 12.0;
  case10.end_time = 12.5;
  case10.description = "Late_Disturbance";
  test_cases.push_back(case10);

  std::cout << "Defined " << test_cases.size() << " test cases" << std::endl;

  // === RUN SIMULATIONS FOR EACH CASE ===
  for (size_t case_idx = 0; case_idx < test_cases.size(); ++case_idx) {
    const auto& test_case = test_cases[case_idx];
    
    std::cout << "\n--- Running Case " << (case_idx + 1) << ": " 
              << test_case.description << " ---" << std::endl;
    std::cout << "GP: " << test_case.gauss_point 
              << ", Wrench: [" << test_case.wrench.transpose() << "]" << std::endl;
    std::cout << "Disturbance time: " << test_case.start_time 
              << " - " << test_case.end_time << " s" << std::endl;

    // Controller models (NO disturbance)
    auto model_run  = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_run->set_cost_weights(running_weights);
    auto model_term = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_term->set_cost_weights(terminal_weights);

    auto running_model  = std::make_shared<ActionModelNumDiff>(model_run,  false);
    auto terminal_model = std::make_shared<ActionModelNumDiff>(model_term, false);

    // Plant model (WILL experience disturbance)
    auto model_sim = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_sim->set_cost_weights(running_weights);
    model_sim->set_disturbance_gauss_point(test_case.gauss_point);
    model_sim->set_disturbance_wrench(test_case.wrench);
    model_sim->set_disturbance_scale(0.0);  // Start with no disturbance

    // Initialize trajectories
    std::vector<Eigen::VectorXd> xs(N + 1, x0);
    std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

    std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run);
    auto problem = std::make_shared<ShootingProblem>(x0, running_models, model_term);

    // Create output file for this case
    std::string filename = std::string(SOFTROBOT_DATA_DIR) + "/disturbance_case_" + 
                          std::to_string(case_idx + 1) + "_" + test_case.description + ".csv";
    std::ofstream results_file(filename);
    
    results_file << "time,q1,q2,q1_dot,q2_dot,position_error_norm,velocity_error_norm,"
                 << "u1,control_effort,total_cost,running_cost,terminal_cost,"
                 << "disturbance_active,max_disturbance_magnitude" << std::endl;

    Timer simulation_timer;
    Eigen::VectorXd x_current = x0;
    double total_cost_accumulated = 0.0;
    double max_error = 0.0;
    double recovery_time = -1;

    // Main simulation loop
    for (std::size_t k = 0; k < T; ++k) {
      double t = k * dt;
      
      // Disturbance scheduling
      bool disturbance_active = false;
      
      if (test_case.description == "Multiple_Pulses") {
        // Special case: two pulses
        disturbance_active = (t >= test_case.start_time && t < test_case.end_time) ||
                            (t >= 8.0 && t < 8.2);  // Second pulse
      } else {
        disturbance_active = (t >= test_case.start_time && t < test_case.end_time);
      }
      
      model_sim->set_disturbance_scale(disturbance_active ? 1.0 : 0.0);

      // Solve receding-horizon OCP
      SolverBoxFDDP solver(problem);
      if (CALLBACKS) {
        solver.setCallbacks({std::make_shared<CallbackVerbose>()});
      }
      
      Timer solve_timer;
      solver.solve(xs, us, 1);
      double solve_time = solve_timer.get_duration();
      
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

      // Track maximum error during/after disturbance
      if (t >= test_case.start_time) {
        max_error = std::max(max_error, pos_error_norm);
      }

      // Check recovery (error back to 10% of max)
      if (recovery_time < 0 && t > test_case.end_time + 1.0 && pos_error_norm < 0.1 * max_error) {
        recovery_time = t;
      }

      double disturbance_magnitude = disturbance_active ? test_case.wrench.norm() : 0.0;

      // Log data
      results_file << std::fixed << std::setprecision(6) 
                   << t << "," << x_current(0) << "," << x_current(1) 
                   << "," << x_current(2) << "," << x_current(3)
                   << "," << pos_error_norm << "," << vel_error_norm
                   << "," << us[0](0) << "," << control_effort
                   << "," << total_cost << "," << running_cost << "," << terminal_cost
                   << "," << (disturbance_active ? 1 : 0) << "," << disturbance_magnitude
                   << std::endl;

      // Progress output (less frequent for batch runs)
      if (k % (T/4) == 0) {
        std::cout << "  t=" << std::fixed << std::setprecision(1) << t 
                  << "s | Error: " << std::setprecision(4) << pos_error_norm 
                  << " | Control: " << us[0](0) 
                  << " | Disturb: " << (disturbance_active ? "ON" : "OFF") << std::endl;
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

    double simulation_time = simulation_timer.get_duration();
    results_file.close();

    // Case summary
    std::cout << "  Final error: " << (x_current.head(ndof) - x_target.head(ndof)).norm() << std::endl;
    std::cout << "  Max error during disturbance: " << max_error << std::endl;
    std::cout << "  Recovery time: " << (recovery_time > 0 ? std::to_string(recovery_time) : "Not recovered") 
              << " s" << std::endl;
    std::cout << "  Simulation time: " << simulation_time << " ms" << std::endl;
    std::cout << "  Results saved to: " << filename << std::endl;
  }

  // Create summary file with all test case info
  std::ofstream summary_file(SOFTROBOT_NOTES_DIR "/disturbance_test_summary.txt");
  summary_file << "DISTURBANCE REJECTION TEST CASES SUMMARY\n";
  summary_file << "========================================\n\n";
  
  for (size_t i = 0; i < test_cases.size(); ++i) {
    const auto& tc = test_cases[i];
    summary_file << "Case " << (i+1) << ": " << tc.description << "\n";
    summary_file << "  Gauss Point: " << tc.gauss_point << "\n";
    summary_file << "  Wrench: [" << tc.wrench.transpose() << "]\n";
    summary_file << "  Time: " << tc.start_time << " - " << tc.end_time << " s\n";
    summary_file << "  File: disturbance_case_" << (i+1) << "_" << tc.description << ".csv\n\n";
  }
  
  summary_file << "Total test cases: " << test_cases.size() << "\n";
  summary_file << "Simulation parameters:\n";
  summary_file << "  Timestep: " << dt << " s\n";
  summary_file << "  Total time: " << T*dt << " s\n";
  summary_file << "  Horizon: " << N*dt << " s\n";
  summary_file.close();

  std::cout << "\n=== ALL DISTURBANCE CASES COMPLETED ===" << std::endl;
  std::cout << "Results saved to data/disturbance_case_*.csv" << std::endl;
  std::cout << "Summary saved to results/notes/disturbance_test_summary.txt" << std::endl;

  return 0;
}