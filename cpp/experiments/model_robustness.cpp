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
#include <map>

using namespace crocoddyl;

struct RobustnessCase {
  int case_id;
  std::string case_name;
  std::string description;
  std::string param_type;
  double error_level;
  SoftLinkParams<double> plant_params;  // Actual plant parameters (with mismatch)
  std::string param_description;
};

// Function to modify parameters based on variation type and error level
SoftLinkParams<double> createModifiedParams(const SoftLinkParams<double>& base_params, 
                                           const std::string& param_type, 
                                           double error_level) {
  SoftLinkParams<double> modified_params = base_params;
  
  if (param_type == "mass_increase") {
    modified_params.mass_density = base_params.mass_density * (1.0 + error_level);
  } else if (param_type == "mass_decrease") {
    modified_params.mass_density = base_params.mass_density * (1.0 - error_level);
  } else if (param_type == "stiffness_increase") {
    modified_params.stiffness = base_params.stiffness * (1.0 + error_level);
  } else if (param_type == "stiffness_decrease") {
    modified_params.stiffness = base_params.stiffness * (1.0 - error_level);
  }
  // For nominal case, no changes needed
  
  return modified_params;
}

std::vector<RobustnessCase> loadEquilibriumData(const std::string& csv_filename) {
  std::vector<RobustnessCase> cases;
  std::ifstream file(csv_filename);
  
  if (!file.is_open()) {
    throw std::runtime_error("Could not open equilibrium data file: " + csv_filename);
  }
  
  std::string line;
  // Skip header line
  std::getline(file, line);
  
  while (std::getline(file, line)) {
    std::stringstream ss(line);
    std::string cell;
    RobustnessCase case_data;
    
    // Parse CSV: case_id,case_name,description,q1_eq,q2_eq,param_type,error_level
    std::getline(ss, cell, ',');
    case_data.case_id = std::stoi(cell);
    
    std::getline(ss, case_data.case_name, ',');
    std::getline(ss, case_data.description, ',');
    
    // Skip equilibrium position columns (we don't need them anymore)
    std::getline(ss, cell, ',');  // q1_eq (skip)
    std::getline(ss, cell, ',');  // q2_eq (skip)
    
    std::getline(ss, case_data.param_type, ',');
    
    std::getline(ss, cell, ',');
    case_data.error_level = std::stod(cell);
    
    // Create parameter description
    if (case_data.param_type == "nominal") {
      case_data.param_description = "Nominal";
    } else {
      case_data.param_description = case_data.description;
    }
    
    cases.push_back(case_data);
  }
  
  file.close();
  return cases;
}

int main(int argc, char** argv) {
  constexpr bool CALLBACKS = false;
  constexpr unsigned int MAXITER = 1000;
  constexpr double dt = 0.01;
  constexpr int ndof = 2;

  constexpr std::size_t N = (int)(1/dt);        // Horizon length (1 second)
  constexpr std::size_t T = (int)(20/dt);       // Total simulation time (15 seconds)

  std::cout << "=== MODEL ROBUSTNESS TESTING ===" << std::endl;

  // Define base soft link parameters (nominal controller design)
  SoftLinkParams<double> base_params;
  base_params.ndof = ndof;
  base_params.np = 10;
  base_params.nu = 1;
  base_params.dt = dt;
  base_params.mass_density = 1e3;
  base_params.radius = 0.03;
  base_params.stiffness = 1e6;
  base_params.damping = 1e4;

  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
  g_init.col(0) << 0.0, 0.0, 1.0, 0.0;
  g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
  base_params.g_init = g_init;

  base_params.compute_B = [](double x) {
    Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 2);
    B.setZero();
    B(1, 0) = 1;
    B(1, 1) = x;
    return B;
  };

  base_params.xi_star << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;

  std::cout << "Base parameters:" << std::endl;
  std::cout << "  Mass density: " << base_params.mass_density << " kg/m³" << std::endl;
  std::cout << "  Stiffness: " << base_params.stiffness << " Pa" << std::endl;
  std::cout << "  Damping: " << base_params.damping << " Pa·s" << std::endl;

  // Load equilibrium positions
  std::cout << "\nLoading equilibrium positions..." << std::endl;
  std::vector<RobustnessCase> test_cases;
  
  try {
    test_cases = loadEquilibriumData(SOFTROBOT_DATA_DIR "/equilibrium_positions.csv");
    std::cout << "Loaded " << test_cases.size() << " test cases" << std::endl;
  } catch (const std::exception& e) {
    std::cout << "Error: " << e.what() << std::endl;
    std::cout << "Please run calculate_equilibrium_positions.m first!" << std::endl;
    return 1;
  }

  // Create modified plant parameters for each case
  for (auto& test_case : test_cases) {
    test_case.plant_params = createModifiedParams(base_params, test_case.param_type, test_case.error_level);
  }

  // Cost weights (same for all cases)
  Eigen::VectorXd running_weights(2 * ndof + 2);
  running_weights.setConstant(0.1);
  running_weights(2 * ndof) = 1.0;
  running_weights(2 * ndof + 1) = 1.0;

  Eigen::VectorXd terminal_weights(2 * ndof + 2);
  terminal_weights.head(ndof).setConstant(1e2);
  terminal_weights.segment(ndof, ndof).setConstant(1e1);
  terminal_weights(2 * ndof) = 1.0;
  terminal_weights(2 * ndof + 1) = 1.0;

  std::cout << "\nStarting robustness testing..." << std::endl;

  // === RUN SIMULATIONS FOR EACH CASE ===
  for (size_t case_idx = 0; case_idx < test_cases.size(); ++case_idx) {
    const auto& test_case = test_cases[case_idx];
    
    std::cout << "\n--- Case " << (case_idx + 1) << "/" << test_cases.size() 
              << ": " << test_case.param_description << " ---" << std::endl;

    // Controller uses NOMINAL parameters (base_params)
    auto model_run  = std::make_shared<ActionModelSoftLinkTpl<double>>(base_params);
    model_run->set_cost_weights(running_weights);
    auto model_term = std::make_shared<ActionModelSoftLinkTpl<double>>(base_params);
    model_term->set_cost_weights(terminal_weights);

    auto running_model  = std::make_shared<ActionModelNumDiff>(model_run,  false);
    auto terminal_model = std::make_shared<ActionModelNumDiff>(model_term, false);

    // Plant uses MODIFIED parameters (with model mismatch)
    auto model_sim = std::make_shared<ActionModelSoftLinkTpl<double>>(test_case.plant_params);
    model_sim->set_cost_weights(running_weights);
    model_sim->set_disturbance_scale(0.0);  // No external disturbances for robustness test

    // Initial state: start from nominal equilibrium
    Eigen::VectorXd x0(2*ndof);
    x0 << 8.5879, -11.5744, 0.0, 0.0;  // Same as nominal case

    // Target: regulate to origin (zero state)
    Eigen::VectorXd x_target(2*ndof);
    x_target.setZero();

    std::cout << "  Initial state: [" << x0.transpose() << "]" << std::endl;
    std::cout << "  Target: regulate to origin [0, 0, 0, 0]" << std::endl;
    std::cout << "  Parameter mismatch: " << test_case.error_level * 100 << "%" << std::endl;

    // Initialize trajectories
    std::vector<Eigen::VectorXd> xs(N + 1, x0);
    std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

    std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run);
    auto problem = std::make_shared<ShootingProblem>(x0, running_models, model_term);

    // Create output file for this case
    std::string filename = std::string(SOFTROBOT_DATA_DIR) + "/robustness_case_" + 
                          std::to_string(case_idx + 1) + "_" + test_case.case_name + ".csv";
    std::ofstream results_file(filename);
    
    results_file << "time,q1,q2,q1_dot,q2_dot,position_error_norm,velocity_error_norm,"
                 << "u1,control_effort,total_cost,running_cost,terminal_cost,"
                 << "parameter_mismatch_percent" << std::endl;

    Timer simulation_timer;
    Eigen::VectorXd x_current = x0;
    double total_cost_accumulated = 0.0;
    double max_position_error = 0.0;
    double final_position_error = 0.0;

    // Main simulation loop
    for (std::size_t k = 0; k < T; ++k) {
      double t = k * dt;
      
      // Solve receding-horizon OCP (controller thinks it's controlling nominal plant)
      SolverBoxFDDP solver(problem);
      if (CALLBACKS) {
        solver.setCallbacks({std::make_shared<CallbackVerbose>()});
      }
      
      Timer solve_timer;
      solver.solve(xs, us, 1);
      double solve_time = solve_timer.get_duration();
      
      xs = solver.get_xs();
      us = solver.get_us();
      
      // Calculate costs (using controller's model)
      auto data_cost = model_run->createData();
      model_run->calc(data_cost, x_current, us[0]);
      double running_cost = data_cost->cost;
      
      auto data_term = model_term->createData();
      model_term->calc(data_term, x_current, Eigen::VectorXd::Zero(1));
      double terminal_cost = data_term->cost;
      
      double total_cost = running_cost + terminal_cost;
      total_cost_accumulated += running_cost;

      // Apply control to ACTUAL plant (with parameter mismatch)
      auto data_sim = model_sim->createData();
      model_sim->calc(data_sim, x_current, us[0]);
      Eigen::VectorXd x_next = data_sim->xnext;

      // Calculate error metrics (regulation to zero)
      Eigen::VectorXd position_error = x_current.head(ndof) - x_target.head(ndof);
      Eigen::VectorXd velocity_error = x_current.tail(ndof) - x_target.tail(ndof);
      
      double pos_error_norm = position_error.norm();
      double vel_error_norm = velocity_error.norm();
      double control_effort = us[0].norm();

      // Track maximum error
      max_position_error = std::max(max_position_error, pos_error_norm);
      if (k == T - 1) {
        final_position_error = pos_error_norm;
      }

      // Log data
      results_file << std::fixed << std::setprecision(6) 
                   << t << "," << x_current(0) << "," << x_current(1) 
                   << "," << x_current(2) << "," << x_current(3)
                   << "," << pos_error_norm << "," << vel_error_norm
                   << "," << us[0](0) << "," << control_effort
                   << "," << total_cost << "," << running_cost << "," << terminal_cost
                   << "," << test_case.error_level * 100
                   << std::endl;

      // Progress output (less frequent for batch runs)
      if (k % (T/5) == 0) {
        std::cout << "    t=" << std::fixed << std::setprecision(1) << t 
                  << "s | Pos error: " << std::setprecision(4) << pos_error_norm 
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

    double simulation_time = simulation_timer.get_duration();
    results_file.close();

    // Case summary
    std::cout << "  Final position error: " << final_position_error << std::endl;
    std::cout << "  Max position error: " << max_position_error << std::endl;
    std::cout << "  Final control: " << us[0](0) << std::endl;
    std::cout << "  Simulation time: " << simulation_time << " ms" << std::endl;
    std::cout << "  Results saved to: " << filename << std::endl;
  }

  // Create summary file
  std::ofstream summary_file(SOFTROBOT_NOTES_DIR "/robustness_test_summary.txt");
  summary_file << "MODEL ROBUSTNESS TEST CASES SUMMARY\n";
  summary_file << "===================================\n\n";
  summary_file << "Controller uses NOMINAL parameters:\n";
  summary_file << "  Mass density: " << base_params.mass_density << " kg/m³\n";
  summary_file << "  Stiffness: " << base_params.stiffness << " Pa\n";
  summary_file << "  Damping: " << base_params.damping << " Pa·s\n\n";
  
  for (size_t i = 0; i < test_cases.size(); ++i) {
    const auto& tc = test_cases[i];
    summary_file << "Case " << (i+1) << ": " << tc.param_description << "\n";
    summary_file << "  Parameter type: " << tc.param_type << "\n";
    summary_file << "  Error level: " << (tc.error_level * 100) << "%\n";
    
    if (tc.param_type != "nominal") {
      summary_file << "  Plant parameters:\n";
      if (tc.param_type.find("mass") != std::string::npos) {
        summary_file << "    Mass density: " << tc.plant_params.mass_density << " kg/m³\n";
      } else if (tc.param_type.find("stiffness") != std::string::npos) {
        summary_file << "    Stiffness: " << tc.plant_params.stiffness << " Pa\n";
      }
    }
    summary_file << "  File: robustness_case_" << (i+1) << "_" << tc.case_name << ".csv\n\n";
  }
  
  summary_file << "Total test cases: " << test_cases.size() << "\n";
  summary_file << "Simulation parameters:\n";
  summary_file << "  Timestep: " << dt << " s\n";
  summary_file << "  Total time: " << T*dt << " s\n";
  summary_file << "  Horizon: " << N*dt << " s\n";
  summary_file.close();

  std::cout << "\n=== MODEL ROBUSTNESS TESTING COMPLETED ===" << std::endl;
  std::cout << "Tested " << test_cases.size() << " parameter variations" << std::endl;
  std::cout << "Results saved to data/robustness_case_*.csv" << std::endl;
  std::cout << "Summary saved to results/notes/robustness_test_summary.txt" << std::endl;

  return 0;
}