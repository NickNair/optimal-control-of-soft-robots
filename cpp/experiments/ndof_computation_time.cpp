#include "softrobot/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/box-fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <fstream>
#include <vector>
#include <chrono>
#include <iomanip>
#include <sstream>

using namespace crocoddyl;

// Structure to store results for each NDOF case
struct NDOFResult {
    int ndof;
    Eigen::VectorXd equilibrium_position;
    double avg_solve_time_ms;
    double total_simulation_time_ms;
    int total_nmpc_iterations;
    double avg_cost;
    double final_state_norm;
    std::vector<double> solve_times;
    std::vector<double> costs;
    bool converged;
};

// Function to read equilibrium positions from CSV file
std::map<int, Eigen::VectorXd> read_equilibrium_positions(const std::string& filename) {
    std::map<int, Eigen::VectorXd> equilibria;
    std::ifstream file(filename);
    
    if (!file.is_open()) {
        std::cerr << "Warning: Could not open " << filename << ". Using default initial conditions.\n";
        return equilibria;
    }
    
    std::string line;
    std::getline(file, line); // Skip header
    
    while (std::getline(file, line)) {
        std::stringstream ss(line);
        std::string item;
        
        // Read ndof
        std::getline(ss, item, ',');
        int ndof = std::stoi(item);
        
        // Read equilibrium positions
        Eigen::VectorXd q_eq(ndof);
        for (int i = 0; i < ndof; ++i) {
            std::getline(ss, item, ',');
            q_eq(i) = std::stod(item);
        }
        
        equilibria[ndof] = q_eq;
        std::cout << "Loaded equilibrium for NDOF=" << ndof << ": [" << q_eq.transpose() << "]\n";
    }
    
    file.close();
    return equilibria;
}

// Function to create basis matrix for different NDOF values (polynomial for 2-4, Legendre for 5)
std::function<Eigen::Matrix<double, 6, Eigen::Dynamic>(double)> create_B_function(int ndof) {
    return [ndof](double x) -> Eigen::Matrix<double, 6, Eigen::Dynamic> {
        Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, ndof);
        B.setZero();
        
        if (ndof == 2) {
            // Polynomial basis [1, X] on row 2 (index 1) for bending about y-axis
            B(1, 0) = 1.0;     // constant
            B(1, 1) = x;       // linear
        } else if (ndof == 3) {
            // Polynomial basis [1, X, X²]
            B(1, 0) = 1.0;           // constant
            B(1, 1) = x;             // linear  
            B(1, 2) = x*x;           // quadratic
        } else if (ndof == 4) {
            // Polynomial basis [1, X, X², X³]
            B(1, 0) = 1.0;                 // constant
            B(1, 1) = x;                   // linear
            B(1, 2) = x*x;                 // quadratic
            B(1, 3) = x*x*x;               // cubic
        } else if (ndof == 5) {
            // Legendre polynomial basis [P0, P1, P2, P3, P4]
            B(1, 0) = 1.0;                                                   // P0
            B(1, 1) = 2*x - 1;                                              // P1  
            B(1, 2) = 6*x*x - 6*x + 1;                                     // P2
            B(1, 3) = 20*x*x*x - 30*x*x + 12*x - 1;                       // P3
            B(1, 4) = 70*x*x*x*x - 140*x*x*x + 90*x*x - 20*x + 1;         // P4
        }
        
        return B;
    };
}

// Function to run NMPC simulation for given NDOF
NDOFResult run_nmpc_simulation(int ndof, const Eigen::VectorXd& x0, int nmpc_steps = 500, int horizon_steps = 50) {
    NDOFResult result;
    result.ndof = ndof;
    result.total_nmpc_iterations = nmpc_steps;
    result.converged = true;
    
    std::cout << "\n=== RUNNING NMPC SIMULATION FOR NDOF = " << ndof << " ===\n";
    std::cout << "Initial state: [" << x0.transpose() << "]\n";
    std::cout << "NMPC steps: " << nmpc_steps << ", Horizon: " << horizon_steps << "\n";
    
    // Problem setup parameters
    constexpr double dt = 0.01;
    constexpr unsigned int MAXITER = 1;  // Single iteration per NMPC step
    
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
    
    // Initial configuration matrix
    Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
    g_init.col(0) << 0.0, 0.0, 1.0, 0.0;
    g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
    params.g_init = g_init;
    
    // Set B matrix function based on NDOF
    params.compute_B = create_B_function(ndof);
    
    // Reference configuration
    params.xi_star << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    
    // Cost weights
    Eigen::VectorXd running_weights(2 * ndof + 2);
    running_weights.setConstant(0.1);
    running_weights(2 * ndof) = 1.0;     // Control effort weight
    running_weights(2 * ndof + 1) = 1.0; // Additional weight
    
    Eigen::VectorXd terminal_weights(2 * ndof + 2);
    terminal_weights.head(ndof).setConstant(1e2);          // Position weights
    terminal_weights.segment(ndof, ndof).setConstant(1e1); // Velocity weights
    terminal_weights(2 * ndof) = 1.0;
    terminal_weights(2 * ndof + 1) = 1.0;
    
    // Create action models
    auto model_run = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_run->set_cost_weights(running_weights);
    
    auto model_term = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_term->set_cost_weights(terminal_weights);
    
    auto running_model = std::make_shared<ActionModelNumDiff>(model_run, false);
    auto terminal_model = std::make_shared<ActionModelNumDiff>(model_term, false);
    
    // Initialize trajectories
    std::vector<Eigen::VectorXd> xs(horizon_steps + 1, x0);
    std::vector<Eigen::VectorXd> us(horizon_steps, Eigen::VectorXd::Zero(1));
    
    // Create shooting problem
    std::vector<std::shared_ptr<ActionModelAbstract>> running_models(horizon_steps, model_run);
    auto problem = std::make_shared<ShootingProblem>(x0, running_models, model_term);
    
    // Storage for results
    result.solve_times.reserve(nmpc_steps);
    result.costs.reserve(nmpc_steps);
    
    // Current state
    Eigen::VectorXd current_state = x0;
    
    // Main NMPC loop
    std::cout << "Starting NMPC loop...\n";
    auto total_start = std::chrono::high_resolution_clock::now();
    
    for (int k = 0; k < nmpc_steps; ++k) {
        // Create solver for this iteration
        SolverFDDP solver(problem);
        
        // Time the solve step
        auto solve_start = std::chrono::high_resolution_clock::now();
        bool success = solver.solve(xs, us, MAXITER, false);
        auto solve_end = std::chrono::high_resolution_clock::now();
        
        // Record solve time
        auto solve_duration = std::chrono::duration_cast<std::chrono::microseconds>(solve_end - solve_start);
        double solve_time_ms = solve_duration.count() / 1000.0;
        result.solve_times.push_back(solve_time_ms);
        
        // Get solution
        xs = solver.get_xs();
        us = solver.get_us();
        
        // Record cost
        double cost = solver.get_cost();
        result.costs.push_back(cost);
        
        // Apply first control and integrate
        auto data = model_run->createData();
        model_run->calc(data, current_state, us[0]);
        Eigen::VectorXd next_state = data->xnext;
        
        // Shift trajectories for warm start
        std::rotate(xs.begin(), xs.begin() + 1, xs.end());
        xs.back() = xs.back();  // Keep last state
        xs.front() = next_state;
        
        std::rotate(us.begin(), us.begin() + 1, us.end());
        us.back().setZero();
        
        // Update problem with new initial state
        current_state = next_state;
        problem->set_x0(next_state);
        
        // Progress reporting
        if ((k + 1) % 100 == 0 || k == 0) {
            std::cout << "NMPC step " << (k + 1) << "/" << nmpc_steps 
                     << " | Solve time: " << std::fixed << std::setprecision(3) << solve_time_ms << " ms"
                     << " | Cost: " << std::scientific << std::setprecision(3) << cost
                     << " | State norm: " << std::fixed << std::setprecision(6) << current_state.norm() << "\n";
        }
        
        // Check for divergence
        if (current_state.norm() > 1e6) {
            std::cout << "Simulation diverged at step " << k << "\n";
            result.converged = false;
            break;
        }
    }
    
    auto total_end = std::chrono::high_resolution_clock::now();
    auto total_duration = std::chrono::duration_cast<std::chrono::microseconds>(total_end - total_start);
    result.total_simulation_time_ms = total_duration.count() / 1000.0;
    
    // Compute statistics
    if (!result.solve_times.empty()) {
        double sum_solve_times = 0;
        double sum_costs = 0;
        
        for (size_t i = 0; i < result.solve_times.size(); ++i) {
            sum_solve_times += result.solve_times[i];
            sum_costs += result.costs[i];
        }
        
        result.avg_solve_time_ms = sum_solve_times / result.solve_times.size();
        result.avg_cost = sum_costs / result.costs.size();
    }
    
    result.final_state_norm = current_state.norm();
    result.equilibrium_position = x0.head(ndof);  // Store initial equilibrium
    
    std::cout << "NMPC simulation completed for NDOF=" << ndof << "\n";
    std::cout << "Average solve time: " << std::fixed << std::setprecision(3) << result.avg_solve_time_ms << " ms\n";
    std::cout << "Total simulation time: " << result.total_simulation_time_ms << " ms\n";
    std::cout << "Final state norm: " << std::scientific << result.final_state_norm << "\n";
    
    return result;
}

int main() {
    std::cout << "=== NDOF vs COMPUTATION TIME ANALYSIS ===\n";
    
    // Configuration
    const std::vector<int> ndof_values = {2, 3, 4, 5};
    const int nmpc_steps = 2000;      // Number of NMPC iterations
    int horizon_steps = 100;     // MPC horizon length
    
    std::cout << "Configuration:\n";
    std::cout << "  NDOF values: ";
    for (int ndof : ndof_values) std::cout << ndof << " ";
    std::cout << "\n  NMPC steps: " << nmpc_steps << "\n";
    std::cout << "  Horizon length: " << horizon_steps << "\n\n";
    
    // Try to load equilibrium positions
    auto equilibria = read_equilibrium_positions(SOFTROBOT_DATA_DIR "/equilibrium_positions.csv");
    
    // Storage for all results
    std::vector<NDOFResult> all_results;
    all_results.reserve(ndof_values.size());
    
    // Run simulations for each NDOF
    for (int ndof : ndof_values) {
        // Determine initial state
        Eigen::VectorXd x0(2 * ndof);
        x0.setZero();
        
        if (equilibria.find(ndof) != equilibria.end()) {
            // Use equilibrium position if available
            x0.head(ndof) = equilibria[ndof];
            std::cout << "Using equilibrium position for NDOF=" << ndof << "\n";
        } else {
            // Use default initial conditions based on NDOF
            std::cout << "Using default initial conditions for NDOF=" << ndof << "\n";
            
            if (ndof == 2) {
                x0 << 8.5879, -11.5744, 0.0, 0.0;
                horizon_steps = 30;
            } else if (ndof == 3) {
                x0 << 12.2706, -33.3922, 22.2155, 0.0, 0.0, 0.0;
                horizon_steps = 60;
            } else if (ndof == 4) {
                x0 << 13.5073, -46.9510, 55.2637, -21.8474, 0.0, 0.0, 0.0, 0.0;
                horizon_steps = 100;
            } else if (ndof == 5) {
                x0 << 2.9930, -5.6655, 3.7205, -1.0830, -0.3112, 0.0, 0.0, 0.0, 0.0, 0.0;
                horizon_steps = 100;
            }
        }
        
        // Run NMPC simulation
        NDOFResult result = run_nmpc_simulation(ndof, x0, nmpc_steps, horizon_steps);
        all_results.push_back(result);
    }
    
    // Save results to CSV files
    std::cout << "\n=== SAVING RESULTS ===\n";
    
    // Summary results
    std::ofstream summary_file(SOFTROBOT_DATA_DIR "/ndof_computation_time_summary.csv");
    summary_file << "ndof,avg_solve_time_ms,total_simulation_time_ms,nmpc_iterations,avg_cost,final_state_norm,converged\n";
    
    for (const auto& result : all_results) {
        summary_file << result.ndof << ","
                    << std::fixed << std::setprecision(6) << result.avg_solve_time_ms << ","
                    << result.total_simulation_time_ms << ","
                    << result.total_nmpc_iterations << ","
                    << std::scientific << result.avg_cost << ","
                    << result.final_state_norm << ","
                    << (result.converged ? "1" : "0") << "\n";
    }
    summary_file.close();
    std::cout << "Saved: ndof_computation_time_summary.csv\n";
    
    // Detailed timing data
    std::ofstream timing_file(SOFTROBOT_DATA_DIR "/ndof_solve_times_detailed.csv");
    timing_file << "ndof,iteration,solve_time_ms,cost\n";
    
    for (const auto& result : all_results) {
        for (size_t i = 0; i < result.solve_times.size(); ++i) {
            timing_file << result.ndof << ","
                       << i << ","
                       << std::fixed << std::setprecision(6) << result.solve_times[i] << ","
                       << std::scientific << result.costs[i] << "\n";
        }
    }
    timing_file.close();
    std::cout << "Saved: ndof_solve_times_detailed.csv\n";
    
    // Print summary table
    std::cout << "\n=== COMPUTATION TIME SUMMARY ===\n";
    std::cout << std::setw(6) << "NDOF" 
              << std::setw(15) << "Avg Solve (ms)"
              << std::setw(15) << "Total (ms)" 
              << std::setw(12) << "Speedup"
              << std::setw(15) << "Final Norm"
              << std::setw(10) << "Success" << "\n";
    std::cout << std::string(80, '-') << "\n";
    
    double baseline_time = all_results.empty() ? 1.0 : all_results[0].avg_solve_time_ms;
    
    for (const auto& result : all_results) {
        double speedup = baseline_time / result.avg_solve_time_ms;
        
        std::cout << std::setw(6) << result.ndof
                  << std::setw(15) << std::fixed << std::setprecision(3) << result.avg_solve_time_ms
                  << std::setw(15) << std::fixed << std::setprecision(1) << result.total_simulation_time_ms
                  << std::setw(12) << std::fixed << std::setprecision(2) << speedup << "x"
                  << std::setw(15) << std::scientific << std::setprecision(2) << result.final_state_norm
                  << std::setw(10) << (result.converged ? "YES" : "NO") << "\n";
    }
    
    std::cout << "\n=== ANALYSIS COMPLETED ===\n";
    std::cout << "Results saved in:\n";
    std::cout << "  - ndof_computation_time_summary.csv\n";
    std::cout << "  - ndof_solve_times_detailed.csv\n";
    std::cout << "========================\n";
    
    return 0;
}