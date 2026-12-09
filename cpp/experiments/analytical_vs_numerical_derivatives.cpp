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

using namespace crocoddyl;

// Structure to store comparison results
struct DerivativeComparisonResult {
    std::string method_name;
    bool uses_numerical_diff;
    double avg_solve_time_ms;
    double total_simulation_time_ms;
    int total_nmpc_iterations;
    double avg_cost;
    double final_state_norm;
    std::vector<double> solve_times;
    std::vector<double> costs;
    bool converged;
};

// Function to run NMPC simulation with specified derivative method
DerivativeComparisonResult run_nmpc_with_derivatives(const std::string& method_name, 
                                                   bool use_numerical_diff,
                                                   const Eigen::VectorXd& x0, 
                                                   int nmpc_steps = 1000, 
                                                   int horizon_steps = 50) {
    
    DerivativeComparisonResult result;
    result.method_name = method_name;
    result.uses_numerical_diff = use_numerical_diff;
    result.total_nmpc_iterations = nmpc_steps;
    result.converged = true;
    
    std::cout << "\n=== RUNNING NMPC WITH " << method_name << " ===\n";
    std::cout << "Using numerical derivatives: " << (use_numerical_diff ? "YES" : "NO") << "\n";
    std::cout << "Initial state: [" << x0.transpose() << "]\n";
    std::cout << "NMPC steps: " << nmpc_steps << ", Horizon: " << horizon_steps << "\n";
    
    // Problem setup parameters (nominal case - NDOF=2)
    constexpr double dt = 0.01;
    constexpr int ndof = 2;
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
    
    // Standard polynomial basis for NDOF=2: [1, X]
    params.compute_B = [](double x) -> Eigen::Matrix<double, 6, Eigen::Dynamic> {
        Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 2);
        B.setZero();
        B(1, 0) = 1.0;  // constant
        B(1, 1) = x;    // linear
        return B;
    };
    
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
    auto model_run_base = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_run_base->set_cost_weights(running_weights);
    
    auto model_term_base = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
    model_term_base->set_cost_weights(terminal_weights);
    
    // Choose derivative method
    std::shared_ptr<ActionModelAbstract> running_model;
    std::shared_ptr<ActionModelAbstract> terminal_model;
    
    if (use_numerical_diff) {
        // Use numerical derivatives
        running_model = std::make_shared<ActionModelNumDiff>(model_run_base, false);
        terminal_model = std::make_shared<ActionModelNumDiff>(model_term_base, false);
        std::cout << "Using ActionModelNumDiff for derivatives\n";
    } else {
        // Use analytical derivatives directly
        running_model = model_run_base;
        terminal_model = model_term_base;
        std::cout << "Using analytical derivatives\n";
    }
    
    // Initialize trajectories
    std::vector<Eigen::VectorXd> xs(horizon_steps + 1, x0);
    std::vector<Eigen::VectorXd> us(horizon_steps, Eigen::VectorXd::Zero(1));
    
    // Create shooting problem
    std::vector<std::shared_ptr<ActionModelAbstract>> running_models(horizon_steps, running_model);
    auto problem = std::make_shared<ShootingProblem>(x0, running_models, terminal_model);
    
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
        SolverBoxFDDP solver(problem);
        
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
        
        // Apply first control and integrate using base model (not wrapped)
        auto data = model_run_base->createData();
        model_run_base->calc(data, current_state, us[0]);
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
        if ((k + 1) % 200 == 0 || k == 0) {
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
    
    std::cout << "NMPC simulation completed for " << method_name << "\n";
    std::cout << "Average solve time: " << std::fixed << std::setprecision(3) << result.avg_solve_time_ms << " ms\n";
    std::cout << "Total simulation time: " << result.total_simulation_time_ms << " ms\n";
    std::cout << "Final state norm: " << std::scientific << result.final_state_norm << "\n";
    
    return result;
}

int main() {
    std::cout << "=== ANALYTICAL vs NUMERICAL DERIVATIVES COMPARISON ===\n";
    
    // Configuration
    const int nmpc_steps = 1500;      // Number of NMPC iterations
    const int horizon_steps = 50;     // MPC horizon length
    
    std::cout << "Configuration:\n";
    std::cout << "  NMPC steps: " << nmpc_steps << "\n";
    std::cout << "  Horizon length: " << horizon_steps << "\n";
    std::cout << "  Problem: 2-DOF soft robot (nominal case)\n\n";
    
    // Initial state (equilibrium position for NDOF=2)
    Eigen::VectorXd x0(4);
    x0 << 8.5879, -11.5744, 0.0, 0.0;  // Known 2-DOF equilibrium
    
    std::cout << "Initial state: [" << x0.transpose() << "]\n";
    
    // Storage for all results
    std::vector<DerivativeComparisonResult> all_results;
    
    // Run comparison: Analytical vs Numerical derivatives
    
    // 1. Analytical derivatives
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "TESTING ANALYTICAL DERIVATIVES\n";
    std::cout << std::string(60, '=') << "\n";
    
    DerivativeComparisonResult analytical_result = run_nmpc_with_derivatives(
        "Analytical Derivatives", false, x0, nmpc_steps, horizon_steps);
    all_results.push_back(analytical_result);
    
    // 2. Numerical derivatives
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "TESTING NUMERICAL DERIVATIVES\n";
    std::cout << std::string(60, '=') << "\n";
    
    DerivativeComparisonResult numerical_result = run_nmpc_with_derivatives(
        "Numerical Derivatives", true, x0, nmpc_steps, horizon_steps);
    all_results.push_back(numerical_result);
    
    // Save results
    std::cout << "\n=== SAVING RESULTS ===\n";
    
    // Summary results
    std::ofstream summary_file(SOFTROBOT_DATA_DIR "/analytical_vs_numerical_summary.csv");
    summary_file << "method,uses_numerical_diff,avg_solve_time_ms,total_simulation_time_ms,nmpc_iterations,avg_cost,final_state_norm,converged\n";
    
    for (const auto& result : all_results) {
        summary_file << result.method_name << ","
                    << (result.uses_numerical_diff ? "1" : "0") << ","
                    << std::fixed << std::setprecision(6) << result.avg_solve_time_ms << ","
                    << result.total_simulation_time_ms << ","
                    << result.total_nmpc_iterations << ","
                    << std::scientific << result.avg_cost << ","
                    << result.final_state_norm << ","
                    << (result.converged ? "1" : "0") << "\n";
    }
    summary_file.close();
    std::cout << "Saved: analytical_vs_numerical_summary.csv\n";
    
    // Detailed timing data
    std::ofstream timing_file(SOFTROBOT_DATA_DIR "/analytical_vs_numerical_detailed.csv");
    timing_file << "method,uses_numerical_diff,iteration,solve_time_ms,cost\n";
    
    for (const auto& result : all_results) {
        for (size_t i = 0; i < result.solve_times.size(); ++i) {
            timing_file << result.method_name << ","
                       << (result.uses_numerical_diff ? "1" : "0") << ","
                       << i << ","
                       << std::fixed << std::setprecision(6) << result.solve_times[i] << ","
                       << std::scientific << result.costs[i] << "\n";
        }
    }
    timing_file.close();
    std::cout << "Saved: analytical_vs_numerical_detailed.csv\n";
    
    // Print comparison summary
    std::cout << "\n=== DERIVATIVE METHOD COMPARISON ===\n";
    std::cout << std::setw(25) << "Method" 
              << std::setw(15) << "Avg Time (ms)"
              << std::setw(15) << "Total Time (s)" 
              << std::setw(12) << "Speedup"
              << std::setw(15) << "Final Norm"
              << std::setw(10) << "Success" << "\n";
    std::cout << std::string(90, '-') << "\n";
    
    double analytical_time = analytical_result.avg_solve_time_ms;
    double numerical_time = numerical_result.avg_solve_time_ms;
    
    for (const auto& result : all_results) {
        double speedup = analytical_time / result.avg_solve_time_ms;
        
        std::cout << std::setw(25) << result.method_name
                  << std::setw(15) << std::fixed << std::setprecision(3) << result.avg_solve_time_ms
                  << std::setw(15) << std::fixed << std::setprecision(1) << result.total_simulation_time_ms / 1000
                  << std::setw(12) << std::fixed << std::setprecision(2) << speedup << "x"
                  << std::setw(15) << std::scientific << std::setprecision(2) << result.final_state_norm
                  << std::setw(10) << (result.converged ? "YES" : "NO") << "\n";
    }
    
    // Calculate and display performance metrics
    std::cout << "\n=== PERFORMANCE ANALYSIS ===\n";
    if (analytical_result.converged && numerical_result.converged) {
        double time_ratio = numerical_time / analytical_time;
        double cost_diff = std::abs(numerical_result.avg_cost - analytical_result.avg_cost) / analytical_result.avg_cost * 100;
        double accuracy_diff = std::abs(numerical_result.final_state_norm - analytical_result.final_state_norm);
        
        std::cout << "Numerical derivatives are " << std::fixed << std::setprecision(2) << time_ratio << "x slower than analytical\n";
        std::cout << "Average cost difference: " << std::fixed << std::setprecision(2) << cost_diff << "%\n";
        std::cout << "Final state norm difference: " << std::scientific << std::setprecision(2) << accuracy_diff << "\n";
        
        // Estimate real-time capability
        double analytical_freq = 1000.0 / analytical_result.avg_solve_time_ms;
        double numerical_freq = 1000.0 / numerical_result.avg_solve_time_ms;
        
        std::cout << "\nReal-time performance (Hz):\n";
        std::cout << "  Analytical derivatives: " << std::fixed << std::setprecision(1) << analytical_freq << " Hz\n";
        std::cout << "  Numerical derivatives:  " << std::fixed << std::setprecision(1) << numerical_freq << " Hz\n";
        
        // Control frequency analysis
        std::cout << "\nControl frequency capability:\n";
        if (analytical_freq >= 100) std::cout << "  Analytical: Suitable for high-frequency control (>100Hz)\n";
        else if (analytical_freq >= 50) std::cout << "  Analytical: Suitable for medium-frequency control (50-100Hz)\n";
        else std::cout << "  Analytical: Limited to low-frequency control (<50Hz)\n";
        
        if (numerical_freq >= 100) std::cout << "  Numerical: Suitable for high-frequency control (>100Hz)\n";
        else if (numerical_freq >= 50) std::cout << "  Numerical: Suitable for medium-frequency control (50-100Hz)\n";
        else std::cout << "  Numerical: Limited to low-frequency control (<50Hz)\n";
    }
    
    std::cout << "\n=== ANALYSIS COMPLETED ===\n";
    std::cout << "Results saved in:\n";
    std::cout << "  - analytical_vs_numerical_summary.csv\n";
    std::cout << "  - analytical_vs_numerical_detailed.csv\n";
    std::cout << "====================================\n";
    
    return 0;
}