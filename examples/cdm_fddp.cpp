#include "soft_crocoddyl_ros/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/box-fddp.hpp"
#include "crocoddyl/core/solvers/fddp.hpp"

#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <fstream>

using namespace crocoddyl;

int main(int argc, char** argv) {
  constexpr bool CALLBACKS = true;
  constexpr std::size_t N = 500;        // Horizon length
  constexpr unsigned int MAXITER = 1000;   // DDP iterations
  constexpr double dt = 0.01;
  constexpr int ndof = 6;

  // Define soft link parameters
  SoftLinkParams<double> params;
  params.ndof = ndof;
  params.np = 7;
  params.nu = 2;
  params.dt = dt;
  params.mass_density = 1e3;
  params.radius = 0.045;
  params.stiffness = 1e6  ;
  params.damping = 1e4;

  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
  g_init.col(0) << 0.0, 0.0, -1.0, 0.0;
  g_init.col(2) << 1.0, 0.0, 0.0, 0.0;
  params.g_init = g_init;

  params.compute_B = [](double x) {
    Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 6);
    B.setZero();
    B(0,0) = 1;
    B(1, 1) = 1;
    B(1, 2) = x;
     B(2, 3) = 1;
     B(2, 4) = x;
     B(2,5)  = x*x;
    return B;
  };

  params.xi_star << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;

  // Initial state
  Eigen::VectorXd x0(12);

  x0.setZero();

  // Eigen::MatrixXd running_weights = Eigen::MatrixXd::Identity(12, 12);
  // Eigen::MatrixXd terminal_weights = Eigen::MatrixXd::Identity(12, 12);
  
  Eigen::VectorXd running_weights(14);
  running_weights << 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1e-3,1e-3;  // Padded with 1s to length 12

  Eigen::VectorXd terminal_weights(14);
  terminal_weights << 0, 1e6, 1e6, 0, 0, 0, 0, 1e6, 1e6, 0, 0, 0,  1e-3,1e-3;  // Also length 12

  // Eigen::MatrixXd running_weights = running_diag.asDiagonal();
  // Eigen::MatrixXd terminal_weights = terminal_diag.asDiagonal();


  Eigen::VectorXd umin(2), umax(2);
  umin << -25.0, -25.0;
  umax << 25.0, 25.0;

  // Create models
  auto model_run = boost::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_run->set_cost_weights(running_weights);
  model_run->set_u_lb(umin);
  model_run->set_u_ub(umax);

  auto model_term = boost::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_term->set_cost_weights(terminal_weights);
  model_term->set_u_lb(umin);
  model_term->set_u_ub(umax);

  auto running_model = boost::make_shared<ActionModelNumDiff>(model_run, false);
  auto terminal_model = boost::make_shared<ActionModelNumDiff>(model_term, false);

  // Warm start
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, 1 * Eigen::VectorXd::Zero(2));

  // Logging
  std::ofstream file("../python_scripts/trajectory.csv");
  

  Eigen::VectorXd x = x0;
  auto data = model_run->createData();
  std::vector<Eigen::VectorXd> xs_ = xs;
  std::vector<Eigen::VectorXd> us_ = us;
  
  std::vector<boost::shared_ptr<ActionModelAbstract>> running_models(N, running_model);

  auto problem = boost::make_shared<ShootingProblem>(x, running_models, terminal_model);

  SolverBoxFDDP solver(problem);

  if (CALLBACKS) {
    solver.setCallbacks({boost::make_shared<CallbackVerbose>()});
  }

  solver.solve(xs_, us_, MAXITER);
  xs_ = solver.get_xs();
  us_ = solver.get_us();

  std::ofstream fout("../python_scripts/trajectory.csv");
  fout << "t";
  for (int i = 0; i < 2 * ndof; ++i) {
    fout << ",x" << i;
  }
  fout << ",u1,u2\n";

for (std::size_t i = 0; i < N; ++i) {
  fout << i * dt;
  for (int j = 0; j < 2 * ndof; ++j) {
    fout << "," << xs_[i][j];
  }
  fout << "," << us_[i][0] << ", "<<us_[i][1]<<"\n";
}

// Final state
fout << N * dt;
for (int j = 0; j < 2 * ndof; ++j) {
  fout << "," << xs_[N][j];
}
fout << "," << 0 << "\n";

fout.close();
std::cout << "Trajectory written to trajectory.csv\n";


  return 0;
}
