#include "softrobot/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/numdiff/action.hpp"
#include <iostream>
#include <fstream>

using namespace crocoddyl;

int main(int argc, char** argv) {
  const std::size_t T = 2;     // Number of simulation steps
  const double dt = 0.01;        // Integration step
  const double u_val = 1.0;      // Constant control input
  const int ndof = 2;

  // Create the action model
  SoftLinkParams<double> params;
  params.ndof = 2;
  params.np = 10;
  params.dt = 0.01;
  params.mass_density = 1e3;
  params.radius = 0.03;
  params.stiffness = 1e6;
  params.damping = 1e4;
  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();

  // Set column 0 (MATLAB is 1-indexed, C++ is 0-indexed)
  g_init.col(0) << 0.0, 0.0, 1.0, 0.0;

  // Set column 2
  g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
  params.g_init = g_init;

  params.compute_B = [](double x) {
  Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 2); // assuming ndof = 2
  B.setZero();
  // Fill B with something meaningful based on x
  B(1, 0) = 1;
  B(1, 1) = x;
  return B;
};

  Eigen::VectorXd xi_star(6);
  xi_star << 0.0,0.0,0.0,1.0,0.0,0.0;
  params.xi_star = xi_star;

  auto model = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model->set_dt(dt);  // Set the timestep
  // Initial state
  Eigen::VectorXd x0(4);
  x0 << 0., 0.,  0., 0.;  // [theta, theta_dot]

  // Running cost weights: [theta, theta_dot, torque]
  Eigen::VectorXd running_weights(5);
  running_weights << 1.0, 1.0, 1.0, 0.1, 0.1;

  // Terminal cost weights: stronger emphasis on theta, no control penalty
  Eigen::VectorXd terminal_weights(5);
  terminal_weights << 100.0, 100.0, 100.0, 100.0, 0.0;

  
  std::shared_ptr<crocoddyl::ActionModelAbstract> my_model =
    std::make_shared<ActionModelSoftLinkTpl<double>>(params);

std::shared_ptr<crocoddyl::ActionModelAbstract> running_model =
    std::make_shared<crocoddyl::ActionModelNumDiff>(my_model);

  running_model->set_cost_weights(running_weights);

std::shared_ptr<crocoddyl::ActionModelAbstract> terminal_model =
    std::make_shared<crocoddyl::ActionModelNumDiff>(my_model);

  terminal_model->set_cost_weights(terminal_weights);

  // Initial guess
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  // Assemble the OCP
  std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, running_model);
  auto problem = std::make_shared<ShootingProblem>(x0, running_models, terminal_model);

  SolverFDDP solver(problem);
  if (CALLBACKS) {
    std::vector<std::shared_ptr<CallbackAbstract>> cbs;
    cbs.push_back(std::make_shared<CallbackVerbose>());
    solver.setCallbacks(cbs);
  }

  std::cout << "State dimension : " << problem->get_terminalModel()->get_state()->get_nx() << std::endl;
  std::cout << "Horizon: " << N << std::endl;

  // Benchmark solving
  double duration;
  Timer timer;
  solver.solve(xs, us, MAXITER);
  duration = timer.get_duration();
  std::cout << "solve time [ms]: " << duration << std::endl;


  // Get solution
  const std::vector<Eigen::VectorXd>& xs_ = solver.get_xs();
  const std::vector<Eigen::VectorXd>& us_ = solver.get_us();

  std::ofstream fout("../python_scripts/trajectory.csv");
  fout << "t,theta,theta_dot,u\n";
  double dt = 0.01;
  for (std::size_t i = 0; i < N; ++i) {
    fout << i * dt << "," << xs_[i][0] << "," << xs_[i][1] << "," << us_[i][0] << "\n";
  }
  fout << N * dt << "," << xs_[N][0] << "," << xs_[N][1] << ",\n";
  fout.close();

  std::cout << "Trajectory written to trajectory.csv\n";
  return 0;
}
