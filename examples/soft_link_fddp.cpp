#include "softrobot/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"

#include <iostream>
#include <fstream>

using namespace crocoddyl;

int main(int argc, char** argv) {
  const std::size_t T = 5;     // Number of simulation steps
  const double dt = 0.01;        // Integration step
  const double u_val = 1.0;      // Constant control input
  const int ndof = 2;

  // Create the action model
  SoftLinkParams<double> params;
  params.ndof = 2;
  params.np = 5;
  params.dt = 0.01;
  params.mass = 1.0;
  params.stiffness = 1.0;
  params.damping = 0.1;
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
  Eigen::VectorXd terminal_weights(5);
  terminal_weights << 100.0, 1.0, 100.0, 1.0, 0.0;

  model->set_cost_weights(terminal_weights);


  // Create corresponding data
  auto data = model->createData();

  // Initial state: [q0, q1, q0_dot, q1_dot]
  Eigen::VectorXd x = Eigen::VectorXd::Ones(2 * ndof);
  Eigen::VectorXd u = Eigen::VectorXd::Constant(1, u_val);
 std::cout<<x;


  // Prepare CSV logging
  std::ofstream log("soft_link_sim.csv");
  log << "t,x0,x1,x2,x3,u\n";

  // Simulate forward using Euler integration
  for (std::size_t t = 0; t < T; ++t) {
    model->calc(data, x, u);

    log << t * dt;
    for (int i = 0; i < x.size(); ++i) {
      log << "," << x[i];
    }
    log << "," << u_val << "\n";

    x = data->xnext;
  }

  log.close();
  std::cout << "Simulation complete. Data written to soft_link_sim.csv\n";
  return 0;
}
