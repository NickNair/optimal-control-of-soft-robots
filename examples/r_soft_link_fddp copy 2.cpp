#include "soft_crocoddyl_ros/action_model_r_soft_link.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <Eigen/Dense>

using namespace crocoddyl;

int main(int argc, char** argv) {
  constexpr double dt = 0.01;
  constexpr int ndof = 3;   // match MATLAB test script
  constexpr int nu = 1;

  // === Define soft link parameters ===
  RSoftLinkParams<double> params;
  params.ndof = ndof;
  params.np = 10;
  params.nu = nu;
  params.dt = dt;
  params.mass_density = 1e3;
  params.radius = 0.03;
  params.stiffness = 1e6;
  params.damping = 1e4;

  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
  g_init.col(0) << 0.0, 0.0, 1.0, 0.0;
  g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
  params.g_init = g_init;

  params.compute_B_soft = [](double x) {
    Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 2);
    B.setZero();
    B(1, 0) = 1;
    B(1, 1) = x;
    return B;
  };

  params.xi_star_soft << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
  params.xi_star_joint << 0.0, 0.0, 0.0, 0.0, 0.0, 0.0;
  params.B_joint << 0.0, 1.0, 0.0, 0.0, 0.0, 0.0;

  // === Create action model ===
  auto model = boost::make_shared<ActionModelRSoftLinkTpl<double>>(params);

  Eigen::VectorXd running_weights(2 * ndof + 1);
  running_weights.setConstant(0.1);        // fill all with 0.1
  running_weights(2 * ndof) = 1e-3;         // overwrite the last entry
  
  model->set_cost_weights(running_weights);

  // === Define deterministic test cases (match MATLAB) ===
  std::vector<Eigen::VectorXd> q_cases = {
      (Eigen::Vector3d() << 0.0, 0.0, 0.0).finished(),
      (Eigen::Vector3d() << 0.1, 0.1, 0.1).finished(),
      (Eigen::Vector3d() << 0.0, 0.25, 0.5).finished(),
      (Eigen::Vector3d() << 0.2, -0.1, 0.05).finished(),
      (Eigen::Vector3d() << 0.0, 0.1, -0.1).finished(),
      (Eigen::Vector3d() << 0.3, -0.2, 0.1).finished()};

  std::vector<Eigen::VectorXd> qd_cases = {
      (Eigen::Vector3d() << 0.0, 0.0, 0.0).finished(),
      (Eigen::Vector3d() << 0.05, 0.05, 0.05).finished(),
      (Eigen::Vector3d() << 0.1, 0.15, 0.2).finished(),
      (Eigen::Vector3d() << 0.1, 0.05, -0.05).finished(),
      (Eigen::Vector3d() << 0.05, -0.05, 0.1).finished(),
      (Eigen::Vector3d() << -0.1, 0.2, -0.05).finished()};

  std::vector<Eigen::VectorXd> qdd_cases = {
      (Eigen::Vector3d() << 0.0, 0.0, 0.0).finished(),
      (Eigen::Vector3d() << 0.0, 0.0, 0.0).finished(),
      (Eigen::Vector3d() << -0.05, 0.0, 0.05).finished(),
      (Eigen::Vector3d() << 0.02, -0.01, 0.0).finished(),
      (Eigen::Vector3d() << 0.0, 0.0, 0.0).finished(),
      (Eigen::Vector3d() << 0.05, 0.0, -0.02).finished()};

  std::vector<double> u_cases = {0.0, 0.2, 0.1, 0.05, 0.3, -0.1};

  // === Loop over cases ===
  for (size_t i = 0; i < q_cases.size(); ++i) {
    Eigen::VectorXd q = q_cases[i];
    Eigen::VectorXd qd = qd_cases[i];
    Eigen::VectorXd qdd = qdd_cases[i];
    double u_val = u_cases[i];

    // Full state vector [q; qd]
    Eigen::VectorXd x(2 * ndof);
    x << q, qd;
    Eigen::VectorXd u(1);
    u << u_val;

    auto data = model->createData();
    model->calc(data, x, u);
    model->calcDiff(data, x, u);

    std::cout << "\n=== Test Case " << i + 1 << " ===\n";
    std::cout << "q:  " << q.transpose() << "\n";
    std::cout << "qd: " << qd.transpose() << "\n";
    std::cout << "u:  " << u_val << "\n";
    std::cout << "Dynamics (xnext):\n" << data->xnext.transpose() << "\n";
    std::cout << "Fx (∂f/∂x):\n" << data->Fx << "\n";
    std::cout << "Fu (∂f/∂u):\n" << data->Fu << "\n";
  }

  return 0;
}
