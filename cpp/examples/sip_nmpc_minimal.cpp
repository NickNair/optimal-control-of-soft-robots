// Minimal NMPC loop: swing the soft inverted pendulum (SIP) up to its unstable
// upright equilibrium with DDP and analytical GVS derivatives (paper, Sec. IV-A).
#include <crocoddyl/core/solvers/fddp.hpp>
#include <iostream>

#include "softrobot/action_model_soft_link.hpp"

using namespace crocoddyl;

int main() {
  // Soft link: L = 1 m, r = 3 cm, affine curvature k(s) = q1 + q2 s
  SoftLinkParams<double> p;
  p.ndof = 2;
  p.dt = 0.01;
  p.mass_density = 1e3;  // kg/m^3
  p.stiffness = 1e6;     // Young's modulus [Pa]
  p.damping = 1e4;       // [Pa s]
  p.g_init.col(0) << 0, 0, 1, 0;  // rod points up (+z)
  p.g_init.col(2) << -1, 0, 0, 0;
  p.compute_B = [](double s) {
    Eigen::Matrix<double, 6, Eigen::Dynamic> B = Eigen::Matrix<double, 6, Eigen::Dynamic>::Zero(6, 2);
    B(1, 0) = 1;  // bending about y: constant ...
    B(1, 1) = s;  // ... plus linear term
    return B;
  };
  p.xi_star << 0, 0, 0, 1, 0, 0;

  Eigen::VectorXd w_run(6), w_term(6);  // [q, qdot, u, pad] (squared in the cost)
  w_run << 0.1, 0.1, 0.1, 0.1, 1, 1;
  w_term << 1e2, 1e2, 1e1, 1e1, 1, 1;

  auto running = std::make_shared<ActionModelSoftLinkTpl<double>>(p);
  auto terminal = std::make_shared<ActionModelSoftLinkTpl<double>>(p);
  auto plant = std::make_shared<ActionModelSoftLinkTpl<double>>(p);
  running->set_cost_weights(w_run);
  terminal->set_cost_weights(w_term);

  const std::size_t N = 100;  // 1 s horizon
  Eigen::VectorXd x(4);
  x << 8.5879, -11.5744, 0, 0;  // curled up under gravity

  auto problem = std::make_shared<ShootingProblem>(
      x, std::vector<std::shared_ptr<ActionModelAbstract>>(N, running), terminal);
  SolverFDDP solver(problem);
  auto plant_data = plant->createData();

  for (int k = 0; k <= 300; ++k) {  // 3 s of closed loop
    problem->set_x0(x);
    solver.solve(solver.get_xs(), solver.get_us(), 1);  // one DDP iteration per step, warm-started
    const Eigen::VectorXd u = solver.get_us()[0];
    plant->calc(plant_data, x, u);  // apply the first control
    x = plant_data->xnext;
    if (k % 50 == 0) std::cout << "t=" << k * p.dt << "s  q=" << x.head(2).transpose() << "  u=" << u(0) << "\n";
  }
}
