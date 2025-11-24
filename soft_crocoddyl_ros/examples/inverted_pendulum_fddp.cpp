#include "soft_crocoddyl_ros/action_model_inverted_pendulum.hpp"
#include "crocoddyl/core/solvers/fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/numdiff/action.hpp"
#include <fstream>

using namespace crocoddyl;

int main(int argc, char** argv) {
  bool CALLBACKS = true;
  unsigned int N = 100;     // Horizon length
  unsigned int MAXITER = 100;

  if (argc > 1) {
    N = atoi(argv[1]);
  }

  // Initial state
  Eigen::VectorXd x0(2);
  x0 << 0., 0.;  // [theta, theta_dot]

  // Running cost weights: [theta, theta_dot, torque]
  Eigen::VectorXd running_weights(3);
  running_weights << 1.0, 0.1, 0.1;

  // Terminal cost weights: stronger emphasis on theta, no control penalty
  Eigen::VectorXd terminal_weights(3);
  terminal_weights << 100.0, 1.0, 0.0;

  // Create action models
  auto running_model = boost::make_shared<ActionModelInvertedPendulumTpl<double>>();
  
  boost::shared_ptr<crocoddyl::ActionModelAbstract> my_model =
    boost::make_shared<ActionModelInvertedPendulumTpl<double>>();

boost::shared_ptr<crocoddyl::ActionModelAbstract> model_nd =
    boost::make_shared<crocoddyl::ActionModelNumDiff>(my_model);

  running_model->set_cost_weights(running_weights);

  auto terminal_model = boost::make_shared<ActionModelInvertedPendulumTpl<double>>();
  terminal_model->set_cost_weights(terminal_weights);

  // Initial guess
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  // Assemble the OCP
  std::vector<boost::shared_ptr<ActionModelAbstract>> running_models(N, running_model);
  auto problem = boost::make_shared<ShootingProblem>(x0, running_models, terminal_model);

  SolverFDDP solver(problem);
  if (CALLBACKS) {
    std::vector<boost::shared_ptr<CallbackAbstract>> cbs;
    cbs.push_back(boost::make_shared<CallbackVerbose>());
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
