#include "soft_crocoddyl_ros/action_model_soft_link.hpp"
#include "crocoddyl/core/utils/timer.hpp"
#include "crocoddyl/core/solvers/box-fddp.hpp"
#include "crocoddyl/core/utils/callbacks.hpp"
#include "crocoddyl/core/numdiff/action.hpp"

#include <iostream>
#include <fstream>

using namespace crocoddyl;

int main(int argc, char** argv) {
  constexpr bool CALLBACKS = true;
  constexpr unsigned int MAXITER = 1000;   // DDP iterations
  constexpr double dt = 0.01;
  constexpr int ndof = 2;

  constexpr std::size_t N = (int)(.5/dt);        // Horizon length
  constexpr std::size_t T = (int)(20/dt);        // rollout steps

  // Define soft link parameters
  SoftLinkParams<double> params, params_sim;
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
  x0 << 8.5879, -11.5744, 0.0, 0.0; // 2-dof case

  // Weights
  Eigen::VectorXd running_weights(2 * ndof + 2);
  running_weights.setConstant(0.1);
  running_weights(2 * ndof) = 1.0;
  running_weights(2 * ndof + 1) = 1.0;

  Eigen::VectorXd terminal_weights(2 * ndof + 2);
  terminal_weights.head(ndof).setConstant(1e2);
  terminal_weights.segment(ndof, ndof).setConstant(1e1);
  terminal_weights(2 * ndof) = 1.0;
  terminal_weights(2 * ndof + 1) = 1.0;

  // Controller models (DDP linearizations) — NO disturbance here
  auto model_run  = boost::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_run->set_cost_weights(running_weights);
  auto model_term = boost::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_term->set_cost_weights(terminal_weights);

  auto running_model  = boost::make_shared<ActionModelNumDiff>(model_run,  false);
  auto terminal_model = boost::make_shared<ActionModelNumDiff>(model_term, false);

  // ---- NEW: plant model for rollout (will feel the disturbance) ----
  auto model_sim = boost::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_sim->set_cost_weights(running_weights);

  // choose Gauss point and wrench once
  int gp_mid = params.np / 2;                   // midpoint GP
  Eigen::Matrix<double,6,1> wrench; wrench.setZero();
  wrench(1) = 5.0;                              // Fy = 5 N impulse (tune)
  model_sim->set_disturbance_gauss_point(gp_mid);
  model_sim->set_disturbance_wrench(wrench);
  model_sim->set_disturbance_scale(0.0);        // off by default
  // ------------------------------------------------------------------

  // Warm start
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  Eigen::VectorXd x = x0;

  std::vector<boost::shared_ptr<ActionModelAbstract>> running_models(N, model_run);
  auto problem = boost::make_shared<ShootingProblem>(x, running_models, model_term);

  std::ofstream csv("../python_scripts/trajectory.csv");
  csv << "t,q1,q2,q1d,q2d,u\n";

  // quick diff check (unchanged)
  std::cout<<x0<<"\n";
  std::cout<<us[0]<<"\n";
  auto data2 = model_run->createData();
  std::cout << "model 1 type: " << typeid(*model_run).name() << std::endl;
  model_run->calcDiff(data2, x0, us[0]);
  std::cout<<data2->Fu<<"\n";

  data2 = running_model->createData();
  std::cout << "model 2 type: " << typeid(*running_model).name() << std::endl;
  running_model->calcDiff(data2, x0, us[0]);
  std::cout<<data2->Fu<<"\n";

  Timer timer;
  for (std::size_t k = 0; k < T; ++k) {
    // --- solve receding-horizon OCP (1 iteration) ------------
    SolverBoxFDDP solver(problem);
    if (CALLBACKS) {
      solver.setCallbacks({boost::make_shared<CallbackVerbose>()});
    }
    Timer timer2;
    solver.solve(xs, us, 1);
    double duration2 = timer2.get_duration();
    // std::cout << "  ShootingProblem.calcDiff [ms]: " << duration2<< std::endl;
    xs = solver.get_xs();
    us = solver.get_us();
    // --- Disturbance scheduling (time in main; model is time-agnostic) ---
    double t = k * dt;
    // Example: 10 ms pulse starting at t = 5.000 s
    if (t >= 5.000 && t < 5.50) {
            std::cout<<"DIST APPLIED";

      model_sim->set_disturbance_scale(1.0);   // ON
    } else {
      model_sim->set_disturbance_scale(0.0);   // OFF
    }
    std::cout<<"Reached Here";
    // --- apply first control & integrate system -------------
    auto data_sim = model_sim->createData();
    model_sim->calc(data_sim, x0, us[0]);            // 1-step forward Euler with disturbance
    Eigen::VectorXd x_next = data_sim->xnext;

    // --- log current step -----------------------------------
    csv << k * dt;                                  // time first
    for (int i = 0; i < 2*ndof; ++i)                // every state entry
      csv << ',' << x0[i];
    for (int j = 0; j < 1; ++j)                     // every control entry
      csv << ',' << us[0];                          // keep your original formatting
    csv << '\n';

    // --- shift trajectories for warm-start ------------------
    std::rotate(xs.begin(), xs.begin()+1, xs.end());
    xs.back() = xs.back();
    xs.front() = x0 = x_next;

    std::rotate(us.begin(), us.begin()+1, us.end());
    us.back().setZero();

    problem->set_x0(x_next);
  }

  double duration = timer.get_duration();
  std::cout << "  ShootingProblem.calcDiff [ms]: " << duration<< std::endl;

  csv.close();
  std::cout << "Logged to trajectory.csv\n";
  return 0;
}
