#include "softrobot/action_model_soft_link.hpp"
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
  constexpr double dt = 0.001;
  constexpr int ndof = 5;

  constexpr std::size_t N = (int)(1/dt);        // Horizon length
  constexpr std::size_t T = (int)(5/dt);        // Horizon length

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

  Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
  g_init.col(0) << 0.0, 0.0, 1.0, 0.0;
  g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
  params.g_init = g_init;

  // params.compute_B = [](double x) {
  //   Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 5);
  //   B.setZero();
  //   B(1, 0) = 1;
  //   B(1, 1) = x;
  //   B(1, 2) = x*x;
  //   B(1,3) = x*x*x;
  //   B(1,4) = x*x*x*x;
    
  //   return B;
  // };
   params.compute_B = [](double x) {
    Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 5);
    B.setZero();
    B(1, 0) = 1;
    B(1, 1) = 2*x - 1;
    B(1, 2) = 6*x*x - 6*x + 1;
    B(1,3) = 20*x*x*x - 30*x*x + 12*x - 1;
    B(1,4) = 70*x*x*x*x -140*x*x*x + 90*x*x - 20*x + 1;
    
    return B;
  };
  
  params.xi_star << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;

  // Initial state
  Eigen::VectorXd x0(2*ndof);
  x0<<  2.9930  , -5.6655 ,   3.7205 ,  -1.0830 ,  -0.3112, 0.0, 0.0, 0.0, 0.0, 0.0;
//  x0 <<  13.1507,-40.4258,26.8041,21.9103,-21.7856,0.0,0.0,0.0,0.0,0.0;
  // x0<< 13.5073,-46.9510,55.2637,-21.8474,0.0,0.0,0.0,0.0;
  
  // x0<<12.2706,-33.3922,22.2155,0.0,0.0,0.0;

  // x0 <<  8.5879,-11.5744, 0.0, 0.0, 0.0, 0.0;

  Eigen::VectorXd running_weights(2*ndof+1);
  running_weights << 0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,1.0;

  Eigen::VectorXd terminal_weights(2*ndof+1);
  terminal_weights << 1e3, 1e3, 1e3, 1e3,1e3,1e2,1e2, 1e2,1e2, 1e2,  1.0;

  Eigen::VectorXd umin(1), umax(1);
  umin << -1.0;
  umax << 1.0;

  // Create models
  auto model_run = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_run->set_cost_weights(running_weights);
  model_run->set_u_lb(umin);
  model_run->set_u_ub(umax);

  auto model_term = std::make_shared<ActionModelSoftLinkTpl<double>>(params);
  model_term->set_cost_weights(terminal_weights);
  model_term->set_u_lb(umin);
  model_term->set_u_ub(umax);

  auto running_model = std::make_shared<ActionModelNumDiff>(model_run, false);
  auto terminal_model = std::make_shared<ActionModelNumDiff>(model_term, false);

  // Warm start
  std::vector<Eigen::VectorXd> xs(N + 1, x0);
  std::vector<Eigen::VectorXd> us(N, Eigen::VectorXd::Zero(1));

  // Logging
  // std::ofstream file("../python_scripts/trajectory.csv");
  

  Eigen::VectorXd x = x0;
  auto data = model_run->createData();
  std::vector<Eigen::VectorXd> xs_ = xs;
  std::vector<Eigen::VectorXd> us_ = us;
  
  std::vector<std::shared_ptr<ActionModelAbstract>> running_models(N, model_run);

  auto problem = std::make_shared<ShootingProblem>(x, running_models, model_term);

  // SolverFDDP solver(problem);

  
  std::ofstream csv("../python_scripts/trajectory.csv");
  csv << "t,q1,q2,q1d,q2d,u\n";

 
  std::cout<<x0<<"\n";
  std::cout<<us[0]<<"\n";
  auto data2 = model_run->createData();
  std::cout << "model type: " << typeid(*model_run).name() << std::endl;
         model_run->calcDiff(data2, x0, us[0]);
  std::cout<<data2->Fx<<"\n";

  // SolverFDDP solver(problem);
  //   std::cout<<"Reached Here"<<"\n";
  //   if (CALLBACKS) {
  //   solver.setCallbacks({std::make_shared<CallbackVerbose>()});
  // }
  //    Timer timer;
  //   solver.solve(xs, us, 1000);
  //   double duration = timer.get_duration();  
  //   std::cout << "  ShootingProblem.calcDiff [ms]: " << duration<< std::endl;
  //   std::cout<<"Reached Here"<<"\n";
  //   std::cout<<x0<<"\n";
  //   xs = solver.get_xs();
  //   us = solver.get_us();

  //   for (std::size_t i = 0; i < N; ++i) {
  //   // --- solve receding-horizon OCP (1 iteration) ------------
    
  //   csv << i*dt << ',' << xs[i][0] << ',' << xs[i][1] << ',' << xs[i][2]  << ','<<xs[i][3] << ',' << us[i][0]  << '\n';
    

  // }
   Timer timer;
  for (std::size_t k = 0; k < T; ++k) {
    // --- solve receding-horizon OCP (1 iteration) ------------
    SolverFDDP solver(problem);
    if (CALLBACKS) {
    solver.setCallbacks({std::make_shared<CallbackVerbose>()});
  }
    
    solver.solve(xs, us, 1);
   
    // std::cout<<x0<<"\n";
    xs = solver.get_xs();
    us = solver.get_us();

    // --- apply first control & integrate system -------------
    auto data = model_run->createData();
    model_run->calc(data, x0, us[0]);            // 1-step forward Euler
    Eigen::VectorXd x_next = data->xnext;

    // --- log current step -----------------------------------
    csv << k*dt << ',' << x0[0] << ',' << x0[1] << ',' << x0[2]  << ','<<x0[3] << ',' << x0[4]  << ','<<x0[5] << "," << x0[6]  << ','<<x0[7] <<","<< x0[8]  << ','<<x0[9] << ", "<< us[0]  << '\n';

    // --- shift trajectories for warm-start ------------------
    std::rotate(xs.begin(), xs.begin()+1, xs.end());
    xs.back() = xs.back();      // keep last guess
    xs.front() = x0 = x_next;   // new initial state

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