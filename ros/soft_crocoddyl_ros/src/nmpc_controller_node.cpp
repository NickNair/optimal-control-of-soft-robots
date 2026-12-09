#include "soft_crocoddyl_ros/nmpc_controller_node.hpp"
#include <cmath>

namespace soft_crocoddyl_ros {

NMPCControllerNode::NMPCControllerNode(ros::NodeHandle& nh) 
    : nh_(nh), state_received_(false) {
    
    ROS_INFO("Initializing NMPC Controller Service Node");
    
    // Initialize parameters from ROS parameters
    initializeParameters();
    
    // Initialize Crocoddyl models and solver
    initializeCrocoddylModels();
    
    // Initialize warm start
    initializeWarmStart();
    
    // Set up ROS service server
    nmpc_service_ = nh_.advertiseService("/nmpc_control", 
                                       &NMPCControllerNode::nmpcControlCallback, this);
    
    // Set up ROS publisher for joint_q0
    joint_q0_pub_ = nh_.advertise<std_msgs::Float64>("joint_q0", 1);
    
    ROS_INFO("NMPC Controller Service initialized successfully");
    ROS_INFO("Service name: /nmpc_control");
    ROS_INFO("Control rate: %.3f Hz (dt=%.4f s)", 1.0/dt_control_, dt_control_);
    ROS_INFO("Horizon: %.2f s (%zu nodes)", horizon_time_, N_);
}

void NMPCControllerNode::initializeParameters() {
    // Get parameters from ROS parameter server with defaults
    nh_.param("ndof", ndof_, 4);
    nh_.param("dt_control", dt_control_, 0.01);
    nh_.param("horizon_time", horizon_time_, .3);
    nh_.param("max_solver_iters", max_solver_iters_, 10);
    
    N_ = static_cast<std::size_t>(std::round(horizon_time_ / dt_control_));
    
    // Physical parameters for the soft robot
    params_.ndof = ndof_;
    params_.np = 10;
    params_.nu = 1;
    params_.dt = dt_control_;

    // params_.mass_density = 1e3;
    // params_.radius = 0.03;
    // params_.length = 1.0;
    // params_.stiffness = 4e6;
    // params_.damping = 1e4;
    // params_.joint_stiffness = 0;
    // params_.joint_damping = 0;

    params_.joint_stiffness = 0.0;
    params_.joint_damping = 0.0;

    params_.mass_density  = 3546.6 ;
    params_.radius        = 0.009;
    params_.length        = 0.6;
    params_.stiffness     = 2.2069e7;
    params_.damping       = 2e4;


    
    // Initial configuration transformation
    Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
    g_init.col(0) <<  0.0, 0.0, 1.0, 0.0;
    g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
    params_.g_init = g_init;
    
    // Define B matrix function for soft link
    params_.compute_B_soft = [](double x) {
        Eigen::Matrix<double, 6, Eigen::Dynamic> B(6, 3);
        B.setZero();
        B(1, 0) = 1;
        B(1, 1) = x;
        B(1, 2) = x * x;
        return B;
    };
    
    // Target configurations
    params_.xi_star_soft << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    params_.xi_star_joint << 0.0, 0.0, 0.0, 0.0, 0.0, 0.0;
    params_.B_joint << 0.0, 1.0, 0.0, 0.0, 0.0, 0.0;
    
    // Cost weights
    running_weights_.resize(2 * ndof_ + 1);
    running_weights_.setConstant(1.0);
    running_weights_(2 * ndof_) = 1e-3;  // control penalty
    
    terminal_weights_.resize(2 * ndof_ + 1);
    terminal_weights_.head(ndof_).setConstant(1e3);    // position weights
    terminal_weights_.segment(ndof_, ndof_).setConstant(1e2);  // velocity weights
    terminal_weights_(2 * ndof_) = 1.0;
    
    // Control bounds
    u_min_.resize(1);
    u_max_.resize(1);
    u_min_ << -1.0;
    u_max_ <<  1.0;
    
    // Initialize current state
    current_state_.resize(2 * ndof_);
    current_state_.setZero();
    
    ROS_INFO("Parameters initialized: ndof=%d, dt=%.4f, horizon=%.2f s", 
             ndof_, dt_control_, horizon_time_);
}

void NMPCControllerNode::initializeCrocoddylModels() {
    // Create running model
    running_model_ = softrobot::make_shared<crocoddyl::ActionModelRSoftLinkTpl<double>>(params_);
    running_model_->set_cost_weights(running_weights_);
    running_model_->set_u_lb(u_min_);
    running_model_->set_u_ub(u_max_);
    Eigen::Matrix<double, Eigen::Dynamic, 1> w = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(8);
  
    running_model_->set_x_goal(w);

    // Create terminal model
    terminal_model_ = softrobot::make_shared<crocoddyl::ActionModelRSoftLinkTpl<double>>(params_);
    terminal_model_->set_cost_weights(terminal_weights_);
    terminal_model_->set_u_lb(u_min_);
    terminal_model_->set_u_ub(u_max_);

    terminal_model_->set_x_goal(w);
    
    ROS_INFO("Crocoddyl models initialized");
}

void NMPCControllerNode::initializeWarmStart() {
    // Initialize with zeros
    Eigen::VectorXd x_init(2 * ndof_);
    x_init.setZero();
    x_init(0) = M_PI;  // Initial position similar to example
    
    xs_warmstart_.resize(N_ + 1, x_init);
    us_warmstart_.resize(N_, Eigen::VectorXd::Zero(1));
    
    // Create initial shooting problem
    std::vector<softrobot::shared_ptr<crocoddyl::ActionModelAbstractTpl<double>>> running_models(N_, running_model_);
    problem_ = softrobot::make_shared<crocoddyl::ShootingProblem>(x_init, running_models, terminal_model_);
    
    // Don't create solver here - create it fresh each time like the original example
    
    ROS_INFO("Warm start initialized");
}

bool NMPCControllerNode::nmpcControlCallback(soft_crocoddyl_ros::NMPCControl::Request& req,
                                            soft_crocoddyl_ros::NMPCControl::Response& res) {
    try {
        // Validate input dimensions
        if (req.joint_positions.size() != static_cast<size_t>(ndof_) || 
            req.joint_velocities.size() != static_cast<size_t>(ndof_)) {
            res.success = false;
            res.message = "Invalid state dimensions. Expected " + std::to_string(ndof_) + 
                         " positions and velocities, got " + std::to_string(req.joint_positions.size()) + 
                         " and " + std::to_string(req.joint_velocities.size());
            ROS_WARN("%s", res.message.c_str());
            return true;
        }
        
        // Convert request to Eigen vector
        Eigen::VectorXd current_state(2 * ndof_);
        for (int i = 0; i < ndof_; ++i) {
            current_state(i) = req.joint_positions[i];
            current_state(i + ndof_) = req.joint_velocities[i];
        }
        
        // Log first call
        static bool first_call = true;
        if (first_call) {
            ROS_INFO("First NMPC service call - state: q=[%.3f,%.3f,%.3f,%.3f], qdot=[%.3f,%.3f,%.3f,%.3f]",
                    current_state(0), current_state(1), current_state(2), current_state(3),
                    current_state(4), current_state(5), current_state(6), current_state(7));
            first_call = false;
        }
        
        // Solve NMPC
        Eigen::VectorXd control_command = solveNMPC(current_state);
        
        // Convert result to response
        res.control_command.resize(control_command.size());
        for (int i = 0; i < control_command.size(); ++i) {
            res.control_command[i] = control_command(i);
        }
        
        res.success = true;
        res.message = "NMPC solved successfully";
        
        ROS_INFO("NMPC service call completed: u=[%.4f]", control_command(0));
        
        return true;
        
    } catch (const std::exception& e) {
        res.success = false;
        res.message = "NMPC solver failed: " + std::string(e.what());
        res.control_command.clear();
        ROS_ERROR("NMPC service call failed: %s", e.what());
        return true;
    }
}

Eigen::VectorXd NMPCControllerNode::solveNMPC(const Eigen::VectorXd& current_state) {
    
    
    // Create fresh solver each time (like original example)
    crocoddyl::SolverFDDP solver(problem_);
    
    // Solve with warm start - use 1 iteration like original example
    crocoddyl::Timer timer;
    solver.solve(xs_warmstart_, us_warmstart_, 1);
    double solve_time_ms = timer.get_duration();
    
    ROS_INFO("NMPC solve: %.2f ms, cost: %.6f, iters: %zu", 
             solve_time_ms, solver.get_cost(), solver.get_iter());
    
    
    // Get solution
    std::vector<Eigen::VectorXd> xs_solution = solver.get_xs();
    std::vector<Eigen::VectorXd> us_solution = solver.get_us();
    
    // Publish q[0] from the first state of the solution trajectory
    if (!xs_solution.empty() && xs_solution[0].size() > 0) {
        std_msgs::Float64 joint_q0_msg;
        joint_q0_msg.data = xs_solution[0](0);  // First element of first state
        joint_q0_pub_.publish(joint_q0_msg);
    }
    
    // Apply first control input
    Eigen::VectorXd u_apply = us_solution[0];
    
    // Use NMPC's predicted next state for warm start (like original example)
    Eigen::VectorXd predicted_next_state = xs_solution[1];  // Next state from NMPC model
    updateWarmStart(xs_solution, us_solution, predicted_next_state);
    
    // double solve_time_ms = timer.get_duration();
    
    // ROS_INFO("NMPC solve: %.2f ms, cost: %.6f, iters: %zu, u: [%.4f]", 
    //          solve_time_ms, solver.get_cost(), solver.get_iter(), u_apply(0));
    
    
    return u_apply;
}

void NMPCControllerNode::updateWarmStart(const std::vector<Eigen::VectorXd>& xs, 
                                        const std::vector<Eigen::VectorXd>& us,
                                        const Eigen::VectorXd& current_state) {
    // Update warm start exactly like original example
    xs_warmstart_ = xs;
    us_warmstart_ = us;
    
    // Shift warm start forward by one step (like original example)
    std::rotate(xs_warmstart_.begin(), xs_warmstart_.begin() + 1, xs_warmstart_.end());
    xs_warmstart_.back() = xs_warmstart_.back();  // Keep last as terminal guess
    xs_warmstart_[0] = current_state;  // Put current state at front
    
    std::rotate(us_warmstart_.begin(), us_warmstart_.begin() + 1, us_warmstart_.end());
    us_warmstart_.back().setZero();  // Fresh control at the end
    
    // Tell the problem about the new initial state (like original example)
    problem_->set_x0(current_state);
}

Eigen::VectorXd NMPCControllerNode::jointStateToEigenVector(const sensor_msgs::JointState::ConstPtr& msg) {
    Eigen::VectorXd state(2 * ndof_);
    state.head(ndof_) = Eigen::Map<const Eigen::VectorXd>(msg->position.data(), ndof_);
    state.tail(ndof_) = Eigen::Map<const Eigen::VectorXd>(msg->velocity.data(), ndof_);
    return state;
}

std_msgs::Float64MultiArray NMPCControllerNode::eigenVectorToMsg(const Eigen::VectorXd& vec) {
    std_msgs::Float64MultiArray msg;
    msg.data.resize(vec.size());
    for (int i = 0; i < vec.size(); ++i) {
        msg.data[i] = vec(i);
    }
    return msg;
}

void NMPCControllerNode::run() {
    ROS_INFO("NMPC Controller Service running...");
    ROS_INFO("Waiting for service calls on /nmpc_control");
    ros::spin();
}

} // namespace soft_crocoddyl_ros

// Main function
int main(int argc, char** argv) {
    ros::init(argc, argv, "nmpc_controller_node");
    ros::NodeHandle nh("~");
    
    try {
        soft_crocoddyl_ros::NMPCControllerNode controller(nh);
        controller.run();
    } catch (const std::exception& e) {
        ROS_FATAL("NMPC Controller Node failed: %s", e.what());
        return 1;
    }
    
    return 0;
}