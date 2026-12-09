#include "soft_crocoddyl_ros/rsoft_link_simulator_node.hpp"
#include <random>
#include <cmath>

namespace soft_crocoddyl_ros {

RSoftLinkSimulatorNode::RSoftLinkSimulatorNode(ros::NodeHandle& nh) 
    : nh_(nh), control_received_(false) {
    
    ROS_INFO("Initializing RSoftLink Simulator Node");
    
    // Initialize parameters from ROS parameters
    initializeParameters();
    
    // Initialize RSoftLink dynamics model
    initializeRSoftLinkModel();

    // Set up ROS service client and publishers
    nmpc_client_ = nh_.serviceClient<soft_crocoddyl_ros::NMPCControl>("/nmpc_control");
    joint_state_pub_ = nh_.advertise<sensor_msgs::JointState>("/joint_states", 1);
    state_debug_pub_ = nh_.advertise<geometry_msgs::Vector3>("/sim_debug_state", 1);
    
    // Reset simulation to initial conditions
    if (reset_on_startup_) {
        resetSimulation();
    }
    
    // Wait for NMPC service to be available
    ROS_INFO("Waiting for NMPC service to become available...");
    if (!nmpc_client_.waitForExistence(ros::Duration(10.0))) {
        ROS_FATAL("NMPC service not available after 10 seconds!");
        throw std::runtime_error("NMPC service not available");
    }
    ROS_INFO("NMPC service is available");
    
    // Set up simulation timer
    simulation_timer_ = nh_.createTimer(ros::Duration(1.0), 
                                      &RSoftLinkSimulatorNode::simulationTimerCallback, this);
    
    // Publish initial state 
    publishJointState();
    publishDebugInfo();
    
    ROS_INFO("RSoftLink Simulator initialized successfully");
    ROS_INFO("Simulation rate: %.1f Hz (dt=%.6f s)", simulation_rate_hz_, dt_sim_);
    ROS_INFO("Initial state: q=[%.3f,%.3f,%.3f,%.3f], qdot=[%.3f,%.3f,%.3f,%.3f]",
             current_state_(0), current_state_(1), current_state_(2), current_state_(3),
             current_state_(4), current_state_(5), current_state_(6), current_state_(7));
}

void RSoftLinkSimulatorNode::initializeParameters() {
    // Get parameters from ROS parameter server with defaults
    nh_.param("ndof", ndof_, 4);
    nh_.param("simulation_rate", simulation_rate_hz_, 100.0);  // High rate for accurate simulation
    nh_.param("add_noise", add_noise_, false);
    nh_.param("noise_std", noise_std_, 0.01);
    nh_.param("reset_on_startup", reset_on_startup_, true);
    
    dt_sim_ = 1.0 / simulation_rate_hz_;
    
    // Physical parameters matching r_soft_link_fddp example
    params_.ndof = ndof_;
    params_.np = 10;
    params_.nu = 1;
    params_.dt = dt_sim_;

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
    
    // Initial configuration transformation (matching the example)
    Eigen::Matrix4d g_init = Eigen::Matrix4d::Identity();
    g_init.col(0) <<  0.0, 0.0, 1.0, 0.0;
    g_init.col(2) << -1.0, 0.0, 0.0, 0.0;
    params_.g_init = g_init;
    
    // Define B matrix function for soft link (matching the example)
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
    
    // Initialize state vectors
    current_state_.resize(2 * ndof_);
    current_control_.resize(1);
    current_control_.setZero();
    
    // Initial state (matching the example)
    initial_state_.resize(2 * ndof_);
    initial_state_.setZero();
    initial_state_(0) = M_PI;  // Initial position similar to example
    
    // Set state limits for safety
    q_min_.resize(ndof_);
    q_max_.resize(ndof_);
    qdot_min_.resize(ndof_);
    qdot_max_.resize(ndof_);
    
    q_min_.setConstant(-2 * M_PI);
    q_max_.setConstant(2 * M_PI);
    qdot_min_.setConstant(-10.0);
    qdot_max_.setConstant(10.0);
    
    ROS_INFO("Parameters initialized: ndof=%d, dt_sim=%.6f, rate=%.1f Hz, noise=%s", 
             ndof_, dt_sim_, simulation_rate_hz_, add_noise_ ? "enabled" : "disabled");
}

void RSoftLinkSimulatorNode::initializeRSoftLinkModel() {
    // Create RSoftLink dynamics model
    dynamics_model_ = std::make_unique<crocoddyl::ActionModelRSoftLinkTpl<double>>(params_);
    Eigen::VectorXd running_weights(2 * ndof_ + 1);
    running_weights.setConstant(1);
    running_weights(2 * ndof_) = 1e-3;
    dynamics_model_->set_cost_weights(running_weights); // irrelevant for plant roll, but harmless
    Eigen::Matrix<double, Eigen::Dynamic, 1> w = Eigen::Matrix<double, Eigen::Dynamic, 1>::Zero(8);
  
    dynamics_model_->set_x_goal(w);
    // Create model data
    model_data_ = dynamics_model_->createData();
    
    ROS_INFO("RSoftLink dynamics model initialized");
}

void RSoftLinkSimulatorNode::simulationTimerCallback(const ros::TimerEvent& event) {
    try {
        // Call NMPC service to get control command
        Eigen::VectorXd control_command = callNMPCService(current_state_);
        current_control_ = control_command;
        
        if (!control_received_) {
            ROS_INFO("First control command received from service: u = %.4f", current_control_(0));
            control_received_ = true;
        }
        
        // Integrate dynamics one step forward
        stepDynamics();
        
        // Publish new state
        publishJointState();
        publishDebugInfo();
        
    } catch (const std::exception& e) {
        ROS_ERROR("Simulation step failed: %s", e.what());
        // Use zero control as fallback
        current_control_.setZero();
        stepDynamics();
        publishJointState();
        publishDebugInfo();
    }
}

Eigen::VectorXd RSoftLinkSimulatorNode::callNMPCService(const Eigen::VectorXd& state) {
    soft_crocoddyl_ros::NMPCControl srv;
    
    // Fill request
    srv.request.joint_positions.resize(ndof_);
    srv.request.joint_velocities.resize(ndof_);
    
    for (int i = 0; i < ndof_; ++i) {
        srv.request.joint_positions[i] = state(i);
        srv.request.joint_velocities[i] = state(i + ndof_);
    }
    
    // Call service
    if (nmpc_client_.call(srv)) {
        if (srv.response.success) {
            // Convert response to Eigen vector
            Eigen::VectorXd control(srv.response.control_command.size());
            for (size_t i = 0; i < srv.response.control_command.size(); ++i) {
                control(i) = srv.response.control_command[i];
            }
            return control;
        } else {
            ROS_WARN("NMPC service returned failure: %s", srv.response.message.c_str());
            // Return zero control as fallback
            return Eigen::VectorXd::Zero(1);
        }
    } else {
        ROS_ERROR("Failed to call NMPC service");
        // Return zero control as fallback
        return Eigen::VectorXd::Zero(1);
    }
}

void RSoftLinkSimulatorNode::stepDynamics() {
    try {
        // Use the RSoftLink model to compute next state
        dynamics_model_->calc(model_data_, current_state_, current_control_);
        
        // Get the next state from the model
        Eigen::VectorXd next_state = model_data_->xnext;
        
        // Add noise if enabled
        if (add_noise_) {
            addGaussianNoise(next_state);
        }
        
        // Apply safety limits
        // clampState(next_state);
        
        // Update current state
        current_state_ = next_state;
        
        // Log state periodically
        static int step_counter = 0;
        if (++step_counter % 1 == 0) {
            ROS_INFO("Sim step %d: q=[%.3f,%.3f,%.3f,%.3f], qdot=[%.3f,%.3f,%.3f,%.3f], u=%.3f",
                     step_counter,
                     current_state_(0), current_state_(1), current_state_(2), current_state_(3),
                     current_state_(4), current_state_(5), current_state_(6), current_state_(7),
                     current_control_(0));
        }
        
    } catch (const std::exception& e) {
        ROS_ERROR("RSoftLink dynamics step failed: %s", e.what());
        // Keep current state unchanged in case of failure
    }
}

void RSoftLinkSimulatorNode::publishJointState() {
    sensor_msgs::JointState msg = createJointStateMsg();
    joint_state_pub_.publish(msg);
}

void RSoftLinkSimulatorNode::publishDebugInfo() {
    // Publish first 3 position components as debug info
    geometry_msgs::Vector3 debug_msg = createDebugVector(current_state_, 0);
    state_debug_pub_.publish(debug_msg);
}

void RSoftLinkSimulatorNode::resetSimulation() {
    current_state_ = initial_state_;
    current_control_.setZero();
    
    ROS_INFO("Simulation reset to initial conditions");
    ROS_INFO("Initial state: q=[%.3f,%.3f,%.3f,%.3f], qdot=[%.3f,%.3f,%.3f,%.3f]",
             current_state_(0), current_state_(1), current_state_(2), current_state_(3),
             current_state_(4), current_state_(5), current_state_(6), current_state_(7));
}

sensor_msgs::JointState RSoftLinkSimulatorNode::createJointStateMsg() {
    sensor_msgs::JointState msg;
    msg.header.stamp = ros::Time::now();
    msg.header.frame_id = "base_link";
    
    // Joint names
    msg.name.resize(ndof_);
    for (int i = 0; i < ndof_; ++i) {
        msg.name[i] = "joint_" + std::to_string(i + 1);
    }
    
    // Joint values - extract positions and velocities
    msg.position.resize(ndof_);
    msg.velocity.resize(ndof_);
    msg.effort.resize(ndof_);
    
    for (int i = 0; i < ndof_; ++i) {
        msg.position[i] = current_state_(i);
        msg.velocity[i] = current_state_(i + ndof_);
        msg.effort[i] = 0.0;  // No effort feedback in simulation
    }
    
    return msg;
}

geometry_msgs::Vector3 RSoftLinkSimulatorNode::createDebugVector(const Eigen::VectorXd& vec, int start_idx) {
    geometry_msgs::Vector3 debug_msg;
    debug_msg.x = (start_idx + 0 < vec.size()) ? vec(start_idx + 0) : 0.0;
    debug_msg.y = (start_idx + 1 < vec.size()) ? vec(start_idx + 1) : 0.0;
    debug_msg.z = (start_idx + 2 < vec.size()) ? vec(start_idx + 2) : 0.0;
    return debug_msg;
}

void RSoftLinkSimulatorNode::addGaussianNoise(Eigen::VectorXd& state) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::normal_distribution<double> noise_dist(0.0, noise_std_);
    
    for (int i = 0; i < state.size(); ++i) {
        state(i) += noise_dist(gen);
    }
}

void RSoftLinkSimulatorNode::clampState(Eigen::VectorXd& state) {
    // Clamp positions
    for (int i = 0; i < ndof_; ++i) {
        state(i) = std::max(q_min_(i), std::min(q_max_(i), state(i)));
    }
    
    // Clamp velocities
    for (int i = 0; i < ndof_; ++i) {
        state(i + ndof_) = std::max(qdot_min_(i), std::min(qdot_max_(i), state(i + ndof_)));
    }
}

void RSoftLinkSimulatorNode::run() {
    ROS_INFO("RSoftLink Simulator running...");
    ROS_INFO("Publishing states at %.1f Hz and calling NMPC service", simulation_rate_hz_);
    ros::spin();
}

} // namespace soft_crocoddyl_ros

// Main function
int main(int argc, char** argv) {
    ros::init(argc, argv, "rsoft_link_simulator_node");
    ros::NodeHandle nh("~");
    
    try {
        soft_crocoddyl_ros::RSoftLinkSimulatorNode simulator(nh);
        simulator.run();
    } catch (const std::exception& e) {
        ROS_FATAL("RSoftLink Simulator Node failed: %s", e.what());
        return 1;
    }
    
    return 0;
}