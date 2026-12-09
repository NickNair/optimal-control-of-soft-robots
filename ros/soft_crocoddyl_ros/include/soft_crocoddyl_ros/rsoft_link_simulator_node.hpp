#ifndef SOFT_CROCODDYL_ROS_RSOFT_LINK_SIMULATOR_NODE_HPP_
#define SOFT_CROCODDYL_ROS_RSOFT_LINK_SIMULATOR_NODE_HPP_

#include <ros/ros.h>
#include <sensor_msgs/JointState.h>
#include <std_msgs/Float64MultiArray.h>
#include <geometry_msgs/Vector3.h>
#include <soft_crocoddyl_ros/NMPCControl.h>

#include "soft_crocoddyl_ros/action_model_r_soft_link.hpp"

#include <Eigen/Dense>
#include <memory>

namespace soft_crocoddyl_ros {

class RSoftLinkSimulatorNode {
public:
    explicit RSoftLinkSimulatorNode(ros::NodeHandle& nh);
    ~RSoftLinkSimulatorNode() = default;

    void run();

private:
    // ROS related
    ros::NodeHandle nh_;
    ros::ServiceClient nmpc_client_;
    ros::Publisher joint_state_pub_;
    ros::Publisher state_debug_pub_;
    ros::Timer simulation_timer_;
    
    // Simulation state
    Eigen::VectorXd current_state_;  // [q, qdot]
    Eigen::VectorXd current_control_;
    bool control_received_;
    
    // Simulation parameters
    int ndof_;
    double dt_sim_;
    double simulation_rate_hz_;
    bool add_noise_;
    double noise_std_;
    
    // RSoftLink dynamics model
    std::unique_ptr<crocoddyl::ActionModelRSoftLinkTpl<double>> dynamics_model_;
    crocoddyl::RSoftLinkParams<double> params_;
    boost::shared_ptr<crocoddyl::ActionDataAbstractTpl<double>> model_data_;
    
    // Initial conditions
    Eigen::VectorXd initial_state_;
    bool reset_on_startup_;
    
    // Methods
    void simulationTimerCallback(const ros::TimerEvent& event);
    void initializeParameters();
    void initializeRSoftLinkModel();
    void stepDynamics();
    void publishJointState();
    void publishDebugInfo();
    void resetSimulation();
    Eigen::VectorXd callNMPCService(const Eigen::VectorXd& state);
    
    // Utility functions
    sensor_msgs::JointState createJointStateMsg();
    geometry_msgs::Vector3 createDebugVector(const Eigen::VectorXd& vec, int start_idx);
    void addGaussianNoise(Eigen::VectorXd& state);
    void clampState(Eigen::VectorXd& state);
    
    // Safety limits
    Eigen::VectorXd q_min_, q_max_;
    Eigen::VectorXd qdot_min_, qdot_max_;
};

} // namespace soft_crocoddyl_ros

#endif // SOFT_CROCODDYL_ROS_RSOFT_LINK_SIMULATOR_NODE_HPP_