#ifndef SOFT_CROCODDYL_ROS_NMPC_CONTROLLER_NODE_HPP_
#define SOFT_CROCODDYL_ROS_NMPC_CONTROLLER_NODE_HPP_

#include <ros/ros.h>
#include <std_msgs/Float64MultiArray.h>
#include <std_msgs/Float64.h>
#include <sensor_msgs/JointState.h>
#include <geometry_msgs/Twist.h>
#include <soft_crocoddyl_ros/NMPCControl.h>

#include "softrobot/action_model_r_soft_link.hpp"
#include "crocoddyl/core/solvers/fddp.hpp"
#include "crocoddyl/core/utils/timer.hpp"

#include <Eigen/Dense>
#include <memory>
#include <vector>

namespace soft_crocoddyl_ros {

class NMPCControllerNode {
public:
    explicit NMPCControllerNode(ros::NodeHandle& nh);
    ~NMPCControllerNode() = default;

    void run();

private:
    // ROS related
    ros::NodeHandle nh_;
    ros::ServiceServer nmpc_service_;
    ros::Publisher joint_q0_pub_;
    
    // State variables
    Eigen::VectorXd current_state_;
    bool state_received_;
    
    // NMPC parameters
    int ndof_;
    double dt_control_;
    double horizon_time_;
    std::size_t N_;  // horizon length
    int max_solver_iters_;
    
    // Crocoddyl objects
    softrobot::shared_ptr<crocoddyl::ActionModelRSoftLinkTpl<double>> running_model_;
    softrobot::shared_ptr<crocoddyl::ActionModelRSoftLinkTpl<double>> terminal_model_;
    softrobot::shared_ptr<crocoddyl::ShootingProblem> problem_;
    
    // Warm start trajectories
    std::vector<Eigen::VectorXd> xs_warmstart_;
    std::vector<Eigen::VectorXd> us_warmstart_;
    
    // Physical parameters
    crocoddyl::RSoftLinkParams<double> params_;
    Eigen::VectorXd running_weights_;
    Eigen::VectorXd terminal_weights_;
    Eigen::VectorXd u_min_, u_max_;
    
    // Methods
    bool nmpcControlCallback(soft_crocoddyl_ros::NMPCControl::Request& req,
                           soft_crocoddyl_ros::NMPCControl::Response& res);
    void initializeParameters();
    void initializeCrocoddylModels();
    void initializeWarmStart();
    Eigen::VectorXd solveNMPC(const Eigen::VectorXd& current_state);
    void updateWarmStart(const std::vector<Eigen::VectorXd>& xs, 
                        const std::vector<Eigen::VectorXd>& us,
                        const Eigen::VectorXd& current_state);
    
    // Utility functions
    Eigen::VectorXd jointStateToEigenVector(const sensor_msgs::JointState::ConstPtr& msg);
    std_msgs::Float64MultiArray eigenVectorToMsg(const Eigen::VectorXd& vec);
};

} // namespace soft_crocoddyl_ros

#endif // SOFT_CROCODDYL_ROS_NMPC_CONTROLLER_NODE_HPP_