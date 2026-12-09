# soft_crocoddyl_ros

ROS 1 (Noetic) package for the hardware experiment in Sec. V of the paper: a Franka Emika
Panda swings up a 0.76 m cable. The cable is modelled as an R-SIP (revolute joint + soft
link, quadratic curvature, 3 + 1 DoF).

## Nodes

| Node | Role |
|---|---|
| `nmpc_controller_node` | Service `/nmpc_control` (`srv/NMPCControl.srv`): takes the current `q`, `q̇` and returns the NMPC torque. Also publishes `joint_q0`. Params: `ndof`, `dt_control`, `horizon_time`, `max_solver_iters` |
| `rsoft_link_simulator_node` | Simulates the R-SIP and calls the controller; publishes `/joint_states`. Params: `ndof`, `simulation_rate`, `add_noise`, `noise_std`, `reset_on_startup` |
| `scripts/joint_q0_to_franka.py` | Maps the controlled joint `q0` onto a Panda joint (`~target_joint`, default `panda_joint6`) |
| `scripts/combined_state_publisher.py` | Merges Franka joint and estimated cable states into one state vector |
| `scripts/test_joint_states.py` | Publishes synthetic joint states for testing |
| `scripts/visualize_soft_robot.py` | Live 3-D view of the cable from OptiTrack markers (needs the lab's `dynamic_manipulation_dlo` and `mocap_optitrack_client_ros1` messages) |

## Build and run

The package builds the soft-robot models from `cpp/` in this repository, so keep the whole
repository together. catkin only picks up `ros/soft_crocoddyl_ros` (the one `package.xml`).

```bash
cd ~/catkin_ws/src
git clone <this repository>            # or symlink an existing clone
cd .. && catkin build soft_crocoddyl_ros   # or catkin_make
source devel/setup.bash

roslaunch soft_crocoddyl_ros nmpc_with_simulator.launch   # closed loop in simulation
roslaunch soft_crocoddyl_ros nmpc_controller.launch       # controller only (hardware)
```

Dependencies: ROS Noetic, Eigen 3, Boost, and Crocoddyl 1.x/2.x or 3.x (`softrobot/compat.hpp`
selects `boost::` or `std::` smart pointers to match). If the package is not inside a full clone,
pass `-DSOFTROBOT_CPP_DIR=/path/to/repo/cpp`.
