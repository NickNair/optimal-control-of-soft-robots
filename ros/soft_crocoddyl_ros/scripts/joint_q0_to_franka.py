#!/usr/bin/env python3
import rospy
import math
import numpy as np
from sensor_msgs.msg import JointState
from std_msgs.msg import Float64

JOINT_NAMES = [
    "panda_joint1", "panda_joint2", "panda_joint3", "panda_joint4",
    "panda_joint5", "panda_joint6", "panda_joint7"
]

# Panda joint position limits (rad) for safety
PANDA_MIN = -2.8973
PANDA_MAX = 2.8973

class JointQ0ToFrankaMapper:
    def __init__(self):
        rospy.init_node("joint_q0_to_franka_mapper", anonymous=True)
        
        # Parameters
        self.target_joint_idx = rospy.get_param("~target_joint", 5)  # panda_joint6 by default (0-indexed: joint5)
        self.q0_min = rospy.get_param("~q0_min", -3.14)  # Expected range of q0 from soft robot
        self.q0_max = rospy.get_param("~q0_max", 3.14)
        self.clamp_limits = rospy.get_param("~clamp_limits", True)
        
        self.init_q = None  # initial joint state
        self.latest_q0 = 0.0
        
        # Subscribers
        rospy.Subscriber("/franka_state_controller/joint_states",
                         JointState, self._js_cb, queue_size=1)
        rospy.Subscriber("joint_q0", Float64, self._q0_cb, queue_size=1)
        
        # Publisher
        self.pub = rospy.Publisher("/equilibrium_configuration",
                                   JointState, queue_size=10)
        
        rospy.loginfo(f"Joint Q0 to Franka Mapper initialized")
        rospy.loginfo(f"Target joint: {JOINT_NAMES[self.target_joint_idx]} (index {self.target_joint_idx})")
        rospy.loginfo(f"Q0 range: [{self.q0_min:.3f}, {self.q0_max:.3f}] -> Franka range: [{PANDA_MIN:.3f}, {PANDA_MAX:.3f}]")

    def _clamp(self, val):
        """Clamp value to Franka joint limits"""
        return max(PANDA_MIN, min(PANDA_MAX, val))

    def _js_cb(self, msg):
        """Callback for joint states - capture initial configuration"""
        if len(msg.position) >= 7 and self.init_q is None:
            self.init_q = list(msg.position[:7])
            rospy.loginfo("Captured initial joints: {}".format(
                ["{:.3f}".format(v) for v in self.init_q]))

    def _q0_cb(self, msg):
        """Callback for joint_q0 topic"""
        self.latest_q0 = msg.data
        self._publish_mapped_joint()

    def _linear_map(self, q0_value):
        """Linear mapping from q0 range to Franka joint limits"""
        # Map from [q0_min, q0_max] to [PANDA_MIN, PANDA_MAX]
        normalized = (q0_value - self.q0_min) / (self.q0_max - self.q0_min)
        mapped = PANDA_MIN + normalized * (PANDA_MAX - PANDA_MIN)
        
        if self.clamp_limits:
            mapped = self._clamp(mapped)
            
        return mapped

    def _publish_mapped_joint(self):
        """Publish the mapped joint configuration"""
        if self.init_q is None:
            rospy.logwarn_throttle(5.0, "Waiting for initial joint state...")
            return
            
        # Map q0 to target joint angle
        mapped_angle = self._linear_map(self.latest_q0)
        
        # Create joint state message
        q_des = self.init_q[:]  # copy initial positions
        q_des[self.target_joint_idx] = float(mapped_angle)  # overwrite target joint
        
        msg = JointState()
        msg.header.stamp = rospy.Time.now()
        msg.name = JOINT_NAMES
        msg.position = q_des
        self.pub.publish(msg)
        
        rospy.logdebug(f"Q0: {self.latest_q0:.4f} -> {JOINT_NAMES[self.target_joint_idx]}: {mapped_angle:.4f}")

    def run(self):
        """Main loop"""
        rospy.loginfo("Joint Q0 to Franka Mapper running...")
        rospy.loginfo("Listening to /joint_q0 and publishing to /equilibrium_configuration")
        
        rate = rospy.Rate(50)  # 50 Hz
        
        while not rospy.is_shutdown():
            rate.sleep()

if __name__ == "__main__":
    try:
        JointQ0ToFrankaMapper().run()
    except rospy.ROSInterruptException:
        pass