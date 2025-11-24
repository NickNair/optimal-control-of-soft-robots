#!/usr/bin/env python3

import rospy
import numpy as np
from sensor_msgs.msg import JointState
from std_msgs.msg import Float64MultiArray

class TestJointStatePublisher:
    def __init__(self):
        rospy.init_node('test_joint_state_publisher')
        
        # Parameters
        self.ndof = rospy.get_param('~ndof', 4)
        self.rate_hz = rospy.get_param('~rate', 100)  # 100 Hz
        self.random_mode = rospy.get_param('~random_mode', True)  # Enable random states
        
        # Publishers and subscribers
        self.joint_state_pub = rospy.Publisher('/joint_states', JointState, queue_size=1)
        self.control_sub = rospy.Subscriber('/nmpc_control_command', Float64MultiArray, self.control_callback)
        
        # Initialize state
        self.q = np.zeros(self.ndof)
        self.q[0] = np.pi  # Initial configuration similar to example
        self.qdot = np.zeros(self.ndof)
        self.u = np.zeros(1)  # Control input
        
        # Random state parameters
        self.q_limits = rospy.get_param('~q_limits', [-np.pi, np.pi])  # Joint position limits
        self.qdot_limits = rospy.get_param('~qdot_limits', [-2.0, 2.0])  # Joint velocity limits
        self.noise_scale = rospy.get_param('~noise_scale', 0.1)  # Noise level for random walk
        
        self.dt = 1.0 / self.rate_hz
        
        rospy.loginfo(f"Test joint state publisher initialized with {self.ndof} DOF at {self.rate_hz} Hz")
        rospy.loginfo(f"Random mode: {self.random_mode}, q_limits: {self.q_limits}, qdot_limits: {self.qdot_limits}")
        
    def control_callback(self, msg):
        """Receive control input from NMPC controller"""
        if len(msg.data) > 0:
            self.u[0] = msg.data[0]
            rospy.loginfo_throttle(1.0, f"Received control: {self.u[0]:.4f}")
    
    def update_states(self):
        """Update joint states - either random or simple dynamics"""
        if self.random_mode:
            self.random_states()
        else:
            self.simple_dynamics()
    
    def random_states(self):
        """Generate random joint states within bounds"""
        # Random walk for positions with bounds
        q_noise = np.random.normal(0, self.noise_scale, self.ndof)
        self.q += q_noise * self.dt
        
        # Clamp positions within limits
        self.q = np.clip(self.q, self.q_limits[0], self.q_limits[1])
        
        # Random velocities within limits
        self.qdot = np.random.uniform(self.qdot_limits[0], self.qdot_limits[1], self.ndof)
        
        # Add some correlation between joints for more realistic motion
        if self.ndof > 1:
            # Make adjacent joints somewhat correlated
            for i in range(1, self.ndof):
                correlation = 0.3 * self.qdot[i-1]
                self.qdot[i] += correlation
                self.qdot[i] = np.clip(self.qdot[i], self.qdot_limits[0], self.qdot_limits[1])
    
    def simple_dynamics(self):
        """Simple single integrator dynamics for testing"""
        # Very simple dynamics: q[1] is controlled directly, others are coupled
        self.qdot[0] = self.qdot[1] 
        self.qdot[1] = self.u[0]  # Control affects second joint velocity
        if self.ndof > 2:
            self.qdot[2] = 40 * self.qdot[1]  # Coupling
        if self.ndof > 3:
            self.qdot[3] = 5 * self.qdot[1]  # More coupling
        
        # Integrate positions
        self.q += self.qdot * self.dt
        
    def publish_joint_states(self):
        """Publish current joint states"""
        msg = JointState()
        msg.header.stamp = rospy.Time.now()
        msg.header.frame_id = "base_link"
        
        # Joint names
        msg.name = [f"joint_{i+1}" for i in range(self.ndof)]
        
        # Joint values
        msg.position = self.q.tolist()
        msg.velocity = self.qdot.tolist()
        msg.effort = [0.0] * self.ndof  # No effort feedback in this test
        
        self.joint_state_pub.publish(msg)
    
    def run(self):
        """Main loop"""
        rate = rospy.Rate(self.rate_hz)
        
        while not rospy.is_shutdown():
            # Update states (random or dynamics)
            self.update_states()
            
            # Publish joint states
            self.publish_joint_states()
            
            # Log state periodically
            if rospy.Time.now().to_sec() % 1.0 < self.dt:
                mode_str = "Random" if self.random_mode else "Dynamics"
                rospy.loginfo(f"[{mode_str}] State: q={self.q.round(3)}, qdot={self.qdot.round(3)}, u={self.u}")
            
            rate.sleep()

if __name__ == '__main__':
    try:
        publisher = TestJointStatePublisher()
        publisher.run()
    except rospy.ROSInterruptException:
        pass