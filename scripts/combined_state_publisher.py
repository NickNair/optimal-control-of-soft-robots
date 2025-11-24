#!/usr/bin/env python3
import rospy
import numpy as np
from sensor_msgs.msg import JointState
from std_msgs.msg import Float64MultiArray

class CombinedStatePublisher:
    def __init__(self):
        rospy.init_node("combined_state_publisher", anonymous=True)
        
        # Parameters
        self.joint_dof = rospy.get_param("~joint_dof", 1)  # Number of Franka joints to include (default: 1)
        self.soft_dof = rospy.get_param("~soft_dof", 4)    # Number of soft robot DOF
        self.publish_rate = rospy.get_param("~publish_rate", 50)  # Hz
        
        # State variables
        self.joint_q = np.zeros(self.joint_dof)
        self.joint_qdot = np.zeros(self.joint_dof)
        self.soft_q = np.zeros(self.soft_dof)
        self.soft_qdot = np.zeros(self.soft_dof)
        
        # Flags to track data reception
        self.joint_received = False
        self.soft_received = False
        
        # Subscribers
        rospy.Subscriber("/franka_state_controller/joint_states",
                         JointState, self._joint_cb, queue_size=1)
        rospy.Subscriber("/state_solution", 
                         Float64MultiArray, self._soft_cb, queue_size=1)
        
        # Publisher
        self.combined_pub = rospy.Publisher("/combined_state", 
                                          Float64MultiArray, queue_size=10)
        
        rospy.loginfo("Combined State Publisher initialized")
        rospy.loginfo(f"Expected state structure: [joint_q({self.joint_dof}), soft_q({self.soft_dof}), joint_qdot({self.joint_dof}), soft_qdot({self.soft_dof})]")
        rospy.loginfo(f"Total combined state size: {2 * (self.joint_dof + self.soft_dof)}")

    def _joint_cb(self, msg):
        """Callback for Franka joint states"""
        if len(msg.position) >= self.joint_dof and len(msg.velocity) >= self.joint_dof:
            # Take only the required number of joints (first N joints)
            self.joint_q = np.array(msg.position[:self.joint_dof])
            self.joint_qdot = np.array(msg.velocity[:self.joint_dof])
            self.joint_received = True
            
            rospy.logdebug(f"Joint state received: q={self.joint_q}, qdot={self.joint_qdot}")

    def _soft_cb(self, msg):
        """Callback for soft robot state from marker_ik_node"""
        expected_size = 2 * self.soft_dof  # [q, qdot]
        
        if len(msg.data) >= expected_size:
            # Extract q and qdot from the message
            # Format from marker_ik_node: [q(0..n-1), qdot(0..n-1)]
            self.soft_q = np.array(msg.data[:self.soft_dof])
            self.soft_qdot = np.array(msg.data[self.soft_dof:2*self.soft_dof])
            self.soft_received = True
            
            rospy.logdebug(f"Soft robot state received: q={self.soft_q}, qdot={self.soft_qdot}")
        else:
            rospy.logwarn_throttle(5.0, f"Received soft state with size {len(msg.data)}, expected at least {expected_size}")

    def _publish_combined_state(self):
        """Publish combined state as [joint_q; soft_q; joint_qdot; soft_qdot]"""
        if not (self.joint_received and self.soft_received):
            rospy.logwarn_throttle(5.0, f"Waiting for data: joint={self.joint_received}, soft={self.soft_received}")
            return
            
        # Construct combined state: [joint_q; soft_q; joint_qdot; soft_qdot]
        combined_state = np.concatenate([
            self.joint_q,      # Joint positions
            self.soft_q,       # Soft robot positions  
            self.joint_qdot,   # Joint velocities
            self.soft_qdot     # Soft robot velocities
        ])
        
        # Create and publish message
        msg = Float64MultiArray()
        msg.data = combined_state.tolist()
        self.combined_pub.publish(msg)
        
        rospy.logdebug(f"Published combined state (size {len(combined_state)}): {combined_state}")

    def run(self):
        """Main loop"""
        rospy.loginfo("Combined State Publisher running...")
        rospy.loginfo("Listening to /franka_state_controller/joint_states and /state_solution")
        rospy.loginfo("Publishing combined state to /combined_state")
        
        rate = rospy.Rate(self.publish_rate)
        
        while not rospy.is_shutdown():
            self._publish_combined_state()
            rate.sleep()

if __name__ == "__main__":
    try:
        CombinedStatePublisher().run()
    except rospy.ROSInterruptException:
        pass