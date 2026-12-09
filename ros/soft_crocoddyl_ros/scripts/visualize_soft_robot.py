#!/usr/bin/env python3
import rospy
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from std_msgs.msg import Float64MultiArray
from geometry_msgs.msg import Pose
from dynamic_manipulation_dlo.msg import MarkerRigidBodyPoses
from mocap_optitrack_client_ros1.msg import MarkerArray, Marker, RigidBodyArray
from scipy.spatial.transform import Rotation as R
import matplotlib.animation as animation
import matplotlib as mpl

import csv
import copy
import os

# ========== Helper Math Functions ==========

paused_ = False

def B_LegendrePolynomial(X, Bdof, Bodr):
    # Transform X from [0, 1] to [-1, 1]
    x = 2.0 * X - 1.0

    Bdof = np.array(Bdof, dtype=int).reshape(6)
    Bodr = np.array(Bodr, dtype=int).reshape(6)

    # Compute total degrees of freedom
    dof = int(np.sum(Bdof * (Bodr + 1)))
    B = np.zeros((6, dof))

    k = 0
    for i in range(6):
        n_terms = Bdof[i] * (Bodr[i] + 1)
        if n_terms == 0:
            continue

        P0 = 1.0
        P1 = x

        for j in range(1, n_terms + 1):
            if j == 1:
                B[i, k] = P0
            elif j == 2:
                B[i, k] = P1
            else:
                n = j - 2
                P1t = P1
                P1 = ((2 * n + 1) * x * P1 - n * P0) / (n + 1)
                P0 = P1t
                B[i, k] = P1
            k += 1

    return B


def hat(x):
    v = np.zeros((4,4))
    v[0:3,0:3] = np.array([[0, -x[2], x[1]],
                            [x[2], 0, -x[0]],
                            [-x[1], x[0], 0]])
    v[0:3,3] = x[3:6]
    return v

def adj_xi(xi):
    omega = xi[0:3]
    v = xi[3:6]
    omega_hat = np.array([[0, -omega[2], omega[1]],
                          [omega[2], 0, -omega[0]],
                          [-omega[1], omega[0], 0]])
    v_hat = np.array([[0, -v[2], v[1]],
                      [v[2], 0, -v[0]],
                      [-v[1], v[0], 0]])
    adj = np.zeros((6,6))
    adj[0:3,0:3] = omega_hat
    adj[3:6,3:6] = omega_hat
    adj[3:6,0:3] = v_hat
    return adj

def quat_to_rot(qx, qy, qz, qw):
    """Quaternion -> Rotation matrix."""
    return np.array([
        [1 - 2*(qy**2 + qz**2),  2*(qx*qy - qz*qw),    2*(qx*qz + qy*qw)],
        [2*(qx*qy + qz*qw),      1 - 2*(qx**2 + qz**2), 2*(qy*qz - qx*qw)],
        [2*(qx*qz - qy*qw),      2*(qy*qz + qx*qw),    1 - 2*(qx**2 + qy**2)]
    ])

# ========== Magnus Expansion ==========
def Magnus(h, X, prop, q, q_dot):
    B_Z1 = prop["B"](X + (h/prop["L"]) * (0.5 - np.sqrt(3)/6))
    B_Z2 = prop["B"](X + (h/prop["L"]) * (0.5 + np.sqrt(3)/6))
    xi1 = B_Z1 @ q + prop["xi_star"]
    xi2 = B_Z2 @ q + prop["xi_star"]
    xi1d = B_Z1 @ q_dot
    xi2d = B_Z2 @ q_dot
    ad_xi1_xi2 = adj_xi(xi1) @ xi2
    omega = (h/2) * (xi1 + xi2) + (np.sqrt(3)*(h**2)/12) * ad_xi1_xi2
    omegad = (h/2) * (xi1d + xi2d) + (np.sqrt(3)*(h**2)/12) * (adj_xi(xi1) @ xi2d - adj_xi(xi2) @ xi1d)
    Z_h = (h/2) * (B_Z1 + B_Z2) + (np.sqrt(3)*(h**2)/12) * (adj_xi(xi1) @ B_Z2 - adj_xi(xi2) @ B_Z1)
    return omega, omegad, Z_h

# ========== Exponential Map ==========
def exp_map_T_map_d(Omega, Omegad):
    k = Omega[0:3]
    theta = np.linalg.norm(k)
    kd = Omegad[0:3]
    thetad = (kd @ k) / theta if theta > 1e-9 else 0.0
    Omegahat = hat(Omega)
    adjOmega = adj_xi(Omega)
    adjOmegad = adj_xi(Omegad)
    if theta <= 1e-6:
        g = np.eye(4) + Omegahat
        Tg = np.eye(6) + 0.5 * adjOmega
        Tgd = 0.5 * adjOmegad
    else:
        Omegahatp2 = Omegahat @ Omegahat
        Omegahatp3 = Omegahatp2 @ Omegahat
        adjOmegap2 = adjOmega @ adjOmega
        adjOmegap3 = adjOmegap2 @ adjOmega
        adjOmegap4 = adjOmegap3 @ adjOmega
        adjOmegad2 = adjOmegad @ adjOmega + adjOmega @ adjOmegad
        adjOmegad3 = adjOmegad2 @ adjOmega + adjOmegap2 @ adjOmegad
        adjOmegad4 = adjOmegad3 @ adjOmega + adjOmegap3 @ adjOmegad
        tp2 = theta**2
        tp3 = tp2 * theta
        tp4 = tp3 * theta
        tp5 = tp4 * theta
        tp6 = tp5 * theta
        sintheta = np.sin(theta)
        costheta = np.cos(theta)
        t1 = theta * sintheta
        t2 = theta * costheta
        t3 = -8 + (8 - tp2) * costheta + 5 * t1
        t4 = -8 * theta + (15 - tp2) * sintheta - 7 * t2
        t5 = (4 - 4*costheta - t1) / (2*tp2)
        t6 = (4*theta - 5*sintheta + t2) / (2*tp3)
        t7 = (2 - 2*costheta - t1) / (2*tp4)
        t8 = (2*theta - 3*sintheta + t2) / (2*tp5)
        g = np.eye(4) + Omegahat + ((1 - costheta)/tp2) * Omegahatp2 + ((theta - sintheta)/tp3) * Omegahatp3
        Tg = np.eye(6) + t5 * adjOmega + t6 * adjOmegap2 + t7 * adjOmegap3 + t8 * adjOmegap4
        Tgd = (thetad * t3 / (2*tp3)) * adjOmega + t5 * adjOmegad + \
              (thetad * t4 / (2*tp4)) * adjOmegap2 + t6 * adjOmegad2 + \
              (thetad * t3 / (2*tp5)) * adjOmegap3 + t7 * adjOmegad3 + \
              (thetad * t4 / (2*tp6)) * adjOmegap4 + t8 * adjOmegad4
    return g, Tg, Tgd

# ========== FK ==========
def FK(q, prop):
    L = prop["L"]
    h = prop["h"]
    X = 0
    ns = int(np.floor(L / h))
    positions = np.zeros((4, ns))
    positions[:, 0] = [0, 0, 0, 1]
    g = prop["g_X_init"].copy()
    theta = np.linspace(0, 2*np.pi, 10)
    r = prop["r"]
    X_patch, Y_patch, Z_patch = [], [], []
    pos_here = g @ np.vstack((np.zeros(10), r*np.sin(theta), r*np.cos(theta), np.ones(10)))
    X_patch.append(pos_here[0, :])
    Y_patch.append(pos_here[1, :])
    Z_patch.append(pos_here[2, :])
    marker_position = []
    for i in range(1, ns):
        omega, omegad, _ = Magnus(h, X/prop["L"], prop, q, np.zeros_like(q))
        g_h, _, _ = exp_map_T_map_d(omega, omega)
        g = g @ g_h
        positions[:, i] = g @ positions[:, 0]
        if i in [25 ,43 ,50 ,59]:
            pos = g @ np.array([[0],[0],[-0.025],[1]])
            marker_position.append( pos[0:3])
        X += h
        pos_here = g @ np.vstack((np.zeros(10), r*np.sin(theta), r*np.cos(theta), np.ones(10)))
        X_patch.append(pos_here[0, :])
        Y_patch.append(pos_here[1, :])
        Z_patch.append(pos_here[2, :])
    return positions, np.array(X_patch).T, np.array(Y_patch).T, np.array(Z_patch).T, g, marker_position

# ========== Plotting ==========
def plot_robot(ax, q, prop):
    ax.clear()
    ax.set_position([0, 0, 1, 1])        # left, bottom, width, height in figure coords
    ax.set_box_aspect((1, 1, 1))         # or (x,y,z) data aspect you want
    ax.margins(0)
    
    _, X_patch, Y_patch, Z_patch, _, marker_position= FK(q, prop)

    base_pos = prop["g_X_init"][:3, 3]  # (x, y, z) of rigid body
    bx, by, bz = base_pos

    # Build surface faces
    faces = []
    for i in range(X_patch.shape[1] - 1):
        for j in range(X_patch.shape[0]):
            jp1 = (j + 1) % X_patch.shape[0]
            v1 = [X_patch[j, i], Y_patch[j, i], Z_patch[j, i]]
            v2 = [X_patch[jp1, i], Y_patch[jp1, i], Z_patch[jp1, i]]
            v3 = [X_patch[jp1, i + 1], Y_patch[jp1, i + 1], Z_patch[jp1, i + 1]]
            v4 = [X_patch[j, i + 1], Y_patch[j, i + 1], Z_patch[j, i + 1]]
            faces.append([v1, v2, v3, v4])

    ax.add_collection3d(Poly3DCollection(faces, alpha=0.5, facecolor=(0, 0, 0.8)))

    # --- Draw markers ---
    if "marker_positions" in prop and len(prop["marker_positions"]) > 0:
        mpos = np.array(prop["marker_positions"])
        sc_meas = ax.scatter(mpos[:, 0], mpos[:, 1], mpos[:, 2], c='r', marker='o', s=30, label="Markers Measured")
        # Optionally label each marker with its ID
        if "marker_ids" in prop:
            for i, mid in enumerate(prop["marker_ids"]):
                ax.text(mpos[i, 0], mpos[i, 1], mpos[i, 2], str(mid), color='k')
    
    print(marker_position)
    mpos = np.array(marker_position)
    sc_pred = ax.scatter(mpos[:, 0], mpos[:, 1], mpos[:, 2], c='b', marker='x', s=30, label="Markers Estimated")

    handles = [h for h in [sc_meas, sc_pred] if h is not None]
    if handles:
        ax.legend(
                handles=handles,
                loc="upper right",
                bbox_to_anchor=(0.5, 0.3),
                bbox_transform=ax.transAxes,   # interpret anchor in axes [0,1]×[0,1]
                borderaxespad=0.2,
                frameon=True,
                fontsize=8
            )# Optionally label each marker with its ID


    # Rigid body frame from homogeneous transform in self.prop["T_"]
    if "T_" in prop and prop["T_"] is not None:
        T = np.asarray(prop["T_"])
        if T.shape != (4, 4):
            raise ValueError(f"Expected self.prop['T_'] to be 4x4, got {T.shape}")

        R_mat = T[:3, :3]      # Rotation matrix
        origin = T[:3, 3]      # Translation vector (frame origin in world coords)

        scale = 0.1
        for axis_vec, color, label in zip(R_mat.T, ['r', 'g', 'b'], ['X', 'Y', 'Z']):
            end = origin + scale * axis_vec
            ax.plot([origin[0], end[0]],
                        [origin[1], end[1]],
                        [origin[2], end[2]],
                        color=color, linewidth=2)
            ax.text(end[0], end[1], end[2], label, color=color, fontsize=8)

    # Center view on base position with fixed window size
    span = 0.5
    # ax.set_xlim([bx - span, bx + span])
    # ax.set_ylim([by , by ])
    ax.set_zlim([bz - span, bz ])

    # Make axis scales equal (like MATLAB's axis equal)
    def set_axes_equal(ax):
        x_limits = ax.get_xlim3d()
        y_limits = ax.get_ylim3d()
        z_limits = ax.get_zlim3d()

        x_range = abs(x_limits[1] - x_limits[0])
        x_middle = np.mean(x_limits)
        y_range = abs(y_limits[1] - y_limits[0])
        y_middle = np.mean(y_limits)
        z_range = abs(z_limits[1] - z_limits[0])
        z_middle = np.mean(z_limits)

        plot_radius = 0.5 * max([x_range, y_range, z_range])

        ax.set_xlim3d([x_middle - plot_radius, 0.7])
        ax.set_ylim3d([y_middle - plot_radius, y_middle + plot_radius])
        ax.set_zlim3d([z_middle - plot_radius, z_middle + plot_radius])

    set_axes_equal(ax)

    

    ax.set_xlabel("X-axis")
    ax.set_ylabel("Y-axis")
    ax.set_zlabel("Z-axis")
    # ax.set_title("Soft Robot Shape")
    # --- View selection ---

    def on_key(event):
        global view_mode, exit_program, azim_, paused_
        if event.key == 'q':
            exit_program = True
            plt.close('all')
            import sys
            sys.exit(0)
        elif event.key == '1':
            view_mode = "3d"
            azim_ = -180
        elif event.key == '2':
            view_mode = "xz"
        elif event.key == '3':
            view_mode = "xy"
        elif event.key == '7':
            azim_ = 0
        elif event.key == '8':
            azim_ = -10
        elif event.key == '6':
            azim_ = 10
        elif event.key == '9':
            azim_ = -20
        elif event.key == '5':
            azim_ = 20
        elif event.key == '0':
            azim_ = -30
        elif event.key == '4':
            azim_ = 30
        elif event.key in (' ', 'space'):
            paused_ = not paused_

    
    if paused_:
        ax.text2D(
                0.02, 0.95, 'PAUSED  [space]',
                transform=ax.transAxes,
                color='red', fontsize=12,
                bbox=dict(facecolor='white', alpha=0.7, edgecolor='none')
            )


    
    try : 
        if view_mode == "3d":
            ax.view_init(elev=30, azim=azim_+45)
        elif view_mode == "xz":
            ax.view_init(elev=0, azim=-90)
            ax.set_ylabel("")
        elif view_mode == "xy":
            ax.view_init(elev=90, azim=-90)  
    except:
        ax.view_init(elev=30, azim=45)

    

    ax.figure.canvas.mpl_connect('key_press_event', on_key)
    # ax.view_init(elev=30, azim=45)


# ========== ROS Node ==========
class SoftRobotPlotNode:
    def __init__(self):
        rospy.init_node("soft_robot_plot_node", anonymous=True)
        Bdof = [0, 1, 0, 0, 0, 0]  # example flags
        Bodr = [0, 2, 0, 0, 0, 0]  # example orders
        self.prop = {
            "L": 0.60,
            "h": 0.01,
            "r": 0.007,
            "ndof": 3,
            "B": lambda X: B_LegendrePolynomial(X, Bdof, Bodr),
            "xi_star": np.array([0, 0, 0, 1, 0, 0]),
            "g_X_init": np.eye(4)
        }
        self.q = np.zeros(self.prop["ndof"])
        rospy.Subscriber("/ik_solution", Float64MultiArray, self.callback_q)
        rospy.Subscriber("/tracked_marker_topic", MarkerRigidBodyPoses, self.callback_marker)
        plt.ion()
        self.fig = plt.figure(figsize=(8, 6))
        self.fig, self.ax = plt.subplots(figsize=(7, 6), dpi=150)
        self.ax = self.fig.add_subplot(111, projection='3d')
        self.prop["T_"] = np.eye(4)
        self.paused = False


        # --- CSV logging setup ---
        self.csv_path = "./markers_and_T.csv"
        self._csv_file = None
        self._csv_writer = None
        self._n_markers_header = None
        self._csv_initialized = False   # header written once
        rospy.on_shutdown(self._close_csv)

    # ---------- CSV helpers ----------
    def _open_csv_if_needed(self, n_markers_hint: int):
        """Open CSV if never opened, or reopen if closed. Header written only once."""
        # Already open & usable?
        if self._csv_writer is not None and self._csv_file is not None and not self._csv_file.closed:
            return

        os.makedirs(os.path.dirname(self.csv_path), exist_ok=True)
        mode = "a" if self._csv_initialized else "w"
        self._csv_file = open(self.csv_path, mode, newline="")
        self._csv_writer = csv.writer(self._csv_file)

        if not self._csv_initialized:
            # First time: write header
            self._n_markers_header = int(n_markers_hint)
            header = (["stamp"] +
                      [f"m{i+1}_{ax}" for i in range(self._n_markers_header) for ax in ("x", "y", "z")] +
                      [f"T{r}{c}" for r in range(4) for c in range(4)] +
                      ["q0"] + 
                      [f"q{r}" for r in range(1,self.prop["ndof"]+1)])
            self._csv_writer.writerow(header)
            self._csv_file.flush()
            self._csv_initialized = True
            rospy.loginfo(f"[CSV] Writing to {self.csv_path} with {self._n_markers_header} markers.")
        else:
            rospy.loginfo(f"[CSV] Reopened {self.csv_path} for appending.")

    def _write_csv_row(self, stamp: float, markers_np: np.ndarray, T_np: np.ndarray, q0 : float, q : np.ndarray):
        # If ROS is shutting down, skip writes to avoid race with on_shutdown()
        if rospy.is_shutdown():
            return

        self._open_csv_if_needed(markers_np.shape[0])

        # Keep rectangular CSV: if marker count changes later, skip the row
        if markers_np.shape[0] != self._n_markers_header:
            rospy.logwarn_once(f"[CSV] Marker count changed "
                               f"{self._n_markers_header}→{markers_np.shape[0]} (row skipped).")
            return

        row = [float(stamp)] + markers_np.reshape(-1).tolist() + T_np.reshape(-1).tolist() + [float(q0)] + q.reshape(-1).tolist()
        try:
            self._csv_writer.writerow(row)
            self._csv_file.flush()
        except ValueError as e:
            # File may have been closed between check and write (shutdown race). Reopen once and retry.
            rospy.logwarn(f"[CSV] Writer error ({e}); attempting reopen once.")
            self._csv_writer = None
            self._open_csv_if_needed(markers_np.shape[0])
            self._csv_writer.writerow(row)
            self._csv_file.flush()

    def _close_csv(self):
        if self._csv_file is not None and not self._csv_file.closed:
            try:
                self._csv_file.flush()
                self._csv_file.close()
                rospy.loginfo(f"[CSV] Closed {self.csv_path}")
            except Exception:
                pass
        # allow callbacks to reopen later if they still arrive
        self._csv_writer = None

    # ---------- Callbacks ----------
    def callback_q(self, msg):
        self.q = np.array(msg.data) 

    def callback_marker(self, msg):
        if True:
            g_offset = np.array([
                [1, 0, 0, 0.035],
                [0, 1, 0, 0.0],
                [0, 0, 1, -0.09],
                [0, 0, 0, 1.0]
            ])
            g_offset_2_ = np.array([
                [0, -1, 0, 0.0],
                [1,  0, 0, 0.0],
                [0,  0, 1, 0.0],
                [0,  0, 0, 1.0]
            ])
            pos = msg.rigid_body_pose.position
            ori = np.array([
                    msg.rigid_body_pose.orientation.x,
                    msg.rigid_body_pose.orientation.y,
                    msg.rigid_body_pose.orientation.z,
                    msg.rigid_body_pose.orientation.w
                ])
            # SciPy compatibility: prefer as_matrix(); fall back to as_dcm() if older SciPy
            try:
                R_mat = R.from_quat(ori).as_matrix()
            except AttributeError:
                R_mat = R.from_quat(ori).as_dcm()

            roll, pitch, yaw = R.from_dcm(R_mat).as_euler('xyz', degrees=True)
            self.q0 = roll * np.pi/180.0

            T = np.eye(4)
            T[:3, :3] = R_mat
            T[:3, 3] = [pos.x, pos.y, pos.z]
            self.prop["T_"] = T 
            self.prop["g_X_init"] = T  @ g_offset @ g_offset_2_

        # --- Marker poses ---
        marker_positions = []
        marker_ids = []
        for pose, mid in zip(msg.marker_poses.poses, msg.marker_ids):
            mpos = pose.position
            marker_positions.append([mpos.x, mpos.y, mpos.z])
            marker_ids.append(mid)

        self.prop["marker_positions"] = np.array(marker_positions)  # Nx3 array
        self.prop["marker_ids"] = np.array(marker_ids)    

        # Debug prints (your requested format)
   

        # Timestamp: prefer message header if present, else ROS time now
        stamp = getattr(getattr(msg, "header", None), "stamp", None)
        stamp = stamp.to_sec() if stamp else rospy.Time.now().to_sec()

        # Write to CSV
        self._write_csv_row(stamp,
                            self.prop["marker_positions"].astype(float),
                            self.prop["g_X_init"].astype(float),
                            self.q0,
                            self.q.astype(float))

    # def spin(self):
    #     rate = rospy.Rate(10)
    #     q_snap = None
    #     prop_snap = None
    #     # ax_snap = self.ax
    #     while not rospy.is_shutdown():
    #         global paused_
    #         print(paused_)
    #         if not paused_:
    #             plot_robot(self.ax, self.q, self.prop)
    #             q_snap   = np.array(self.q, copy=True)   # or self.q.copy()
    #             prop_snap = copy.deepcopy(self.prop)     # deep copy dict + arrays
    #             ax_snap  = self.ax
    #         else :
    #             plot_robot(ax_snap, q_snap, prop_snap)
    #         plt.draw()
    #         plt.pause(0.001)
    #         rate.sleep()

    def spin(self):
        rate = rospy.Rate(1000)
        q_snap = None
        prop_snap = None

        fps = 3.6
        mp4_path = "./soft_robot_animation.mp4"

        # (Optional) Tell Matplotlib where ffmpeg is, if not on PATH:
        # mpl.rcParams["animation.ffmpeg_path"] = "/usr/bin/ffmpeg"

        # Use a broadly-supported encoder + pixel format
        Writer = animation.FFMpegWriter
        writer = Writer(
            fps=fps,
            codec="mpeg4",               # more likely to exist than libx264 on some systems
            bitrate=1800,
            metadata={
                "title": "Soft Robot Animation",
                "artist": "ROS+Matplotlib",
                "comment": "Auto-recorded",
            },
            extra_args=[
                "-pix_fmt", "yuv420p",   # crucial for compatibility
                "-movflags", "+faststart"
            ],
        )

        try:
            with writer.saving(self.fig, mp4_path, dpi=150):
                while not rospy.is_shutdown():
                    global paused_
                    if not paused_:
                        plot_robot(self.ax, self.q, self.prop)
                        q_snap    = np.array(self.q, copy=True)
                        prop_snap = copy.deepcopy(self.prop)
                        ax_snap   = self.ax
                    else:
                        plot_robot(ax_snap, q_snap, prop_snap)

                    self.fig.canvas.draw_idle()
                    self.fig.canvas.flush_events()
                    writer.grab_frame()

                    # plt.pause(0.00001)
                    rate.sleep()
        except Exception as e:
            rospy.logerr(f"Video recording failed: {e}")
        finally:
            rospy.loginfo(f"Saved animation to {mp4_path}")


if __name__ == "__main__":
    node = SoftRobotPlotNode()
    node.spin()
