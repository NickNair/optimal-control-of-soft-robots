import matplotlib.pyplot as plt
import matplotlib.animation as animation
import pandas as pd
import numpy as np

# Load trajectory
df = pd.read_csv("trajectory.csv")

# --- Plot Trajectories ---
plt.figure(figsize=(10, 6))

plt.subplot(3, 1, 1)
plt.plot(df["t"], df["theta"], label="theta")
plt.ylabel("Theta [rad]")
plt.grid()

plt.subplot(3, 1, 2)
plt.plot(df["t"], df["theta_dot"], label="theta_dot", color='orange')
plt.ylabel("Theta dot [rad/s]")
plt.grid()

plt.subplot(3, 1, 3)
plt.plot(df["t"][:-1], df["u"][:-1], label="u", color='green')
plt.xlabel("Time [s]")
plt.ylabel("Torque [Nm]")
plt.grid()

plt.tight_layout()
plt.show()

# --- Animation of the Pendulum ---
# Assume length = 1.0m
l = 1.0
theta = df["theta"].values
x = l * np.sin(theta)
y = -l * np.cos(theta)

fig, ax = plt.subplots()
ax.set_aspect('equal')
ax.set_xlim(-1.2, 1.2)
ax.set_ylim(-1.2, 1.2)
line, = ax.plot([], [], 'o-', lw=3)

def update(i):
    line.set_data([0, x[i]], [0, y[i]])
    return line,

ani = animation.FuncAnimation(fig, update, frames=len(theta), interval=30, blit=True)
plt.title("Pendulum Animation")
plt.show()
