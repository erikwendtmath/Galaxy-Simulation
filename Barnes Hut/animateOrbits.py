import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

# Load data
data = pd.read_csv("4mass_vel_verlet.csv")
#data = pd.read_csv("stormer_verlet_trajectory.csv")

# Identify times and number of bodies
times = sorted(data.t.unique())
num_bodies = data.id.max() + 1  # assuming ids are 0..N+1

# Mark which ids correspond to large masses
# separate the N normal bodies from the two big ones
N = num_bodies - 4
big_mass_ids = [N, N+1,N+2,N+3]

# Set up figure
fig, ax = plt.subplots(figsize=(6, 6))
scat = ax.scatter([], [], s=5)
big_scat = ax.scatter([], [], s=80, color='red', edgecolor='black')

ax.set_xlim(-25, 25)
ax.set_ylim(-25, 25)
ax.set_aspect('equal')
# ax.legend()

def update(frame):
    t = times[frame]
    df = data[data.t == t]

    # Separate normal and large masses
    df_small = df[~df.id.isin(big_mass_ids)]
    df_big = df[df.id.isin(big_mass_ids)]

    scat.set_offsets(df_small[['x', 'y']])
    big_scat.set_offsets(df_big[['x', 'y']])

    scat.set_offsets(df[['x','y']])

    ax.set_title(f"t = {t:.2f}")
    # return scat

    return scat, big_scat

ani = FuncAnimation(fig, update, frames=len(times), interval=5)

# Save the animation as a GIF
writer = PillowWriter(fps=20)  # Frames per second
ani.save("vel-verlet-annulus_4mass.gif", writer=writer)
plt.show()
