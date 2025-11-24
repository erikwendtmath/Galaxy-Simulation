import matplotlib.pyplot as plt
import pandas as pd

bodies = pd.read_csv("bodies.csv")
tree = pd.read_csv("quadtree.csv")

fig, ax = plt.subplots(figsize=(6,6))
ax.scatter(bodies.x, bodies.y, s=4, color='blue')

# Draw quadtree squares
for _, row in tree.iterrows():
    cx, cy, half = row.cx, row.cy, row.half
    rect = plt.Rectangle((cx - half, cy - half), 2*half, 2*half,
                         fill=False, edgecolor='gray', lw=0.5)
    ax.add_patch(rect)

ax.set_aspect('equal', 'box')
#ax.legend()
plt.show()
