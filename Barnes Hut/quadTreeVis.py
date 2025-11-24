# a basic quadtree visualizer in python
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import random
from matplotlib.animation import FuncAnimation
from matplotlib.animation import PillowWriter

class Point:
    def __init__(self, x, y):
        self.x, self.y = x, y

class Rectangle:
    # Rectangles are represented by 4 different values
    # (x,y) - coordinates of the bottom left corner
    # w - the width of the rectangle
    # h - the height of the rectangle
    def __init__(self, x, y, w, h):
        self.x, self.y, self.w, self.h = x, y, w, h

    def contains(self, point):
        return (self.x <= point.x < self.x + self.w and
                self.y <= point.y < self.y + self.h)

class Quadtree:
    def __init__(self, boundary, capacity=1):
        self.boundary = boundary # bounding rectangle
        self.capacity = capacity # number of pts in a node before subdivision
        self.points = [] # points stored in leaf node
        self.divided = False # whether this node has been subdivided
        self.children = [] # list of children

    def subdivide(self):
        if self.divided: # return if divided
            return
        
        x, y, w, h = self.boundary.x, self.boundary.y, self.boundary.w, self.boundary.h
        self.children = [
            Quadtree(Rectangle(x, y, w/2, h/2), self.capacity), # bottom left
            Quadtree(Rectangle(x + w/2, y, w/2, h/2), self.capacity), # bottom right
            Quadtree(Rectangle(x, y + h/2, w/2, h/2), self.capacity), # top left
            Quadtree(Rectangle(x + w/2, y + h/2, w/2, h/2), self.capacity)  # top right
        ]
        self.divided = True

        # now redistribute points among leaves. delete points stored in this node and move to children
        old_points = self.points
        self.points = []
        for p in old_points:
            for child in self.children:
                if child.insert(p):
                    break

    def insert(self, point):
        if not self.boundary.contains(point):
            return False
        
        # if there is space and we are a leaf, add the point
        if (len(self.points) < self.capacity) and not self.children:
            self.points.append(point)
            return True
        
        # subdivide if we are a leaf, but there is no space
        if not self.children:
            self.subdivide()

        # when we are not a leaf, insert into a child (if possible). This is recursive
        for child in self.children:
            if child.insert(point):
                return True
            
        # if insertion failed (numerical edge), store here
        # self.points.append(point)
        return False

    # check if a node has any points.
    def has_points(self):
        if self.points:
            return True
        if self.divided:
            for child in self.children:
                if child.has_points():
                    return True
        return False
    
    # def draw(self, ax):
    #     # draw this node
    #     rect = self.boundary
    #     ax.add_patch(patches.Rectangle((rect.x, rect.y),
    #                                    rect.w, rect.h,
    #                                    fill=False, color='gray', lw=1))
    #     # draw points
    #     for p in self.points:
    #         ax.plot(p.x, p.y, 'ko', markersize=4)
    #     # recurse
    #     if self.divided:
    #         for child in self.children:
    #             child.draw(ax)

    # draw the level of a quadtree
    def draw_level(self, ax, level, color='red', current_level=0):
        if current_level == level:
            rect = self.boundary
            ax.add_patch(patches.Rectangle(
                (rect.x, rect.y), rect.w, rect.h,
                fill=False, color=color, lw=2
            ))
        elif self.divided:
            for child in self.children:
                child.draw_level(ax, level, color, current_level + 1)

    
    # draw node itself (single rectangle)
    def draw_node(self, ax, color=None, lw=1):
        rect = self.boundary
        ax.add_patch(patches.Rectangle((rect.x, rect.y), rect.w, rect.h,
                                       fill=False, color=color if color is not None else 'gray', lw=lw))
        for p in self.points:
            ax.plot(p.x, p.y, 'ko', markersize=4)

    # draw the entire tree, coloring by depth (0 = root). colors is a list.
    def draw_colored(self, ax, colors, current_level=0):
        # only draw a node if it has descendents
        # if not self.has_points():
        #     return
        
        # choose color for this node based on its depth
        color = colors[current_level % len(colors)]
        self.draw_node(ax, color=color, lw=1.5 if current_level==0 else 1)
        if self.divided:
            for child in self.children:
                child.draw_colored(ax, colors, current_level + 1)


#set random seed
np.random.seed(1108)
# start by generating random points in the unit square
x = np.random.uniform(low=0,high=1,size=10)
y = np.random.uniform(low=0,high=1,size=10)
fig, ax = plt.subplots()
ax.set_xlim(0,1)
ax.set_ylim(0,1)
ax.scatter(x,y,color='b')
boundary = Rectangle(0.0,0.0,1.0,1.0)
qt = Quadtree(boundary, capacity=1)
colors = ['blue', 'green', 'orange', 'red','purple','yellow','brown','gray'] # color list
for i in range(10):
    qt.insert(Point(x[i],y[i]))
    qt.draw_colored(ax,colors)
    ax.scatter(x[i],y[i],color='orange')
plt.show()

# plot the quad tree with points
boundary = Rectangle(0.0,0.0,1.0,1.0)
qt = Quadtree(boundary,capacity = 2)
points = [Point(random.random(), random.random()) for _ in range(81)]

# for pt in points:
#     qt.insert(pt)
fig, ax = plt.subplots()
ax.set_xlim(0,1)
ax.set_ylim(0,1)
colors = ['blue', 'green', 'orange', 'red','purple','yellow','brown','gray']

# plot levels with different colors
# for i, c in enumerate(colors):
#     qt.draw_level(ax, level=i, color=c)
# for pt in points:
#     ax.plot(pt.x,pt.y,'ko',markersize=4)

# here we do the animation thing
inserted_points = []
def update(frame):
    ax.clear()
    ax.set_xlim(0,1)
    ax.set_ylim(0,1)
    ax.set_aspect('equal','box')
    ax.set_title(f"Quadtree after {frame} points")

    # Insert new point and keep track
    if frame < len(points):
        qt.insert(points[frame])
        inserted_points.append(points[frame])
    
    # draw colored quadtree
    qt.draw_colored(ax,colors)

    # plot all previous points
    for pt in inserted_points:
        ax.plot(pt.x,pt.y,'ko',markersize=4)
    return []

anim = FuncAnimation(fig,update,frames=range(1,len(points)),interval=500,repeat=False)
#anim.save("QuadtreeVis.gif",writer='Pillow',fps=60)
plt.show()


import os

def visualize_quadtree():
    os.makedirs("frames", exist_ok=True)

    boundary = Rectangle(0.0, 0.0, 1.0, 1.0)
    qt = Quadtree(boundary, capacity=1)

    points = [Point(random.random(), random.random()) for _ in range(8)]

    for i, p in enumerate(points):
        qt.insert(p)
        fig, ax = plt.subplots(figsize=(5,5))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect('equal', 'box')
        qt.draw(ax)
        ax.set_title(f"Quadtree after {i+1} insertions")
        plt.savefig(f"frames/frame_{i:02d}.png", dpi=150)
        plt.close(fig)