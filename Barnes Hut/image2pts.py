# generate a point cloud from an input image. This will be used for n-body simulations
from PIL import Image
import numpy as np
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans

# load image
img = Image.open("blogo.png")
img = img.convert("L") # make grayscale
logo = np.asarray(img) # website logo is in black and white, so we only retain that information

# show the image loaded right
# plt.imshow(img,cmap='gray')
# plt.show()

# plot intensities
max_intensity = 16
# plt.hist(logo.ravel(), bins=max_intensity, range=(0,max_intensity))
# plt.xlabel("intensity")
# plt.show()

height, width = np.shape(logo)[0], np.shape(logo)[1]
print("width= {width}".format(width=width))
print("height= {height}".format(height=height))

xvals = []
yvals = []
for j in range(height):
    for i in range(width):
        if logo[j,i] < max_intensity:
            xvals.append(i/100)
            yvals.append((height-j)/100) # flip orientation

# there are too many points --- use k means to reduce this number
points = np.column_stack((xvals,yvals))

model = KMeans(n_clusters=2000).fit(points)
kpoints = model.cluster_centers_
# k-means is overkill (and kind of stupid) for this file. a poisson disk sample combined with a distance check is sufficient

plt.scatter(points[:,0], points[:,1])
plt.scatter(kpoints[:,0],kpoints[:,1],c='m')
plt.show()

masses = 0.05*np.ones((kpoints.shape[0], 1))  # mass = 0.05
data = np.hstack((kpoints, masses))

np.savetxt("logopts.csv", data, delimiter=" ")
np.save('logopts',kpoints)