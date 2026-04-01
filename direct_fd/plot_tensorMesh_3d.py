from discretize import TensorMesh
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

# Example plot settings for a regular 3-D tensor mesh model.

nx = 301
ny = 301
nz = 301
dx = 20
dy = 20
dz = 20
x0 = 0
y0 = 0
z0 = -nz*dz

hx = nx * [dx]
hy = ny * [dy]
hz = nz * [dz]

fvp = np.fromfile("vp.bin", dtype=np.float32)
vp = fvp.reshape([nz, nx, ny], order="F")
vp = np.transpose(vp, (1, 2, 0))
vp = vp[:, :, ::-1]  # Reverse the z-axis so depth increases downward.

mesh = TensorMesh([hx, hy, hz], origin=(x0, y0, z0))
# print(mesh)
mesh.plot_3d_slicer(
    vp,
    xslice=nx * dx / 2,
    yslice=ny * dy / 2,
    zslice=-nz * dz / 2,
    xlim=(x0, (nx - 1) * dx),
    ylim=(y0, (ny - 1) * dy),
    zlim=(z0, 0),
    grid=[4, 4, 3],
    pcolor_opts={"cmap": "jet"},
)
plt.show()
