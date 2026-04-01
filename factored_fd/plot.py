import matplotlib
matplotlib.use('TkAgg')
import matplotlib.pyplot as plt

from discretize import TensorMesh
import numpy as np
from matplotlib.colors import LogNorm

nx = 101
ny = 101
nz = 51
dx = 100
dy = 100
dz = 100
x0 = 0
y0 = 0
z0 = -nz*dz

hx = nx*[dx,] #dx*np.ones(nx)
hy = ny*[dy,] #dy*np.ones(ny)
hz = nz*[dz,] #dz*np.ones(nz)

fvp = np.fromfile('traveltime.bin', dtype=np.float32)
vp = fvp.reshape([nz, nx, ny], order='F')
vp = np.transpose(vp, (1, 2, 0))
vp = vp[:,:,::-1] #reverse the order of z-axis


def add_axis_labels():
    axs = plt.gcf().get_axes()
    
    if len(axs) >= 4:

        axs[0].set_xlabel("x (m)")
        axs[0].set_ylabel("y (m)")
        
        axs[1].set_xlabel("x (m)")
        axs[1].set_ylabel("z (m)")
        
        # axs[2].set_xlabel("Depth (m)")
        # axs[2].set_ylabel("Northing (m)")
        
        axs[3].set_ylabel("Traveltime (s)")

mesh = TensorMesh([hx, hy, hz], origin=(x0, y0, z0))

mesh.plot_3d_slicer(
    vp,  
    xslice=nx*dx/2, 
    yslice=ny*dy/2, 
    zslice=-nz*dz/2,
    xlim=(x0, (nx-1)*dx), 
    ylim=(y0, (ny-1)*dy), 
    zlim=(z0, 0),
    grid=[4,4,3], 
    pcolor_opts={'cmap':'jet'}
)

add_axis_labels()

plt.show()
