import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.ticker import MultipleLocator
from sympy.physics.units import force
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

# grids
gridZ = 20000.  # (m) Ztop
gridR = 300000.
dr, dz = 1000, 500
Nr, Nz = int(gridR/dr), int(gridZ/dz)
num_r = Nr + 1
num_z = Nz + 1
grid_r = np.arange(0, gridR + .1, dr)  # unit: m
grid_z = np.arange(0, gridZ + .1, dz)

def V_rz(rgrids=grid_r, zgrids=grid_z):
    v = np.zeros((len(rgrids), len(zgrids)))
    for i in range(len(rgrids)):
        for j in range(len(zgrids)):
            v[i, j] = 50 * (np.exp(-0.005 * rgrids[i] / 1000) - np.exp(-0.1 * rgrids[i] / 1000)) * np.exp(-(zgrids[j] / gridZ) ** 1.5)

    return v


def force2(v):
    F = np.zeros((num_r, num_z))
    k0 = - 4e-4
    bl = 800
    gamma = 1.5
    for i in range(num_r):
        for j in range(num_z):
            F[i, j] = k0 * np.exp( - (grid_z[j] / bl) ** gamma) * np.exp( - (grid_r[i] / 150e3) ** gamma)  * v[i, j]
    return F


def heat_source_Nolan2007_rz(r, z):
    heat_max = 30 / 3600  # K/s
    rb = 35 * 1e3  # m
    zb = 6.5 * 1e3  # m
    sigma_r = 12 * 1e3  # m
    sigma_z = 5.5 * 1e3  # m
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    heat_source = heat_max * np.exp(-((rr - rb) / sigma_r) ** 2 - ((zz - zb) / sigma_z) ** 4)

    return heat_source


hs = heat_source_Nolan2007_rz(grid_r, grid_z) * 3600
mmts = force2(V_rz(grid_r, grid_z)) * 3600

fig = plt.figure(figsize=(7.5, 5.5))
ax1 = plt.subplot(111)

c = ax1.contourf(grid_r[:201] / 1e3, grid_z[:] / 1e3, hs[:201, :].transpose((1, 0)),
                cmap='RdYlBu_r',
                levels=np.arange(4, 30 + 3, 4),
                norm=colors.CenteredNorm(),
                linewidths=2)

cbar = plt.colorbar(c,
                    ax=ax1,
                    orientation='vertical',
                    aspect=25
                    )
cbar.ax.tick_params(labelsize=18, width=1, length=4)

ax1.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
ax1.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')

title_font = {
    'fontsize': 25,
    'fontfamily': 'Times New Roman',
    # 'fontweight': 'bold'
}
ax1.set_title(
    r'$F_{\theta}$  and  $F_{\lambda}$',
    fontdict=title_font,
    loc='left')

cf2 = ax1.contour(grid_r[:201] / 1e3, grid_z[:] / 1e3, mmts[:201, :].transpose((1, 0)),
                  levels=np.arange(-56, -16, 8),
                  colors='darkblue',
                  linewidths=1.8, linestyles='--')

cf22 = ax1.contour(grid_r[:201] / 1e3, grid_z[:] / 1e3, mmts[:201, :].transpose((1, 0)),
                  levels=[-16, -8, 0],
                  # levels=np.arange(-56, -8 + .1, 8),
                  colors='darkblue',
                   linewidths=1.8, linestyles='--')
clabels2 = ax1.clabel(cf22,
                      inline=True,
                      # inline_spacing=2,
                      colors='k',
                      manual=True,
                      fontsize=20,
                      use_clabeltext=True)


ax1.xaxis.set_major_locator(MultipleLocator(50))

ax1.xaxis.set_minor_locator(MultipleLocator(10))
ax1.yaxis.set_major_locator(MultipleLocator(5))
ax1.yaxis.set_minor_locator(MultipleLocator(1))

ax1.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
ax1.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

plt.tight_layout()


plt.show()
