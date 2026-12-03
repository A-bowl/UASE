from pprint import pformat
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
import cmaps
import matplotlib as mpl
from matplotlib.colors import ListedColormap
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

# grids
gridZ = 20000.  # (m) Ztop
gridR = 300000.
dr, dz = 1000, 500
Nr, Nz = int(gridR/dr), int(gridZ/dz)
num_r = Nr + 1
num_z = Nz + 1
grid_r = np.arange(0, gridR + .1, dr)
grid_z = np.arange(0, gridZ + .1, dz)


def pos_agradient_wind(r, z):
    uw_max = 4  # m/s
    rb = 35 * 1e3  # m
    zb = 1 * 1e3  # m
    sigma_r = 10 * 1e3  # m
    sigma_z =  1 * 1e3 #  m
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    u_w = uw_max * np.exp(-((rr - rb) / sigma_r) ** 2 - ((zz - zb) / sigma_z) ** 4)
    return u_w


def neg_agradient_wind():

    shift_distance = 35_000
    v = np.zeros((len(grid_r), len(grid_z)))

    for i in range(len(grid_r)):

        shifted_r = grid_r[i] - shift_distance

        if shifted_r >= 0:
            for j in range(len(grid_z[:5])):

                term1 = np.exp(-0.005 * shifted_r / 1000)
                term2 = np.exp(-0.1 * shifted_r / 1000)
                vertical_decay = np.exp(-grid_z[j] / 1000) ** 4
                v[i, j] = - 5 * (term1 - term2) * vertical_decay
        else:
            v[i, :] = 0.0

    return v


pos_uw = pos_agradient_wind(grid_r, grid_z)
neg_uw = neg_agradient_wind()
uw = neg_uw + pos_uw

def agradient_pt():
    pt = -2  # K
    rb = 0  # m
    zb1 = 1.5 * 1e3  # m
    sigma_r1 = 70 * 1e3  # m
    sigma_z1 = 1.5 * 1e3  # m
    pt_lower = pt * np.exp(-((grid_r[:, np.newaxis] - rb) / sigma_r1) ** 4 - ((grid_z[np.newaxis, :] - zb1) / sigma_z1) ** 2)
    return pt_lower


ag_pt = agradient_pt()
print(ag_pt.min())


#######################colormap#########################################
cmap1 = cmaps.BlueWhiteOrangeRed
# cmap1 = cmaps.GMT_polar
newcolors_r = cmap1(np.linspace(0, 1, 16))
newcmap_r = ListedColormap(newcolors_r[::1])

# cmap2 = cmaps.cmp_flux
# cmap2 = cmaps.GMT_polar
# cmap2 = cmaps.BlueWhiteOrangeRed
cmap2 = cmaps.BlueDarkRed18
newcolors_z = cmap2(np.linspace(0, 1, 20))
newcmap_z = ListedColormap(newcolors_z[::1])
###########################################################################




colors = [

    (0, 0.2, 0.8),# (Blue)
    (0.3, 0.6, 1), #  (Light Blue)
    (1, 1, 1),    #  (White)
    (0, 0.5, 0),  #  (Dark Green)
    (0, 0.8, 0.2),# (Green)
    (0.9, 0.9, 0.0),#
    (1, 0.7, 0),  # (Orange)
    (0.9, 0.4, 0.0),      #

]


custom_cmap = LinearSegmentedColormap.from_list('white_blue_green_orange', colors, N=256)


#########################################
plt.figure(figsize=(11, 5))

title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }

ax1 = plt.subplot(121)
f1 = ax1.contourf(grid_r[:201] / 1e3, grid_z[:11] / 1e3, uw[:201, :11].transpose((1, 0)),
                  levels=np.arange(-4, 4 + .5, 1),
                  # cmap='RdBu_r',
                  cmap=cmap1,
                  norm=mcolors.CenteredNorm()
                  )
# cf1 = ax1.contour(f1,
#                   colors='k', linewidths=0.5)
#
cf11 = ax1.contour(grid_r[:201] / 1e3, grid_z[:11] / 1e3, uw[:201, :11].transpose((1, 0)),
                  levels=np.delete(np.arange(-4, 4 + .1, 1), 4),
                  colors='k', linewidths=1)

clabels1 = ax1.clabel(cf11,
                      inline=True,
                      colors='k', fontsize=16,
                      use_clabeltext=True)


ax2 = plt.subplot(122)

f2 = ax2.contourf(grid_r[:201] / 1e3, grid_z[:11] / 1e3, ag_pt[:201, :11].transpose((1, 0)),
                  levels=np.arange(-2, 0 +.1, 0.25),
                  # cmap='RdBu_r',
                  cmap=cmap1,
                  norm=mcolors.CenteredNorm())
cf2 = ax2.contour(grid_r[:201] / 1e3, grid_z[:11] / 1e3, ag_pt[:201, :11].transpose((1, 0)),
                  levels=np.arange(-2, 0+.1, 0.5),
                  colors='k', linewidths=1)
cf3 = ax2.contour(grid_r[:201] / 1e3, grid_z[:11] / 1e3, ag_pt[:201, :11].transpose((1, 0)),
                  levels=np.arange(-2.25, 0.5+.1, 0.5),
                  colors='k', linewidths=1)
clabels2 = ax2.clabel(cf2,
                      inline=True,
                      colors='k', fontsize=16,
                      use_clabeltext=True)

cbar1 = plt.colorbar(f1, ax=ax1,
             ticks=np.arange(-4, 4 + .1, 2),
                     location='right',
                     orientation='vertical',
                     # pad=0.2,
                     # shrink=0.8
             # label='m $s^{-1}$'
             )
cbar1.ax.tick_params(labelsize=17, width=2)

cbar2 = plt.colorbar(f2, ax=ax2,
             ticks=np.arange(-2, 0 +.1, 0.5),
                     location='right',
                     orientation='vertical',
                     # pad=0.2,
                     # shrink=0.8
             )
cbar2.ax.tick_params(labelsize=17, width=2)

plt.subplots_adjust(bottom=0.15,
                        left=0.1, right=0.95)

labels=[r'(a) $v_{ag}$', r'(b) $\theta_{ag}$']
equation_names = [r' $\bar{w}$  $\bar{v}$  $\bar{w}$', r' $\bar{\theta}$', r' $\frac{\partial \bar{v}}{\partial t}$']
unit_text = [r'$\mathrm{m \,\, s^{-1}}$', 'K']

for i, ax in zip(range(2), [ax1, ax2]):
    ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
    ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')


    ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
    ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)


    ax.xaxis.set_major_locator(MultipleLocator(50))

    ax.xaxis.set_minor_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.2))

    ax.text(0.0, 1.0, labels[i], transform=ax.transAxes,
            fontsize=25, fontfamily='Times New Roman',
            # fontweight='bold',
            va='bottom', ha='left')

    ax.text(1.0, 1.0, unit_text[i], transform=ax.transAxes,
            fontsize=25, fontfamily='Times New Roman',
            va='bottom', ha='right')

plt.show()