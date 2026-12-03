from pprint import pformat
import matplotlib.pyplot as plt
import cmaps
import numpy as np
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

plt.rcParams.update({'font.size': 18})



cmap1 = cmaps.BlueWhiteOrangeRed
# grids
gridZ = 20000.  # (m) Ztop
gridR = 300000.
dr, dz = 1000, 500
Nr, Nz = int(gridR/dr), int(gridZ/dz)
num_r = Nr + 1
num_z = Nz + 1
grid_r = np.arange(0, gridR + .1, dr)
grid_z = np.arange(0, gridZ + .1, dz)

sigma_r = 5 * 1e3  # m


def supergradient(r, z):
    uw_max = 2  # m/s
    rb = 35 * 1e3  # m
    zb = 1 * 1e3  # m

    sigma_z =  1 * 1e3 #  m
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    u_w = uw_max * np.exp(-((rr - rb) / sigma_r) ** 2 - ((zz - zb) / sigma_z) ** 2)
    return u_w


def  midlevel_max(r, z):
    uw_max = 1  # m/s
    rb = 35 * 1e3  # m
    zb = 5 * 1e3  # m

    sigma_z = 1 * 1e3  # m
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    u_w = uw_max * np.exp(-((rr - rb) / sigma_r) ** 2 - ((zz - zb) / sigma_z) ** 2)
    return u_w


def subgradient(r, z):
    uw_max = -1  # m/s
    rb = 35 * 1e3  # m
    zb = 3 * 1e3  # m

    sigma_z = 1 * 1e3  # m
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    u_w = uw_max * np.exp(-((rr - rb) / sigma_r) ** 2 - ((zz - zb) / sigma_z) ** 2)
    return u_w

lower_jet = supergradient(grid_r, grid_z)
mid_jet = midlevel_max(grid_r, grid_z)
min = subgradient(grid_r, grid_z)
uw = lower_jet + mid_jet + min


def pdz(var):
    pdz_var = np.zeros_like(var)
    for k in range(len(grid_z) - 1):
        pdz_var[:, k] = (var[:, k + 1] - var[:, k]) / dz
    pdz_var[:, -1] = (var[:, -1] - var[:, -2]) / dz
    return pdz_var

plt.figure(figsize=(8, 6))

title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }

ax1 = plt.subplot(111)
ax1.set_title(
    # '(a) $V_{ag}\qquad$ max=%.2f, min=%.2f, inf=%.2f' % (np.max(uw), np.min(uw), np.median(uw)),
    'Agradient winds in TC eyewall',
             loc='center',
             fontdict=title_font,)


def modify_colormap(cmap, white_range=0.2):
    colors = cmap(np.linspace(0, 1, 256))

    center_index = 128
    white_half_extent = int(256 * white_range / 2)

    lower_bound = 0 if (center_index - white_half_extent) < 0 else (center_index - white_half_extent)
    upper_bound = 256 if (center_index + white_half_extent) > 256 else (center_index + white_half_extent)

    modified_colors = colors.copy()
    # white_rgba = np.array([1.0, 1.0, 1.0, 1.0])
    white_rgba = np.array([246/255, 247/255, 247/255, 1])
    modified_colors[lower_bound:upper_bound] = white_rgba

    return mcolors.LinearSegmentedColormap.from_list('custom_white_reduced', modified_colors)

modified_cmap = modify_colormap(plt.cm.RdBu_r, white_range=0.1)

f1 = ax1.contourf(grid_r[:101] / 1e3, grid_z[:21] / 1e3, uw[:101, :21].transpose((1, 0)),
                  levels=np.arange(-2, 2. + .1, .2),
                  # cmap='RdBu_r',
                  # cmap=modified_cmap,
                  cmap=cmap1,
                  norm=mcolors.CenteredNorm(),
                  )

ax1.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
ax1.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')
plt.colorbar(f1, ax=ax1,
             ticks=[-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2]
             # label='m $s^{-1}$'
             )

ax1.axvline(x=35,
            linestyle='--',
            color='b',
            linewidth=2,)

plt.subplots_adjust(left=0.1, right=0.97, wspace=0.12,
                    bottom=0.15, top=0.9)


ax1.xaxis.set_major_locator(MultipleLocator(20))

ax1.xaxis.set_minor_locator(MultipleLocator(5))
ax1.yaxis.set_major_locator(MultipleLocator(2))
ax1.yaxis.set_minor_locator(MultipleLocator(0.5))


ax1.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
ax1.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

# 添加文字描述
ax1.text(45, 0.5, 'Supergradient wind\nmaximum', fontsize=18, color='r',
         # bbox=dict(facecolor='white', alpha=0.7, edgecolor='none', pad=1)
         )
ax1.text(45, 5.2, 'Midlevel maximum', fontsize=18, color='r',
         # bbox=dict(facecolor='white', alpha=0.7, edgecolor='none', pad=1)
         )
ax1.text(1, 3, 'Subgradient wind\nlocal minimum', fontsize=18,
         # color='blue',
         color='black',
         # bbox=dict(facecolor='white', alpha=0.7, edgecolor='none', pad=1)
         )

ax1.text(30, 9, 'RMW', fontsize=20, color='blue',
         fontweight='bold',
         bbox=dict(facecolor='white', alpha=1, edgecolor='none', pad=1)
         )


plt.show()
