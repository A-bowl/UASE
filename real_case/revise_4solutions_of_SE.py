import numpy as np
import pandas as pd
import cmaps
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

plt.rcParams.update({'font.size': 22})


def read_avephys2(filename, namz=101, mkx=41, t=24):

    with open(filename, 'rb') as f:

        data = np.fromfile(f, dtype='>f4')
    # np.savetxt('tk.txt', data)

    tk = data[0 : namz * mkx * t].reshape((t, mkx, namz))
    w = data[namz * mkx * t : 2 * namz * mkx * t].reshape((t, mkx, namz))
    hdia = data[2 * namz * mkx * t : 3 * namz * mkx * t].reshape((t, mkx, namz))
    pres = data[3 * namz * mkx * t : 4 * namz * mkx * t].reshape((t, mkx, namz))
    u = data[4 * namz * mkx * t : 5 * namz * mkx * t].reshape((t, mkx, namz))
    v = data[5 * namz * mkx * t : 6 * namz * mkx * t].reshape((t, mkx, namz))
    rho = data[6 * namz * mkx * t: 7 * namz * mkx * t].reshape((t, mkx, namz))

    return tk, w, hdia, pres, u, v, rho

# grids
gridZ = 20000.  # (m) Ztop
gridR = 300000.
dr, dz = 3000, 500
Nr, Nz = 101, 41
grid_r = np.arange(0, gridR + .1, dr)
grid_z = np.arange(0, gridZ + .1, dz)

namz = 101
mkx = 41

dx = 3000.0  # m

fcori = 0.0000498815


filename = r"19avephys.dat"

tk, w, hdia, pres, u, v, rho = read_avephys2(filename, namz, mkx)

u = np.mean(u, axis=0)
w = np.mean(w, axis=0)

u[0, :] = np.zeros((101,))
w[0, :] = np.zeros((101,))

with open(rf"C:\mine_eatgrass\research_projects\datas\COUP_Francisco\date19hours\00uw_by_Heng_fullSE.dat", 'rb') as f:
    data = np.fromfile(f, dtype='>f4')
    # data = np.fromfile(f, dtype=np.float32)
Heng_u = data[0 : namz * mkx].reshape((mkx, namz))
Heng_w = data[namz * mkx: 2 * namz * mkx].reshape((mkx, namz))

Heng_u[0, :] = np.zeros((101,))
Heng_w[0, :] = np.zeros((101,))

with open(rf"C:\mine_eatgrass\research_projects\datas\COUP_Francisco\date19hours\00uw_by_Holton_fullSE.dat", 'rb') as f:
    data = np.fromfile(f, dtype='>f4')
    # data = np.fromfile(f, dtype=np.float32)
Holton_u = data[0 : namz * mkx].reshape((mkx, namz))
Holton_w = data[namz * mkx: 2 * namz * mkx].reshape((mkx, namz))

Holton_u[0, :] = np.zeros((101,))
Holton_w[0, :] = np.zeros((101,))

with open(rf"C:/mine_eatgrass/research_projects/datas/COUP_Francisco/date19hours/00uw_by_UASE_Vag.dat", 'rb') as f:
    data = np.fromfile(f, dtype='>f4')
    # data = np.fromfile(f, dtype=np.float32)
vag_u = data[0 : namz * mkx].reshape((mkx, namz))
vag_w = data[namz * mkx: 2 * namz * mkx].reshape((mkx, namz))

vag_u[0, :] = np.zeros((101,))
vag_w[0, :] = np.zeros((101,))

with open(rf"C:/mine_eatgrass/research_projects/datas/COUP_Francisco/date19hours/00uw_by_UASE_THag.dat", 'rb') as f:
    data = np.fromfile(f, dtype='>f4')
tkag_u = data[0 : namz * mkx].reshape((mkx, namz))
tkag_w = data[namz * mkx: 2 * namz * mkx].reshape((mkx, namz))

tkag_u[0, :] = np.zeros((101,))
tkag_w[0, :] = np.zeros((101,))



#######################################################

title_font = {
    'fontsize': 25,
    'fontfamily': 'Times New Roman',
    # 'fontweight': 'bold'
}

colors = [
    (1, 1, 1),    # (White)
    (0.3, 0.6, 1), #  (Light Blue)
    (0, 0.2, 0.8),#  (Blue)
    (0, 0.5, 0),  #  (Dark Green)
    (0, 0.8, 0.2),#  (Green)
    (0.9, 0.9, 0.0),#
    (1, 0.7, 0),  #  (Orange)
    (0.9, 0.4, 0.0),      #
]

custom_cmap = LinearSegmentedColormap.from_list('white_blue_green_orange', colors, N=256)


fig = plt.figure(figsize=(12, 15),
                 # layout='constrained'
                 )

outer = gridspec.GridSpec(nrows=2, ncols=1, height_ratios=[2, 1])

gs_top = gridspec.GridSpecFromSubplotSpec(nrows=2, ncols=2,
                                          subplot_spec=outer[0],
                                          hspace=0.45)

gs_bottom = gridspec.GridSpecFromSubplotSpec(nrows=1, ncols=2,
                                             subplot_spec=outer[1])

ax1 = fig.add_subplot(gs_top[0, 0])
ax2 = fig.add_subplot(gs_top[0, 1])
ax3 = fig.add_subplot(gs_top[1, 0])
ax4 = fig.add_subplot(gs_top[1, 1])
ax5 = fig.add_subplot(gs_bottom[0, 0])
ax6 = fig.add_subplot(gs_bottom[0, 1])


ct1 = ax1.contour(grid_r[:68]/1e3, grid_z[:11]/1e3, u[:11, :68],
                  levels=np.arange(-16, 20, 4),
                  colors='r', linewidths=1.5
                   )

clabels1 = ax1.clabel(ct1, inline=True, colors='k', use_clabeltext=True, fontsize=18,
                      # manual=True
                      )

for text in clabels1:
    text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.0, 'alpha': 0.8})



cf1 = ax1.contourf(grid_r[:68]/1e3, grid_z[:11]/1e3, w[:11, :68],
                   levels=np.arange(0.2, 1.2 + 0.1, 0.1),
                   cmap=custom_cmap,
                   )


ct2 = ax2.contour(grid_r[:68]/1e3, grid_z[:11]/1e3, Holton_u[:11, :68],
                  levels=np.arange(-16, 20, 4),
                  colors='r', linewidths=1.5
                   )

clabels2 = ax2.clabel(ct2, inline=True, colors='k', use_clabeltext=True, fontsize=18,
                      # manual=True
                      )

for text in clabels2:
    text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.0, 'alpha': 0.8})



cf2 = ax2.contourf(grid_r[:68]/1e3, grid_z[:11]/1e3, Holton_w[:11, :68],
                   levels=np.arange(0.2, 1.2 + 0.1, 0.1),
                   cmap=custom_cmap,
                   )


###############
ct3 = ax3.contour(grid_r[:68]/1e3, grid_z[:11]/1e3, (Heng_u)[:11, :68],
                  levels=np.arange(-16, 20, 4),
                  colors='r', linewidths=1.5
                   )

clabels3 = ax3.clabel(ct3, inline=True, colors='k', use_clabeltext=True, fontsize=18,
                      )

for text in clabels3:
    text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.0, 'alpha': 0.8})



cf3 = ax3.contourf(grid_r[:68]/1e3, grid_z[:11]/1e3, (Heng_w)[:11, :68],
                   levels=np.arange(0.2, 1.2 + 0.1, 0.1),
                   cmap=custom_cmap,
                   )


###########
ct4 = ax4.contour(grid_r[:68]/1e3, grid_z[:11]/1e3, (Holton_u + vag_u + tkag_u)[:11, :68],
                  levels=np.arange(-16, 20, 4),
                  colors='r', linewidths=1.5
                   )

clabels4 = ax4.clabel(ct4, inline=True, colors='k', use_clabeltext=True, fontsize=18,
                      )

for text in clabels4:
    text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.0, 'alpha': 0.8})



cf4 = ax4.contourf(grid_r[:68]/1e3, grid_z[:11]/1e3, (Holton_w + vag_w + tkag_w)[:11, :68],
                   levels=np.arange(0.2, 1.2 + 0.1, 0.1),
                   cmap=custom_cmap,
                   )


cax = fig.add_axes([0.25, 0.36, 0.5, 0.02 ])  # (left, bottom, width, height)
cbar = fig.colorbar(cf3, cax=cax,
             pad=0.2,
             # ticks=np.arange(-.24, .24 + .04, .08),
             orientation='horizontal',
             )
cbar.ax.tick_params(labelsize=20,)



labels=['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']
equation_names = [' COUP ', ' SE ', ' pseudobalance ', ' SE + UASE ', '', '']
unit_text = [r'$\mathrm{m \, s^{-1}}$', r'$\mathrm{m \, s^{-1}}$', r'$\mathrm{m \, s^{-1}}$', r'$\mathrm{m \, s^{-1}}$', r'', '']
for i, ax in zip(range(6), [ax1, ax2, ax3, ax4, ax5, ax6]):
    if i < 4:
        ax.xaxis.set_major_locator(MultipleLocator(50))
        ax.xaxis.set_minor_locator(MultipleLocator(10))
        ax.set_xlabel('Radius (km)', fontsize=23, fontproperties='Times New Roman')
        ax.yaxis.set_major_locator(MultipleLocator(1))
        ax.yaxis.set_minor_locator(MultipleLocator(0.2))
    elif i == 4:
        ax.xaxis.set_major_locator(MultipleLocator(5))
        ax.xaxis.set_minor_locator(MultipleLocator(1))
        ax.set_xlabel('u (m/s)', fontsize=23, fontproperties='Times New Roman')
        ax.yaxis.set_major_locator(MultipleLocator(5))
        ax.yaxis.set_minor_locator(MultipleLocator(1))
    else:
        ax.xaxis.set_major_locator(MultipleLocator(.2))
        ax.xaxis.set_minor_locator(MultipleLocator(.05))
        ax.set_xlabel('w (m/s)', fontsize=23, fontproperties='Times New Roman')
        ax.yaxis.set_major_locator(MultipleLocator(5))
        ax.yaxis.set_minor_locator(MultipleLocator(1))

    ax.set_title(
        # labels[i] + equation_names[i] + unit_text[i],
        labels[i] + equation_names[i],
        loc='left',
        fontsize=27, fontfamily='Times New Roman', )


    ax.set_ylabel('Height (km)', fontsize=23, fontproperties='Times New Roman')

    ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=22)
    ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)


##################[:51] is 0~150 km radius####################
##################[:34] is 0~99(100) km radius####################
##################[:68] is 0~201(200) km radius####################

ax5.plot(np.mean(u[1:, :52], axis=1), grid_z[1:]/1e3, color='k', label='COUP')
ax5.plot(np.mean(Holton_u[1:, :52], axis=1), grid_z[1:]/1e3, color='b', label='SE')
ax5.plot(np.mean(Heng_u[1:, :52], axis=1), grid_z[1:]/1e3, color='g', label='pseudobalance')
ax5.plot(np.mean((Holton_u + vag_u + tkag_u)[1:, :52], axis=1), grid_z[1:]/1e3, color='r', label='SE+UASE')
ax5.set_ylim(0, 20)

ax5.axvline(x=0, linestyle='--', color='gray', linewidth=1)

ax5.legend(loc='best', fontsize=18, frameon=True)


ax6.plot(np.mean(w[1:, :52], axis=1), grid_z[1:]/1e3, color='k', label='COUP')
ax6.plot(np.mean(Holton_w[1:, :52], axis=1), grid_z[1:]/1e3, color='b', label='SE')
ax6.plot(np.mean(Heng_w[1:, :52], axis=1), grid_z[1:]/1e3, color='g', label='pseudobalance')
ax6.plot(np.mean((Holton_w + vag_w + tkag_w)[1:, :52], axis=1), grid_z[1:]/1e3, color='r', label='SE+UASE')
ax6.set_ylim(0, 20)

ax6.axvline(x=0, linestyle='--', color='gray', linewidth=1)
ax6.set_xlim(-0.2, 0.6)

ax6.legend(loc='center left', fontsize=18, frameon=True)

fig.subplots_adjust(
        top=0.95, bottom=0.05,
        left=0.07, right=0.95,
        hspace=0.4
    )

plt.show()
