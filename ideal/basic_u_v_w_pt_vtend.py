import numpy as np
import pandas as pd
import cmaps
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams.update({'font.size': 18})

# grids
gridZ = 20000.  # (m) Ztop
gridR = 300000.
dr, dz = 1000, 500
Nr, Nz = 301, 41
grid_r = np.arange(0, gridR + .1, dr)
grid_z = np.arange(0, gridZ + .1, dz)

def read_averesultth(mix, mkx,
                     filename=r"avephys.dat"
                     ):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype=np.float32)
    # 分割数据并转置
    v = data[0: mix * mkx].reshape((mkx, mix)).T
    th = data[mix * mkx: 2 * mix * mkx].reshape((mkx, mix)).T
    rho = data[2 * mix * mkx: 3 * mix * mkx].reshape((mkx, mix)).T
    prs = data[3 * mix * mkx: 4 * mix * mkx].reshape((mkx, mix)).T
    return v, th, rho, prs

v, th, rho, prs = read_averesultth(Nr, Nz)

def read_averesult(m, nr, nz, filename):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype=np.float32)

    adu = data[(m - 1) * nr * nz: m * nr * nz].reshape((nz, nr)).T
    return adu

def boundary(u):
    u[:, 0] = np.zeros_like((301,))
    u[:, -1] = np.zeros((301,))
    u[0, :] = np.zeros((41,))
    u[-1, :] = np.zeros((41,))
    return u

vt_dir = r"balancedSE.dat"
vt = boundary(read_averesult(3, Nr, Nz, vt_dir))
vt = vt * 3600

u = read_averesult(1, Nr, Nz, vt_dir)
w = read_averesult(2, Nr, Nz, vt_dir)

u[:, 0] = np.zeros_like((301,))
u[:, -1] = np.zeros((301,))
u[0, :] = np.zeros((41,))


w[:, 0] = np.zeros((301,))
w[:, -1] = np.zeros((301,))
w[0, :] = np.zeros((41,))
w[-1, :] = np.zeros((41,))


#######################################################333
plt.figure(figsize=(7, 13))
# def u_contourf():
ax1 = plt.subplot(311)
ct1 = ax1.contour(grid_r[:201]/1e3, grid_z[:10]/1e3, u[:201, :10].transpose((1, 0)),
                   levels=np.arange(-12, 0, 3),
                 colors='k', linewidths=1
                   )

ct11 = ax1.contour(grid_r[:201]/1e3, grid_z[10:]/1e3, u[:201, 10:].transpose((1, 0)),
                   levels=np.arange(3, 12 + .1, 3),
                 colors='k', linewidths=1
                   )
clabels1 = ax1.clabel(ct1, inline=True, colors='k', use_clabeltext=True, fontsize=15,
                      # manual=True
                      )
clabels11 = ax1.clabel(ct11, inline=True, colors='k', use_clabeltext=True, fontsize=15,
                      # manual=True
                      )
# 添加白色背景
for text in clabels1:
    text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0.0, 'alpha': 0.8})

title_font = {
    'fontsize': 25,
    'fontfamily': 'Times New Roman',
    # 'fontweight': 'bold'
}


# def w_contourf():

colors = [
    (1, 1, 1),    #  (White)
    (0.3, 0.6, 1), #  (Light Blue)
    (0, 0.2, 0.8),#  (Blue)
    (0, 0.5, 0),  #  (Dark Green)
    (0, 0.8, 0.2),#  (Green)
    (0.9, 0.9, 0.0),#
    (1, 0.7, 0),  # (Orange)
    (0.9, 0.4, 0.0),      #
]

# 创建自定义colormap
custom_cmap = LinearSegmentedColormap.from_list('white_blue_green_orange', colors, N=256)

cf2 = ax1.contourf(grid_r[:201]/1e3, grid_z/1e3, w[:201, :].transpose((1, 0)),
                   levels=np.arange(0.3, 3 + 0.3, 0.3),
                   cmap=custom_cmap,
                   )


cbar1 = plt.colorbar(cf2,
                     ticks=np.arange(0.6, 3 + 0.3, 0.6),)
cbar1.ax.tick_params(labelsize=17,)

ct3 = ax1.contour(grid_r[:201]/1e3, grid_z/1e3, v[:201, :].transpose((1, 0)),
                  colors='r', linewidths=1.5)
clabels1 = ax1.clabel(ct3, inline=True, colors='r', use_clabeltext=True, fontsize=15)



ax2 = plt.subplot(312)

anom_th = th - np.mean(th, axis=0)[np.newaxis, :]
anom_cf = ax2.contourf(grid_r[:201] / 1e3, grid_z / 1e3, anom_th[:201, :].transpose((1, 0)),
                     levels=np.arange(1, 9 + .1, 1),

                       cmap='RdYlBu_r',
                        norm=mcolors.CenteredNorm(),
                       )
ct2 = ax2.contour(grid_r[:201] / 1e3, grid_z / 1e3, th[:201, :].transpose((1, 0)),

                colors='k',

                linewidths=1)
clabels2 = ax2.clabel(ct2, colors='k',
                      fontsize=17,

                      )

ct2222 = ax2.contour(anom_cf,
                linewidths=0)
clabels22 = ax2.clabel(ct2222, colors='w',
                      fontsize=17,
                      # manual=True
                      )

cbar2 = plt.colorbar(anom_cf,
             # label=r'$\bar{\theta}$ (K)',
             )
cbar2.ax.tick_params(labelsize=17)


polar_colors = ['#2166ac', '#4393c3', '#92c5de', '#d1e5f0',
                '#f7f7f7',
                '#fddbc7', '#f4a582']


ax3 = plt.subplot(313)


# cmap1 = cmaps.GMT_polar
cmap1 = cmaps.BlueWhiteOrangeRed
# cmap1 = cmaps.BlueDarkRed18

f3 = ax3.contourf(grid_r[:201] / 1e3, grid_z[:] / 1e3, vt[:201, :].transpose((1, 0)),
                  # levels=np.arange(-34, 34 + .1, 2),
                  levels=np.arange(-35, 35 + .1, 5),
                  # levels=np.arange(0, 34 + .1, 3),
                  # cmap='RdBu_r',
                  cmap=cmap1,
                  # norm=mcolors.CenteredNorm(halfrange=26),
                  norm=mcolors.CenteredNorm(),
                  )
cf3 = ax3.contour(
                  grid_r[:201] / 1e3, grid_z[:] / 1e3, vt[:201, :].transpose((1, 0)),
                  # levels=np.arange(13, 34 + .1, 7),
                  levels=np.arange(-10, 10 + .1, 5),
                  colors='k', linewidths=1)
#
# cf33 = ax3.contour(grid_r[:201] / 1e3, grid_z[:] / 1e3, vt[:201, :].transpose((1, 0)),
#                   levels=np.arange(-15, 15, 3),
#                   colors='k', linewidths=1)
#
clabels3 = ax3.clabel(cf3,
                      inline=True,
                      colors='k', fontsize=16,
                      use_clabeltext=True)


cbar3 = plt.colorbar(f3, ax=ax3,
                     # ticks=np.arange(-15, 33 + .1, 6),
                     )
cbar3.ax.tick_params(labelsize=17,
                     # width=2
                     )


plt.subplots_adjust(left=0.13, right=0.97,
                    top=0.95, bottom=0.07,
                    hspace=0.4)


labels=['(a)', '(b)', '(c)']
equation_names = [r' $\bar{w}$,  $\bar{v}$,  and  $\bar{w}$', r' $\bar{\theta}$', r' $\frac{\partial \bar{v}}{\partial t}$']
unit_text = [r'$\mathrm{m \, s^{-1}}$', 'K', r'$\mathrm{m \, s^{-1} h^{-1}}$']
for i, ax in zip(range(3), [ax1, ax2, ax3]):
    ax.text(0.0, 1.02, labels[i], transform=ax.transAxes,
            fontsize=23, fontfamily='Times New Roman',
            # fontweight='bold',
            va='bottom', ha='left')


    ax.text(0.08, 1.01, equation_names[i], transform=ax.transAxes,
            fontsize=28, fontfamily='Times New Roman',
            va='bottom', ha='left')


    ax.text(1.0, 1.02, unit_text[i], transform=ax.transAxes,
            fontsize=23, fontfamily='Times New Roman',
            va='bottom', ha='right')


    ax.xaxis.set_major_locator(MultipleLocator(50))

    ax.xaxis.set_minor_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.yaxis.set_minor_locator(MultipleLocator(1))

    ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
    ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')


    ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
    ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)



plt.show()

