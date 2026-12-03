import numpy as np
import pandas as pd
import cmaps
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
plt.rcParams['font.family'] = 'Times New Roman'

plt.rcParams.update({'font.size': 18})


def read_avephys2(filename, namz=101, mkx=41, t=24):

    with open(filename, 'rb') as f:

        data = np.fromfile(f, dtype='>f4')

    tk = data[0 : namz * mkx * t].reshape((t, mkx, namz))
    w = data[namz * mkx * t : 2 * namz * mkx * t].reshape((t, mkx, namz))
    hdia = data[2 * namz * mkx * t : 3 * namz * mkx * t].reshape((t, mkx, namz))
    pres = data[3 * namz * mkx * t : 4 * namz * mkx * t].reshape((t, mkx, namz))
    u = data[4 * namz * mkx * t : 5 * namz * mkx * t].reshape((t, mkx, namz))
    v = data[5 * namz * mkx * t : 6 * namz * mkx * t].reshape((t, mkx, namz))
    rho = data[6 * namz * mkx * t: 7 * namz * mkx * t].reshape((t, mkx, namz))

    return tk, w, hdia, pres, u, v, rho


mrx = 101
mkx = 41
t = 24
dx = 3000.0  # m

levels = [0.05000,
   0.50000,
   1.00000,
   1.50000,
   2.00000,
   2.50000,
   3.00000,
   3.50000,
   4.00000,
   4.50000,
   5.00000,
   5.50000,
   6.00000,
   6.50000,
   7.00000,
   7.50000,
   8.00000,
   8.50000,
   9.00000,
   9.50000,
  10.00000,
  10.50000,
  11.00000,
  11.50000,
  12.00000,
  12.50000,
  13.00000,
  13.50000,
  14.00000,
  14.50000,
  15.00000,
  15.50000,
  16.00000,
  16.50000,
  17.00000,
  17.50000,
  18.00000,
  18.50000,
  19.00000,
  19.50000,
  20.00000]

grid_r = np.arange(mrx) * dx
grid_z = np.array(levels) * 1000

filename = r"19avephys.dat"
tk, _, _, pres, _, v, _ = read_avephys2(filename, mrx, mkx, t)
pres = pres * 1e2
th = tk * (1e5/pres)**(287/1004.5)

th = np.mean(th, axis=0).T
pres = np.mean(pres, axis=0).T
v = np.mean(v, axis=0).T


title_font = {
    'fontsize': 25,
    'fontfamily': 'Times New Roman',
    # 'fontweight': 'bold'
}

#######################################################333
fig = plt.figure(figsize=(13, 5))

ax1 = plt.subplot(122)
ct3 = ax1.contour(grid_r[:68]/1e3, grid_z/1e3, v[:68, :].transpose((1, 0)),
                  colors='k', linewidths=1.5)
clabels1 = ax1.clabel(ct3, inline=True, colors='k', use_clabeltext=True, fontsize=15)


anom_th = th - np.mean(th, axis=0)[np.newaxis, :]

anom_cf = ax1.contourf(grid_r[:68] / 1e3, grid_z / 1e3, anom_th[:68, :].transpose((1, 0)),
                     levels=np.arange(2, 18 + .1, 2),
                     cmap='RdYlBu_r',
                      norm=mcolors.CenteredNorm(),
                       )
ct2 = ax1.contour(grid_r[:68] / 1e3, grid_z / 1e3, th[:68, :].transpose((1, 0)),
                # levels=np.arange(300, 430 + .1, 20),
                     colors='r',
                      linewidths=1,

                )
clabels2 = ax1.clabel(ct2, colors='r',
                      fontsize=17,
                    # levels=np.arange(300, 430 + .1, 20),
                      )

ct2222 = ax1.contour(anom_cf,
                linewidths=0)



cax1 = fig.add_axes([0.93, 0.15, 0.02, 0.75])  # (left, bottom, width, height)
fig.colorbar(anom_cf, cax=cax1,
             pad=0.3,
             orientation='vertical')

ax2 = plt.subplot(121)

ax3 = ax2.twinx()
ax2.plot(grid_r[:68] / 1e3, v[:68, 0],
         color='b', linewidth=1.5,
         label=r'Surface $v$')

ax2.axvline(45, linewidth=1.5, color='k', linestyle='--')
ax3.plot(grid_r[:68] / 1e3, pres[:68, 0] / 1e2,
         color='r', linewidth=1.5,
         label=r'Surface $p$')
legend_font = {"family" : "Times New Roman", "size": 20,
               # "weight": "bold"
               }
fig.legend(loc='lower right', bbox_to_anchor=(0.4, 0.15), frameon=False,
           prop=legend_font)


labels=[r'(b)', '(a)']
equation_names = [r' $v$, $\theta$ and anomaly ', ' Surface $v$ and $p$ ']
# unit_text = [r'$\mathrm{m \, s^{-1}}$', 'K']
unit_text = ['', '']
for i, ax in zip(range(2), [ax1, ax2]):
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
    if i == 0:
        ax.yaxis.set_major_locator(MultipleLocator(5))
        ax.yaxis.set_minor_locator(MultipleLocator(1))
        ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')


    ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
    ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)
    ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
    ax.set_xlim(0, 200)

ax2.set_ylabel('Tangential wind (m s$^{-1}$)', fontsize=20, fontproperties='Times New Roman')
ax3.set_ylabel('Pressure (hPa)', fontsize=20, fontproperties='Times New Roman')
ax2.yaxis.set_major_locator(MultipleLocator(10))
ax2.yaxis.set_minor_locator(MultipleLocator(2))
ax3.yaxis.set_major_locator(MultipleLocator(10))
ax3.yaxis.set_minor_locator(MultipleLocator(2))

plt.subplots_adjust(left=0.07, right=0.9,
                    top=0.9, bottom=0.15,
                    wspace=0.4)

plt.show()
