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


def calc_mmts(uu, vv, rhor, ustar, mean_pblh=511):
    p = 0.6
    bll = mean_pblh
    usfc = np.sqrt(uu[0, :] ** 2 + vv[0, :] ** 2)

    # 和 Fortran where/elsewhere 一致：只对 usfc>=0.5 计算 tao，避免除零
    tao = np.zeros_like(usfc)
    mask = usfc >= 0.5
    tao[mask] = - (rhor[0, mask] * ustar[mask] ** 2) * (vv[0, mask] / usfc[mask])

    bmmts_ust = np.zeros_like(uu)

    for k in range(2):
        z = k * dz
        bmmts_ust[k, :] = 2 / bll * (1 - z / bll) ** p * tao
    return bmmts_ust

def crosssectionfor2(da1, da2,  namz=68, dx=3, mkx=41):
    plt.figure(figsize=(11, 5))
    ax1 = plt.subplot(121)
    ax2 = plt.subplot(122)
    axes = [ax1, ax2]
    datas = [da1, da2]


    titles = ['(a) Diabatic heating', '(b) Momentum source']
    # unit_text = ['K h$^{-1}$', 'm s$^{-1}$h$^{-1}$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    cmaplist = [cmaps.BlueDarkRed18, cmaps.BlueWhiteOrangeRed]
    for i in range(2):
        ax = axes[i]
        if i == 0:
            cf = ax.contourf(np.arange(namz) * dx, levels,
                             datas[i][:, :68],
                             norm=mcolors.CenteredNorm(),
                             cmap=cmaplist[i])
            ax.yaxis.set_major_locator(MultipleLocator(5))
            ax.yaxis.set_minor_locator(MultipleLocator(1))

        else:
            cf = ax.contourf(np.arange(namz) * dx, levels[:11],
                             datas[i][:11, :68],
                             norm=mcolors.CenteredNorm(),
                             cmap=cmaplist[i])
            ax.yaxis.set_major_locator(MultipleLocator(1))
            ax.yaxis.set_minor_locator(MultipleLocator(0.2))
        ct = ax.contour(cf,
                        colors='k',
                        linewidths=1, )
        cbar = plt.colorbar(cf)
        cbar.ax.tick_params(labelsize=17,
                            # width=2
                            )

        ax.xaxis.set_major_locator(MultipleLocator(50))

        ax.xaxis.set_minor_locator(MultipleLocator(10))

        ax.set_xlim(0, 200)

        ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.set_title(
            titles[i],
            fontdict=title_font,
            loc='left')

    plt.subplots_adjust(bottom=0.15,
                        left=0.1, right=0.95)


    plt.show()



if __name__ == "__main__":

    namz = 101
    mkx = 41
    t = 24
    dx = 3000.0  # m
    dz = 500.0
    fcori = 0.0000498815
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
    hour = 18
    select_t = hour - 1

    grid_r = np.arange(namz) * 3000
    grid_z = np.array(levels) * 1000

    with open(rf"19PBLavephys.dat", 'rb') as f:
        data = np.fromfile(f, dtype='>f4')
    ust = data[2 * namz * t: 3 * namz * t].reshape((t, namz))

    ust = np.mean(ust, axis=0)


    filename = r"19avephys.dat"
    tk, w, hdia, pres, u, v, rho = read_avephys2(filename, namz, mkx, t)
    u = np.mean(u, axis=0)
    v = np.mean(v, axis=0)
    rho = np.mean(rho, axis=0)
    hdia = np.mean(hdia, axis=0)

    filename2 = r"19_alltime_jmmts_p06.dat"
    with open(filename2, 'rb') as f:
        data = np.fromfile(f, dtype='>f4')
    po_mts = data[0 : 360 * namz * mkx * t].reshape((t, mkx, namz, 360))

    mts = np.mean(np.mean(po_mts, axis=0), axis=2)

    py_mmts = calc_mmts(u, v, rho, ust)

    crosssectionfor2(hdia * 3600, mts * 3600)

