import numpy as np
import matplotlib.pyplot as plt
import cmaps
import matplotlib.colors as mcolors
from matplotlib.ticker import MultipleLocator

plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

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


def read_polarphys(filename, namz=101, mkx=41, t=24):
    with open(filename, 'rb') as f:

        data = np.fromfile(f, dtype='>f4')
    # np.savetxt('tk.txt', data)

    tk = data[0: namz * mkx * t * 360].reshape((t, mkx, namz, 360))
    w = data[namz * mkx * t * 360: 2 * namz * mkx * t * 360].reshape((t, mkx, namz, 360))
    hdia = data[2 * namz * mkx * t * 360: 3 * namz * mkx * t * 360].reshape((t, mkx, namz, 360))
    pres = data[3 * namz * mkx * t * 360: 4 * namz * mkx * t * 360].reshape((t, mkx, namz, 360))
    u = data[4 * namz * mkx * t * 360: 5 * namz * mkx * t * 360].reshape((t, mkx, namz, 360))
    v = data[5 * namz * mkx * t * 360: 6 * namz * mkx * t * 360].reshape((t, mkx, namz, 360))
    rho = data[6 * namz * mkx * t * 360: 7 * namz * mkx * t * 360].reshape((t, mkx, namz, 360))

    return tk, w, hdia, pres, u, v, rho



def read_FRphys2(filename, namz=101, mkx=41, t=24, wn=5):
    with open(filename, 'rb') as f:

        data = np.fromfile(f, dtype='>f4')
    # np.savetxt('tk.txt', data)

    va1 = data[0: namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    va2 = data[namz * mkx * t * 360 * wn: 2 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    va3 = data[2 * namz * mkx * t * 360 * wn: 3 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    va4 = data[3 * namz * mkx * t * 360 * wn: 4 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))

    return va1, va2, va3, va4


def crosssection(da1, da2, namz=68, dx=3, mkx=41):
    plt.figure(figsize=(11, 5))
    ax1 = plt.subplot(121)
    ax2 = plt.subplot(122)
    axes = [ax1, ax2]
    datas = [da1, da2]

    titles = ['(a) $v_{ag}$', r'(b) $\theta_{ag}$']
    unit_text = ['m s$^{-1}$', 'K']
    cmaplist = [cmaps.BlueWhiteOrangeRed, cmaps.BlAqGrWh2YeOrReVi22]
    for i in range(2):
        ax = axes[i]
        title = titles[i]
        data = datas[i]
        cf = ax.contourf(np.arange(namz) * dx, levels[:31],
                          data[:31, :68],
                          norm=mcolors.CenteredNorm(),
                          cmap=cmaplist[i])
        ct = ax.contour(cf,
                        colors='k',
                        linewidths=1,)
        cbar = plt.colorbar(cf)
        cbar.ax.tick_params(labelsize=17,
                             # width=2
                             )

        title_font = {
            'fontsize': 25,
            'fontfamily': 'Times New Roman',
        }

        ax.set_title(
            title,
            fontdict=title_font,
            loc='left')

        ax.text(1.0, 1, unit_text[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')

        ax.xaxis.set_major_locator(MultipleLocator(50))

        ax.xaxis.set_minor_locator(MultipleLocator(10))
        ax.yaxis.set_major_locator(MultipleLocator(5))
        ax.yaxis.set_minor_locator(MultipleLocator(1))

        ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.set_xlim(0, 200)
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

    grid_r = np.arange(namz) * 3000
    grid_z = np.array(levels) * 1000

    filename = r"19avephys.dat"


    tk, w, hdia, pres, u, v, rho = read_avephys2(filename, namz, mkx, t)
    pres = pres * 1e2
    th = tk * (1e5/pres)**(287/1004.5)

    th = np.mean(th, axis=0)

    with open(r"gradientwinds.dat", 'rb') as f:
        data = np.fromfile(f, dtype='>f4')
    vgg = data[0: namz * mkx].reshape((mkx, namz))
    vag = data[namz * mkx: 2 * namz * mkx].reshape((mkx, namz))
    thg = data[2 * namz * mkx: 3 * namz * mkx].reshape((mkx, namz))
    rhog = data[3 * namz * mkx: 4 * namz * mkx].reshape((mkx, namz))

    thag = th - thg

    crosssection(vag, thag)

