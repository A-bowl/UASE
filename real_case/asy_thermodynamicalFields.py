import numpy as np
import matplotlib.pyplot as plt
import struct
import os
import matplotlib.colors as mcolors
import cmaps
from matplotlib.ticker import MultipleLocator
from pandas.plotting import boxplot

plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

plt.rcParams.update({'font.size': 18})



def read_FRphys2(filename, namz=101, mkx=41, t=24, wn=5):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype='>f4')
    # np.savetxt('tk.txt', data)

    va1 = data[0: namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    va2 = data[namz * mkx * t * 360 * wn: 2 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    va3 = data[2 * namz * mkx * t * 360 * wn: 3 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    va4 = data[3 * namz * mkx * t * 360 * wn: 4 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))

    return va1, va2, va3, va4
def read_FRphys(filename, namz=101, mkx=41, t=24, wn=5):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype='>f4')
    # np.savetxt('tk.txt', data)

    w = data[0: namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    u = data[namz * mkx * t * 360 * wn: 2 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))
    v = data[2 * namz * mkx * t * 360 * wn: 3 * namz * mkx * t * 360 * wn].reshape((t, mkx, namz, 360, 5))

    return w, u, v


def crosssection(da1, da2, da3, da4, namz=360, dx=1, mkx=41):
    da1 = np.mean(da1[:, 13:21, :], axis=1)
    da2 = np.mean(da2[:, 13:21, :], axis=1)
    da3 = np.mean(da3[:, 13:21, :], axis=1)
    da4 = np.mean(da4[:, 13:21, :], axis=1)
    print((np.arange(101)*3)[13:21])

    datas = [da1, da2, da3, da4]

    plt.figure(figsize=(12, 8))
    ax1 = plt.subplot(221)
    ax2 = plt.subplot(222)
    ax3 = plt.subplot(223)
    ax4 = plt.subplot(224)

    axes = [ax1, ax2, ax3, ax4]
    titles = [r'(a) $p\prime$ (n=1)', r'(b) $\theta\prime$ (n=1)',
              r'(c) $F_{\theta}\prime$ (n=1)', r'(d) $F_{\lambda}\prime$ (n=1)']
    unit_text = ['hPa', 'K', 'K h$^{-1}$', 'm s$^{-1}$h$^{-1}$']
    cmaplist=[cmaps.hotcolr_19lev,
              cmaps.hotcold_18lev,
              cmaps.NCV_blu_red,
              cmaps.BlueWhiteOrangeRed
              ]


    for i in range(4):
        ax = axes[i]
        title = titles[i]
        data = datas[i]
        if i != 3:
            cf = ax.contourf(np.arange(namz) * dx, levels,
                             data,
                             # np.arange(-33, 24 + .1, 3),
                             # levels=np.arange(-2e-10, 2.2e-10, 2e-11),
                             norm=mcolors.CenteredNorm(),
                             cmap=cmaplist[i])
            ct = ax.contour(cf,
                            colors='k',
                            linewidths=1, )

            ax.yaxis.set_major_locator(MultipleLocator(5))
            ax.yaxis.set_minor_locator(MultipleLocator(1))

        else:
            cf = ax.contourf(np.arange(namz) * dx, levels[:11],
                              data[:11, :],
                             # np.arange(-33, 24 + .1, 3),
                             # levels=np.arange(-2e-10, 2.2e-10, 2e-11),
                              norm=mcolors.CenteredNorm(),
                              cmap=cmaplist[i])
            ax.yaxis.set_major_locator(MultipleLocator(1))
            ax.yaxis.set_minor_locator(MultipleLocator(0.2))
            ct = ax.contour(np.arange(namz) * dx, levels[:11],
                              data[:11, :],
                            levels=[-1.2, -0.9, -0.6, -0.3, 0.3, 0.6, 0.9, 1.2],
                            colors='k',
                            linewidths=1,)
        cbar = plt.colorbar(cf)
        cbar.ax.tick_params(labelsize=17,
                             # width=2
                             )

        title_font = {
            'fontsize': 25,
            'fontfamily': 'Times New Roman',
            # 'fontweight': 'bold'
        }

        ax.set_title(
            title,
            fontdict=title_font,
            loc='left')
        ax.text(1.0, 1.0, unit_text[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')

        ax.xaxis.set_major_locator(MultipleLocator(50))

        ax.xaxis.set_minor_locator(MultipleLocator(10))


        ax.set_xlabel('Azimuth (°)', fontsize=20, fontproperties='Times New Roman')
        ax.set_xlim(0, 360)
        ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')

        # 显示副刻度线
        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

    plt.subplots_adjust(bottom=0.1, top=0.95,
                        left=0.08, right=1,
                        wspace=0.18, hspace=0.44)

    plt.show()


def pie_master(pie):
    masterPie = np.zeros((mkx, namz, 361))
    masterPie[:, :, :-1] = pie
    masterPie[:, :, -1] = pie[:, :, 0]
    return masterPie

def planviews(da1, da2, da3, da4, namz=68):

    datas = [da1, da2, da3, da4]

    # figure settings
    fig = plt.figure(figsize=(11.5, 10))
    titles = [r'(a) $p\prime$ (n=1)',
             r'(b) $\theta\prime$ (n=1)',
             r'(c) $F_\theta\prime$ (n=1)',
             r'(d) $F_\lambda\prime$ (n=1)']
    texts = ['hPa', 'K', 'K h$^{-1}$', 'm s$^{-1}$h$^{-1}$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    cmaplist = [cmaps.hotcolr_19lev,
                cmaps.hotcold_18lev,
                cmaps.NCV_blu_red,
                cmaps.BlueWhiteOrangeRed
                ]

    # grid settings
    r = np.arange(namz) * 3 # km
    # deg = np.deg2rad(np.linspace(0, 360, 361))
    deg = np.linspace(0, 360, 361)

    new_deg = np.deg2rad(deg)

    # T, R = np.meshgrid(deg, r)
    T, R = np.meshgrid(new_deg, r)
    X = R * np.sin(T)
    Y = R * np.cos(T)

    # ----------------higher levels-------------------------
    ax1 = plt.subplot(2, 2, 1)
    ax2 = plt.subplot(2, 2, 2)
    ax3 = plt.subplot(2, 2, 3)
    ax4 = plt.subplot(2, 2, 4)



    axes = [ax1, ax2, ax3, ax4]
    for i in range(4):
        da = datas[i]
        tt = titles[i]
        ax = axes[i]

        cf = ax.contourf(X, Y, da,
                           # levels=np.arange(-4, 4 + .1, 0.5),
                           # cmap='RdBu_r',
                           cmap=cmaplist[i],
                           norm=mcolors.CenteredNorm())
        ct = ax.contour(cf,
            # X, Y, da,
                         # levels=[-4, -3, -2, -1, 1, 2, 3, 4],
                         linewidths=1,
                         colors='black'
                         )

        ct0 = ax.contour(X, Y, da,
                        levels=[0],
                        colors='green',
                         linewidths=1.5,
                        )

        cbar = plt.colorbar(cf)
        # cbar.ax.tick_params(labelsize=17,
        #                     # width=2
        #                     )

        ax.xaxis.set_major_locator(MultipleLocator(100))

        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.yaxis.set_major_locator(MultipleLocator(100))
        ax.yaxis.set_minor_locator(MultipleLocator(20))

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')

        ax.set_title(tt,
                     fontdict=title_font,
                     loc='left')
        ax.text(1.0, 1.0, texts[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')

        ax.set_xlim(-200, 200)
        ax.set_ylim(-200, 200)

    plt.subplots_adjust(left=0.1, right=0.97,
                        top=0.93, bottom=0.1,
                        wspace=0.28,
                        hspace=0.38
                        )

    plt.show()






if __name__ == "__main__":

    # 参数设置
    namz = 101
    mkx = 41
    dx = 3.0  # km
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
    wavenb = 1
    grid_r = np.arange(101)*3000

    fn_FR_thermal = r"fourier_output_5_thermalField_p06.dat"
    tk_FR, pres_FR, hdia_FR, mts_FR = read_FRphys2(fn_FR_thermal, namz, mkx, 24)  # ((t, mkx, namz, 360, 5))


    tk_FR = np.mean(tk_FR, axis=0)[:, :, :, wavenb]
    pres_FR = np.mean(pres_FR, axis=0)[:, :, :, wavenb]
    hdia_FR = np.mean(hdia_FR, axis=0)[:, :, :, wavenb]
    mts_FR = np.mean(mts_FR, axis=0)[:, :, :, wavenb]

    crosssection(pres_FR, tk_FR, hdia_FR*3600, mts_FR*3600)
    #
    tk_FR = pie_master(tk_FR)
    pres_FR =  pie_master(pres_FR)
    hdia_FR = pie_master(hdia_FR)
    mts_FR = pie_master(mts_FR)


    planviews(pres_FR[10, :68, :], tk_FR[32, :68, :], (hdia_FR * 3600)[10, :68, :], (mts_FR * 3600)[0, :68, :])






