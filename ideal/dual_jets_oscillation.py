import numpy as np
from matplotlib import colors, gridspec
from matplotlib.ticker import MultipleLocator
from pandas.plotting import boxplot
from scipy.interpolate import RectBivariateSpline
import matplotlib.pyplot as plt
import cmaps
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'


def read_averesultth(nr, nz, filename):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype=np.float32)

    adu = data[0: nr * nz].reshape((nz, nr)).T
    adw = data[nr * nz: 2 * nr * nz].reshape((nz, nr)).T
    return adu, adw


dir = r"dual_Vag.dat"
nd = 360
nr = 301
nz = 41
r = np.arange(0, 1000 * 301, 1000)
z = np.arange(0, 500 * 41, 500)

hsu, hsw = read_averesultth( nr, nz, dir)

def boundary(u, w):
    u[:, 0] = np.zeros_like((301,))
    u[:, -1] = np.zeros((301,))
    u[0, :] = np.zeros((41,))
    w[:, 0] = np.zeros((301,))
    w[:, -1] = np.zeros((301,))
    w[0, :] = np.zeros((41,))
    w[-1, :] = np.zeros((41,))
    return u, w

hsu, hsw = boundary(hsu, hsw)


def crosssection1():
    cmap1 = cmaps.GMT_polar
    cmap2 = cmaps.NCV_blue_red
    fig, axes = plt.subplots(1, 2, figsize=(15, 6))
    axes = axes.ravel()


    plt.rcParams.update({'font.size': 16})

    vars = np.array([hsu, hsw])
    titles = ['(a) Osc   u$^{\prime}$', '(b) Osc   w$^{\prime}$']
    labels = ['(a)', '(b)']

    equation_names = [r' $u{\prime}$ by oscillation', r' $w{\prime}$ by oscillation']
    unit_text = [r'$\mathrm{m \, s^{-1}}$', r'$\mathrm{m \, s^{-1}}$']
    for i in range(len(vars)):
        print(titles[i])
        print(np.max(vars[i]), np.min(vars[i]))
        ax = axes[i]
        if i % 2 == 0:
            cf = ax.contourf(r[:101]/1e3, z[:21]/1e3, vars[i][:101, :21].T,
                             levels=np.arange(-1.1, 1.1, .2),
                             cmap=cmap1,
                             norm=colors.CenteredNorm(),)
            if i == 0:
                # rect : tuple (left, bottom, width, height
                cax1 = fig.add_axes([0.42, 0.15, 0.017, 0.755])
                cbar1 = fig.colorbar(cf, cax=cax1,
                             pad=0.3,
                             # ticks=np.append(np.arange(-2.8, 0, .4), np.arange(0.2, 2.8 + .2, .4)),
                             # ticks=[-2.8, -2, -1.2, -0.4, .4, 1.2, 2, 2.8],
                             orientation='vertical')
                cbar1.ax.tick_params(labelsize=20, width=1, length=4)

        else:
            cf = ax.contourf(r[:101] / 1e3, z[:21] / 1e3, vars[i][:101, :21].T,
                             levels=np.arange(-.09, .11, .02),
                             cmap=cmap2,
                             norm=colors.CenteredNorm(), )
            if i == 1:
                cax2 = fig.add_axes([0.92, 0.15, 0.017, 0.755])
                cbar2 = fig.colorbar(cf, cax=cax2,
                             pad=0.3,
                             ticks=np.arange(-.07, .11 + .2, .04),
                             orientation='vertical')
                cbar2.ax.tick_params(labelsize=20, width=1, length=4)

        c = ax.contour(cf, colors='k', linewidths=.5, zorder=1)
        ax.plot(35, 1,
                '*',
                markersize=15,
                alpha=1,
                markerfacecolor='yellow',
                markeredgecolor='purple',
                markeredgewidth=1.5,
                zorder=2)

        ax.plot(35, 5,
                '*',
                markersize=15,
                alpha=1,
                markerfacecolor='yellow',
                markeredgecolor='purple',
                markeredgewidth=1.5,
                zorder=2)

        ax.plot(35, 3,
                'o',
                markersize=12,
                alpha=1,
                markerfacecolor='yellowgreen',
                markeredgecolor='purple',
                markeredgewidth=1.5,
                zorder=2)


        ax.xaxis.set_major_locator(MultipleLocator(20))

        ax.xaxis.set_minor_locator(MultipleLocator(5))
        ax.yaxis.set_major_locator(MultipleLocator(2))
        ax.yaxis.set_minor_locator(MultipleLocator(0.5))

        ax.set_xlabel('Radius (km)', fontsize=23, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=23, fontproperties='Times New Roman')

        ax.text(0.0, 1.01, labels[i], transform=ax.transAxes,
                fontsize=28, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')


        ax.text(0.08, 1.01, equation_names[i], transform=ax.transAxes,
                fontsize=28, fontfamily='Times New Roman',
                va='bottom', ha='left')


        ax.text(1.0, 1.01, unit_text[i], transform=ax.transAxes,
                fontsize=28, fontfamily='Times New Roman',
                va='bottom', ha='right')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

    plt.subplots_adjust(left=0.07, right=0.89,
                        wspace=0.5,
                        hspace=0.3,
                        top=0.9, bottom=0.15)

    plt.show()


crosssection1()


