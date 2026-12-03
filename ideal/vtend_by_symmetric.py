import numpy as np
from matplotlib import colors, gridspec
from matplotlib.ticker import MultipleLocator
from pandas.plotting import boxplot
from rasterio.env import local
from scipy.interpolate import RectBivariateSpline
import matplotlib.pyplot as plt
import cmaps
import matplotlib as mpl
from matplotlib.colors import ListedColormap
from sympy.benchmarks.bench_meijerint import alpha

plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

def read_averesultth(n, nr, nz, filename):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype=np.float32)
    # 分割数据并转置
    ad = data[(n - 1) * nr * nz: n * nr * nz].reshape((nz, nr)).T
    return ad


check = r"sym.dat"
nd = 360
nr = 301
nz = 41
r = np.arange(0, 1000 * 301, 1000)
z = np.arange(0, 500 * 41, 500)

vag_vtend = read_averesultth(3, nr, nz, check)
ptag_vtend = read_averesultth(12, nr, nz, check)



def boundary(w):
    w[:, 0] = np.zeros((301,))
    w[:, -1] = np.zeros((301,))
    w[0, :] = np.zeros((41,))
    w[-1, :] = np.zeros((41,))
    return w

vag_vtend = boundary(vag_vtend) * 3600
ptag_vtend = boundary(ptag_vtend) * 3600


#######################colormap#########################################
# cmap1 = cmaps.GMT_polar
cmap1 = cmaps.BlueWhiteOrangeRed
newcolors_r = cmap1(np.linspace(0, 1, 16))
newcmap_r = ListedColormap(newcolors_r[::1])

cmap2 = cmaps.cmp_flux
# cmap2 = cmaps.GMT_polar
# cmap2 = cmaps.BlueWhiteOrangeRed
newcolors_z = cmap2(np.linspace(0, 1, 20))
newcmap_z = ListedColormap(newcolors_z[::1])
###########################################################################


def crosssection1():
    fig, axes = plt.subplots(1, 2, figsize=(12, 6))
    axes = axes.ravel()

    plt.rcParams.update({'font.size': 16})

    vars = np.array([vag_vtend, ptag_vtend])
    titles = [r'(a) ADV$_v$   $\frac{\partial{v^{\prime}}}{\partial t}$', r'(b) ADV$_\theta$   $\frac{\partial{v^{\prime}}}{\partial t}$']
    for i in range(len(vars)):
        print(titles[i])
        ax = axes[i]

        cf = ax.contourf(r[:151]/1e3, z[:13]/1e3, vars[i][:151, :13].T,
                         levels=np.arange(-12, 12 + .1, 2),
                         cmap=newcmap_r,
                         norm=colors.CenteredNorm(),)
        if i == 0:
            cax1 = fig.add_axes([0.32, 0.08, 0.4, 0.04 ])
            cbar = fig.colorbar(cf, cax=cax1,
                         pad=0.3,
                         orientation='horizontal')
            cbar.ax.tick_params(labelsize=20, width=1, length=4)
            cs_zero = ax.contour(r[:151] / 1e3, z[:13] / 1e3, vars[i][:151, :13].T,
                                 levels=[0], colors='k', linewidths=1)
            clabels00 = ax.clabel(cs_zero, fontsize=16, colors='k',
                                  manual=[(40, 5)], fmt='0')

        c = ax.contour(r[:151]/1e3, z[:13]/1e3, vars[i][:151, :13].T,
                       levels=np.arange(-10, 10 + .1, 4),
                       colors='k',
                       linewidths=0.5
                       )
        cc = ax.contour(r[:151]/1e3, z[:13]/1e3, vars[i][:151, :13].T,
                         levels=np.arange(-8, 10 + .1, 4),
                        colors='k',
                        linewidths=1
                        )
        clabels = ax.clabel(cc, inline=True, colors='k', use_clabeltext=True, fontsize=16)

        for text in clabels:
            text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0, 'boxstyle': 'square,pad=0',
                           'alpha': 0.8})

        for text in clabels00:
            text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0, 'boxstyle': 'square,pad=0',
                           'alpha': 0.8})

        ax.xaxis.set_major_locator(MultipleLocator(50))

        ax.xaxis.set_minor_locator(MultipleLocator(10))
        ax.yaxis.set_major_locator(MultipleLocator(2))
        ax.yaxis.set_minor_locator(MultipleLocator(0.5))

        ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')


        labels = [r'(a) $\frac{\partial{v^{\prime}}}{\partial t}$ by ', r'(b) $\frac{\partial{v^{\prime}}}{\partial t}$ by ']
        equation_names = [
                          r'${\frac{\partial}{\partial z}[\bar{\xi}(\bar{u}\zeta^\prime+\bar{w}\frac{\partial v^\prime}{\partial z})]}$',
                          r'${-\frac{\partial}{\partial r}[\frac{g}{\bar{\theta}}(\bar{u}\frac{\partial\theta^\prime}{\partial r}+\bar{w}\frac{\partial\theta^\prime}{\partial z})]}$', ]

        ax.text(0.0, 1.01, labels[i], transform=ax.transAxes,
                fontsize=22, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.text(0.255, 1.01, equation_names[i], transform=ax.transAxes,
                fontsize=20, fontfamily='Times New Roman',
                va='bottom', ha='left')

        ax.text(1.0, 1.01, r'$\mathrm{m \, s^{-1} h^{-1}}$', transform=ax.transAxes,
                fontsize=22, fontfamily='Times New Roman',
                va='bottom', ha='right')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

    plt.subplots_adjust(left=0.08, right=0.97,
                        wspace=0.22,
                        top=0.85, bottom=0.26)


    plt.show()


crosssection1()
