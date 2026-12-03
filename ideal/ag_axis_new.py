import numpy as np
import cmaps
from matplotlib import colors, gridspec
from matplotlib.ticker import MultipleLocator
from pandas.plotting import boxplot
from scipy.interpolate import RectBivariateSpline
import matplotlib as mpl
from matplotlib.colors import ListedColormap
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'



def read_averesultth(nr, nz, filename):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype=np.float32)
    adu = data[0: nr * nz].reshape((nz, nr)).T
    adw = data[nr * nz: 2 * nr * nz].reshape((nz, nr)).T
    return adu, adw


nd = 360
nr = 301
nz = 41
r = np.arange(0, 1000 * 301, 1000)
z = np.arange(0, 500 * 41, 500)

f = r"sym.dat"
data = np.fromfile(f, dtype=np.float32)

hsu = data[0: nr * nz].reshape((nz, nr)).T
hsw = data[nr * nz: 2 * nr * nz].reshape((nz, nr)).T
mmtsu = data[9 * nr * nz: 10 * nr * nz].reshape((nz, nr)).T
mmtsw = data[10 * nr * nz: 11 * nr * nz].reshape((nz, nr)).T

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
mmtsu, mmtsw = boundary(mmtsu, mmtsw)

#######################colormap#########################################
cmap1 = cmaps.GMT_polar
# cmap1 = cmaps.BlueWhiteOrangeRed
newcolors_r = cmap1(np.linspace(0, 1, 16))  
newcmap_r = ListedColormap(newcolors_r[::1])

# cmap2 = cmaps.cmp_flux
cmap2 = cmaps.GMT_polar
# cmap2 = cmaps.BlueWhiteOrangeRed
newcolors_z = cmap2(np.linspace(0, 1, 20))  
newcmap_z = ListedColormap(newcolors_z[::1])  
###########################################################################

def crosssection1():
    fig, axes = plt.subplots(3, 2, figsize=(14, 16))
    axes = axes.ravel()
    
    
    plt.rcParams.update({'font.size': 16})

    vars = np.array([(hsu + mmtsu), (hsw + mmtsw), hsu, hsw, mmtsu, mmtsw])
    titles = ['(a) ADV   u$^{\prime}$', '(b) ADV   w$^{\prime}$', '(c) ADV$_v$   u$^{\prime}$', '(d) ADV$_v$   w$^{\prime}$', r'(e) ADV$_\theta$   u$^{\prime}$', r'(f) ADV$_\theta$   w$^{\prime}$']
    for i in range(len(vars)):
        print(titles[i])
        print(np.max(vars[i]), np.min(vars[i]))
        ax = axes[i]

        bwith = 1
        ax.spines['bottom'].set_linewidth(bwith)
        ax.spines['left'].set_linewidth(bwith)
        ax.spines['top'].set_linewidth(bwith)
        ax.spines['right'].set_linewidth(bwith)

        if i % 2 == 0:
            cf = ax.contourf(r[:201]/1e3, z[:13]/1e3, vars[i][:201, :13].T,
                             levels=np.arange(-2, 2 + .0001, .4),
                             cmap=newcmap_r,
                             # cmap='RdBu_r',
                             norm=colors.CenteredNorm(),
                             )

            ct = ax.contour(cf, colors='k', linewidths=1,
                            levels=np.arange(-2, 2. + .4, .4),
                            )
            clabels = ax.clabel(ct,
                                inline=True, colors='k',
                                use_clabeltext=True, fontsize=20)
            # ax.contour(cf, colors='k', linewidths=0.4,
            #            levels=np.arange(-2.4, 2.1 + .4, .6)
            #            )

            if i == 0:
                cax1 = fig.add_axes([0.11, 0.04, 0.305, 0.02 ]) #  (left, bottom, width, height)
                cbar1 = fig.colorbar(cf, cax=cax1,
                             pad=0.2,
                             ticks=np.arange(-2, 2 + .001, .8),
                             orientation='horizontal',
                             )
                cbar1.ax.tick_params(labelsize=22, width=1, length=4) 

        else:
            cf = ax.contourf(r[:201] / 1e3, z[:13] / 1e3, vars[i][:201, :13].T,
                             levels=np.arange(-.12, .2 + .04, .04),
                             # levels=np.arange(-.24, .24 + .04, .04),
                             cmap=cmaps.NCV_blue_red,
                             norm=colors.TwoSlopeNorm(vmin=-0.48, vcenter=0, vmax=0.24),
                             )
            ct = ax.contour(cf, colors='k', linewidths=1,
                            levels=np.arange(-.16, .24 + .04, .08),
                            )
            clabels = ax.clabel(ct,
                                inline=True, colors='k',
                                use_clabeltext=True, fontsize=20)
            ax.contour(cf, colors='k', linewidths=0.4,
                       levels=np.arange(-.12, .24 + .04, .08),
                       )
            if i == 1:
                # cax2 = fig.add_axes([0.92, 0.05, 0.02, 0.9])
                cax2 = fig.add_axes([0.605, 0.04, 0.305, 0.02 ])  # (left, bottom, width, height)
                cbar2 = fig.colorbar(cf, cax=cax2,
                             pad=0.2,
                             ticks=np.arange(-.24, .24 + .04, .08),
                             # orientation='vertical',
                             orientation='horizontal',
                             )
                cbar2.ax.tick_params(labelsize=22, width=1, length=4) 

        if i==3:
            ct2 = ax.contour(cf, colors='k', linewidths=0.001,
                            levels=[0.16, ],
                            )
            clabels2 = ax.clabel(ct2,
                                inline=True, colors='k',
                                 manual=[(35, 2)],
                                use_clabeltext=True, fontsize=20)
        
            for text in clabels2:
                text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0})
        if i == 0:
            ct22 = ax.contour(cf, colors='k', linewidths=0.001,
                             levels=[1.6, ],
                             )
            clabels22 = ax.clabel(ct22,
                                 inline=True, colors='k',
                                 manual=[(49, 2.3)],
                                 use_clabeltext=True, fontsize=20)
          
            for text in clabels22:
                text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0})
      
        for text in clabels:
            text.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'pad': 0})



        ax.xaxis.set_major_locator(MultipleLocator(50))

        ax.xaxis.set_minor_locator(MultipleLocator(10))
        ax.yaxis.set_major_locator(MultipleLocator(2))
        ax.yaxis.set_minor_locator(MultipleLocator(0.5))
        # if i in [4, 5]:
        #     ax.set_xlabel('Radius (km)', fontsize=13, fontproperties='Times New Roman')
        # if i in [0, 2, 4]:
        #     ax.set_ylabel('Height (km)', fontsize=13, fontproperties='Times New Roman')

        ax.set_xlabel('Radius (km)', fontsize=25, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=25, fontproperties='Times New Roman')

        # title_font = {
        #     'fontsize': 24,
        #     'fontfamily': 'Times New Roman',
        #     'fontweight': 'bold'
        # }
        # ax.set_title(titles[i] ,
        #               fontdict=title_font,
        #               loc='left')

        labels = ['(a) $u^{\prime}$ by ADV', '(b) $w^{\prime}$ by ADV', '(c) $u^{\prime}$ by ', '(d) $w^{\prime}$ by ', '(e) $u^{\prime}$ by ', '(f) $w^{\prime}$ by ']
        equation_names = [r'', r'',
                          r'${\frac{\partial}{\partial z}[\bar{\xi}(\bar{u}\zeta^\prime+\bar{w}\frac{\partial v^\prime}{\partial z})]}$',
                          r'${\frac{\partial}{\partial z}[\bar{\xi}(\bar{u}\zeta^\prime+\bar{w}\frac{\partial v^\prime}{\partial z})]}$',
                          r'${-\frac{\partial}{\partial r}[\frac{g}{\bar{\theta}}(\bar{u}\frac{\partial\theta^\prime}{\partial r}+\bar{w}\frac{\partial\theta^\prime}{\partial z})]}$',
                          r'${-\frac{\partial}{\partial r}[\frac{g}{\bar{\theta}}(\bar{u}\frac{\partial\theta^\prime}{\partial r}+\bar{w}\frac{\partial\theta^\prime}{\partial z})]}$',]

        ax.text(0.0, 1.01, labels[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.text(0.25, 1.01, equation_names[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='left')

        ax.text(1.0, 1.01, r'$\mathrm{m \, s^{-1}}$', transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=23)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)


    plt.subplots_adjust(left=0.07, right=0.95,
                        wspace=0.2,
                        hspace=0.49,
                        top=0.95, bottom=0.13)

    plt.show()


crosssection1()
