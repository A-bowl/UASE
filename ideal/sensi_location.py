import matplotlib.pyplot as plt
import numpy as np
import matplotlib.colors as mcolors
from matplotlib.ticker import MultipleLocator
from matplotlib.gridspec import GridSpec
import cmaps
import cmaps
from scipy.interpolate import make_interp_spline


plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'

# grids
gridZ = 20000.  # (m) Ztop
gridR = 300000.
dr, dz = 1000, 500
Nr, Nz = int(gridR/dr), int(gridZ/dz)
num_r = Nr + 1
num_z = Nz + 1
grid_r = np.arange(0, gridR + .1, dr)
grid_z = np.arange(0, gridZ + .1, dz)


def heat_source_Nolan2007_rz(r, z):
    heat_max = 18 / 3600  # K/s
    rb = 35 * 1e3  # m
    zb = 5 * 1e3  # m ******
    sigma_r = 12 * 1e3  # m
    sigma_z = 4 * 1e3  # m ******
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    heat_source = heat_max * np.exp(-((rr - rb) / sigma_r) ** 2 - ((zz - zb) / sigma_z) ** 4)

    return heat_source


def force2(r, z):
    F_max = - 6 / 3600 #
    rb = 20 * 1e3  # m  ****
    zb = 0  # m
    sigma_r = 13e3  # m  ****
    sigma_z = 0.5e3  # m
    rr = np.zeros((len(grid_r), len(grid_z)))
    zz = np.zeros_like(rr)
    for i in range(len(grid_r)):
        zz[i, :] = z
    for i in range(len(grid_z)):
        rr[:, i] = r
    F = F_max * np.exp(-((rr - rb) / sigma_r) ** 2 - (zz / sigma_z) ** 4)
    return F

def crosssection(data, title, namz=301, dx=1, mkx=41):
    plt.figure(figsize=(8, 6))
    ax = plt.subplot(111)
    cf = ax.contourf(np.arange(namz) * dx, np.arange(mkx) * 0.5,
                      data,
                     # np.arange(-33, 24 + .1, 3),
                     # levels=np.arange(-2e-10, 2.2e-10, 2e-11),
                      norm=mcolors.CenteredNorm(),
                      cmap='RdBu_r')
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
        # 'fontweight': 'bold'
    }

    ax.set_title(
        title,
        fontdict=title_font,
        loc='left')

    ax.xaxis.set_major_locator(MultipleLocator(50))

    ax.xaxis.set_minor_locator(MultipleLocator(10))
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.yaxis.set_minor_locator(MultipleLocator(1))

    ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
    ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')


    ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
    ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

    plt.subplots_adjust(bottom=0.15,)
    plt.show()



mmts = force2(grid_r, grid_z)
hs = heat_source_Nolan2007_rz(grid_r, grid_z)
hs = hs * 3600
ax3mmts = mmts * 3600



deg = np.linspace(0, 359, 360)
rad = np.deg2rad(deg)



jmmts = np.real(mmts[np.newaxis, :, :] * np.exp(1j * rad[:, np.newaxis, np.newaxis]))
jhs = np.real(hs[np.newaxis, :, :] * np.exp(1j * rad[:, np.newaxis, np.newaxis]))




def read_midtermoutcome(mix, mkx, filename1):
    with open(filename1, 'rb') as f1:
        dataa = np.fromfile(f1, dtype=np.float32)

    v_ = dataa[2 * mix * mkx: 3 * mix * mkx].reshape((mkx, mix)).T
    mmts = dataa[3 * mix * mkx: 4 * mix * mkx].reshape((mkx, mix)).T
    return v_, mmts


def read_averesultth(mix, mkx, filename):
    with open(filename, 'rb') as f:
        data = np.fromfile(f, dtype=np.float32)
   
    u = data[0: mix * mkx].reshape((mkx, mix)).T
    w = data[mix * mkx: 2 * mix * mkx].reshape((mkx, mix)).T
    vt1 = data[2 * mix * mkx: 3 * mix * mkx].reshape((mkx, mix)).T
    vt2 = data[3 * mix * mkx: 4 * mix * mkx].reshape((mkx, mix)).T
    v_tendency = data[4 * mix * mkx: 5 * mix * mkx].reshape((mkx, mix)).T
    # th_tendency = data[5 * mix * mkx: 6 * mix * mkx].reshape((mkx, mix)).T
    return u, w, vt1, vt2, v_tendency


mix = 301
mkx = 41
radius = [10,15,20,25,30,35,40,50,60,70,80,90,100,110,120,130,140,150]
strings = [f"{i:03d}" for i in radius]
v1_max = []
v2_max = []

vt_hs_rmw = np.zeros((mix, mkx))
vt_ms_rmw = np.zeros((mix, mkx))
max_ = 0
for i, n in zip(strings, radius):
    dir3 = r"onlyheat_loc_r" + i + ".dat"
    dir4 = r"onlymmts_loc_r" + i + ".dat"
    u1, w1, _, _, v_tendency = read_averesultth(mix, mkx, dir3)
    v_tendency2, mmts = read_midtermoutcome(mix, mkx, dir4)
    v_tendency2 = v_tendency2 + mmts


    if n == 35:
        vt_hs_rmw = v_tendency
        vt_ms_rmw = v_tendency2

    v1_max.append(v_tendency.max())
    # v2_max.append(v_tendency2.max())
    v2_max.append(v_tendency2.min())

# print(np.array(v1_max)*3600)
# print(np.array(v2_max)*3600)

deg = np.linspace(0, 360, 361)
rad = np.deg2rad(deg)

jvt_hs = np.real(vt_hs_rmw[np.newaxis, :, :] * np.exp(1j * rad[:, np.newaxis, np.newaxis]))
jvt_mmts = np.real(vt_ms_rmw[np.newaxis, :, :] * np.exp(1j * rad[:, np.newaxis, np.newaxis]))

# grid settings
r = np.arange(mix)  # km
new_deg = np.deg2rad(deg)

# T, R = np.meshgrid(deg, r)
T, R = np.meshgrid(new_deg, r)
X = R * np.sin(T)
Y = R * np.cos(T)



def combine2():
    fig = plt.figure(figsize=(14, 10))
    cmap1 = cmaps.BlueWhiteOrangeRed

    labels = ['(a)', '(c)']
    equation_names = [r' $F_{\theta}^{\prime}$', r' $F_{\lambda}^{\prime}$']
    unit_text = ["$\mathrm{K \,h^{-1}}$", "$\mathrm{m \,s^{-1} \,h^{-1}}$"]

    ax1 = plt.axes((0.07, 0.6, 0.35, 0.35))
    ax2 = plt.axes((0.54, 0.6, 0.42, 0.35))
    ax3 = plt.axes((0.07, 0.1, 0.35, 0.35))
    ax4 = plt.axes((0.54, 0.1, 0.42, 0.35))



    c1 = ax1.contourf(grid_r[:101] / 1e3, grid_z[:31] / 1e3, hs[:101, :31].T,
                     # cmap='RdYlBu_r',
                      cmap=cmap1,
                      # levels=np.arange(1.5, 9 + .1, 1.5),
                     norm=mcolors.CenteredNorm(),
                     # linewidths=3
                     )
    cbar1 = plt.colorbar(c1,
                        ax=ax1,
                        orientation='vertical',
                        aspect=17
                        )
    cbar1.ax.tick_params(labelsize=20, width=1, length=4)

    X_Y_Spline1 = make_interp_spline(radius, np.array(v1_max) * 3600)
    X1 = np.linspace(np.min(radius), np.max(radius), 500)
    Y1 = X_Y_Spline1(X1)

    ax2.plot(radius,
             np.array(v1_max) * 3600,
             color='#d6604d',
             marker='^',
             linewidth=0,
             )

    ax2.plot(X1, Y1,
             color='#d6604d',
             linewidth=2.5,
             label=r'Max V Tendency'
             )

    c2 = ax3.contourf(grid_r[:101] / 1e3, grid_z[:11] / 1e3, ax3mmts[:101, :11].T,
                     #  levels=np.arange(-56, -8 + .1, 8),
                     # cmap='RdYlBu_r',
                      cmap=cmap1,
                     norm=mcolors.CenteredNorm(),
                     # linewidths=3
                     )
    cbar2 = plt.colorbar(c2,
                        ax=ax3,
                        orientation='vertical',
                        aspect=17,
                        )
    cbar2.ax.tick_params(labelsize=20, width=1, length=4)

    #
    X_Y_Spline2 = make_interp_spline(radius, np.array(v2_max) * 3600)
    X2 = np.linspace(np.min(radius), np.max(radius), 500)
    Y2 = X_Y_Spline2(X2)

    ax4.plot(radius, np.array(v2_max) * 3600,
             color='#4393c3',
             marker='o',
             linewidth=0,
             )
    ax4.plot(X2, Y2,
             color='#4393c3',
             linewidth=2.5,
             label=r'Max V Tendency'
             )

    for i, ax in zip(range(2), [ax1, ax3]):

        ax.xaxis.set_major_locator(MultipleLocator(20))
        ax.xaxis.set_minor_locator(MultipleLocator(5))
        ax.yaxis.set_major_locator(MultipleLocator(5))
        ax.yaxis.set_minor_locator(MultipleLocator(1))

        ax.set_xlabel('Radius (km)', fontsize=25, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=25, fontproperties='Times New Roman')
        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.text(0.0, 1.0, labels[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.text(0.1, 1.0, equation_names[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='left')

        ax.text(1.0, 1.0, unit_text[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')
    ax3.yaxis.set_major_locator(MultipleLocator(1))
    ax3.yaxis.set_minor_locator(MultipleLocator(0.2))

    ax2.yaxis.set_major_locator(MultipleLocator(2))
    # ax4.yaxis.set_major_locator(MultipleLocator(25))


    labels_1 = ['(b) Heat source location', '(d) Momentum source location']
    ylabels = ['Maximum Wind Tendency', 'Minimum Wind Tendency']
    for i, ax in zip(range(2), [ax2, ax4]):
        ax.grid(which='major',
                 ls='--',
                 alpha=0.5)

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.xaxis.set_major_locator(MultipleLocator(30))

        ax.xaxis.set_minor_locator(MultipleLocator(5))
        ax.set_xlabel('Radius (km)', fontsize=25, fontproperties='Times New Roman')
        ax.set_ylabel(ylabels[i], fontsize=22, fontproperties='Times New Roman')
        ax.set_xlim(0, 150)

        ax.text(0.0, 1.0, labels_1[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.axvline(35,
                    # linestyle='dashdot',
                   linestyle='--',
                    color='k',
                    linewidth=2)



    ax1.axvline(35,
                linestyle='--',
                color='black',
                linewidth=2)
    text_style = dict(size=25, color='black')
    # ax1.text(37, 12, 'RMW', **text_style)

    ax3.axvline(35,
                linestyle='--',
                color='black',
                linewidth=2)


    plt.show()


def mj_response2():

    da1 = jvt_hs[:, :, 1].T * 3600
    da2 = jvt_mmts[:, :, 0].T * 3600
    print(np.min(da1), np.max(da1))
    print(np.min(da2), np.max(da2))

    heights = np.arange(mkx) * 0.5
    print(heights[1], heights[0], 'km')

    # figure settings
    fig = plt.figure(figsize=(13, 6))

    cmap1 = cmaps.GMT_polar



    cf_levels = np.arange(-8, 8 + .1, 1)

    # ----------------higher levels-------------------------
    ax1 = plt.subplot(1, 2, 1)
    cf1 = ax1.contourf(X, Y, da1,
                       levels=cf_levels,
                       # extend='both',
                       # cmap='RdBu_r',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct = ax1.contour(cf1,
                     colors='black',
                     linewidths=0.8
                     )


    ax2 = plt.subplot(1, 2, 2)
    cf2 = ax2.contourf(X, Y, da2,
                       levels=cf_levels,
                       cmap=cmap1,
                       extend='both',
                       norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(cf2,
                      colors='black',
                      linewidths=0.8
                      )

    cax1 = fig.add_axes([0.92, 0.15, 0.02, 0.75])  # (left, bottom, width, height)
    fig.colorbar(cf1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')

    labels = [r'(a) $\frac{\partial{v^{\prime}}}{\partial t}$ by ',
              r'(b) $\frac{\partial{v^{\prime}}}{\partial t}$ by ']
    equation_names = [
        r'${\frac{\partial}{\partial r}(\frac{g}{\bar{\theta}}F_\theta^\prime)}$',
        r'${-\frac{\partial}{\partial z}(\bar{\xi}F_\nu^\prime)}$',
    ]
    axes = [ax1, ax2]

    for i in range(2):
        ax = axes[i]
        ax.xaxis.set_major_locator(MultipleLocator(50))
  
        ax.xaxis.set_minor_locator(MultipleLocator(10))
        ax.yaxis.set_major_locator(MultipleLocator(50))
        ax.yaxis.set_minor_locator(MultipleLocator(10))

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.set_xlim(-100, 100)
        ax.set_ylim(-100, 100)

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')


        ax.text(0.0, 1.0, labels[i], transform=ax.transAxes,
                fontsize=23, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.text(0.3, 1.0, equation_names[i], transform=ax.transAxes,
                fontsize=23, fontfamily='Times New Roman',
                va='bottom', ha='left')

        ax.text(1.0, 1.0, r'$\mathrm{m \, s^{-1} h^{-1}}$', transform=ax.transAxes,
                fontsize=23, fontfamily='Times New Roman',
                va='bottom', ha='right')

        plt.subplots_adjust(left=0.1, right=0.9,
                            top=0.9, bottom=0.15,
                            wspace=0.3,
                            hspace=0.3
                            )



    plt.show()

def mj_response2_sources(da1=hs, da2=ax3mmts, namz=mix, dx=1, mkx=41):
    levels = np.arange(mkx) * 0.5
    plt.figure(figsize=(11, 5))
    ax1 = plt.subplot(121)
    ax2 = plt.subplot(122)
    axes = [ax1, ax2]
    datas = [da1.T, da2.T]

    cmap1 = cmaps.BlueWhiteOrangeRed


    # unit_text = ['K h$^{-1}$', 'm s$^{-1}$h$^{-1}$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    cmaplist = [cmaps.BlueWhiteOrangeRed, cmaps.BlueWhiteOrangeRed]

    labels = ['(a)', '(b)']
    equation_names = [r' $F_{\theta}^{\prime}$', r' $F_{\lambda}^{\prime}$']
    unit_text = ["$\mathrm{K \,h^{-1}}$", "$\mathrm{m \,s^{-1} \,h^{-1}}$"]

    for i in range(2):
        ax = axes[i]
        ax.axvline(35,
                    linestyle='--',
                    color='black',
                    linewidth=2)
        text_style = dict(size=25, color='black')

        ax.text(0.0, 1.0, labels[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.text(0.1, 1.0, equation_names[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='left')

        ax.text(1.0, 1.0, unit_text[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')

        if i == 0:
            cf = ax.contourf(np.arange(namz) * dx, levels,
                             datas[i][:, :],
                             norm=mcolors.CenteredNorm(),
                             cmap=cmaplist[i])
            ax.yaxis.set_major_locator(MultipleLocator(5))
            ax.yaxis.set_minor_locator(MultipleLocator(1))
            ax.set_ylim(0, 15)

        else:
            cf = ax.contourf(np.arange(namz) * dx, levels[:],
                             datas[i][:, :],
                             norm=mcolors.CenteredNorm(),
                             cmap=cmaplist[i])
            ax.yaxis.set_major_locator(MultipleLocator(1))
            ax.yaxis.set_minor_locator(MultipleLocator(0.2))
            ax.set_ylim(0, 5)
        ct = ax.contour(cf,
                        colors='k',
                        linewidths=1, )
        cbar = plt.colorbar(cf)
        cbar.ax.tick_params(labelsize=17,
                            # width=2
                            )

        ax.xaxis.set_major_locator(MultipleLocator(50))
  
        ax.xaxis.set_minor_locator(MultipleLocator(10))

        ax.set_xlim(0, 100)

        ax.set_xlabel('Radius (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Height (km)', fontsize=20, fontproperties='Times New Roman')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=18)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

    plt.subplots_adjust(bottom=0.15,
                        left=0.1, right=0.95)


    plt.show()

def _mark_extreme(ax, Z, X, Y, mode='max'):

    if mode == 'max':
        idx = np.unravel_index(np.nanargmax(Z), Z.shape)
    else:
        idx = np.unravel_index(np.nanargmin(Z), Z.shape)

    if np.ndim(X) == 2:
        x_ext, y_ext = X[idx], Y[idx]
    else:
        x_ext, y_ext = X[idx[1]], Y[idx[0]]

    ax.plot(
        x_ext, y_ext,
        marker='*',
        linestyle='None',
        markersize=18,
        markerfacecolor='yellow',
        markeredgecolor='red',
        markeredgewidth=1.0,
        zorder=20
    )

def mj_response2_vtends(da1=vt_hs_rmw, da2=vt_ms_rmw):
    fig = plt.figure(figsize=(15, 10))

    da1 = jvt_hs[:, :, 1] * 3600
    da2 = jvt_mmts[:, :, 0] * 3600

    cmap1 = cmaps.BlueWhiteOrangeRed

    ax2 = plt.axes((0.1, 0.6, 0.4, 0.34))
    ax1 = plt.axes((0.62, 0.6, 0.26, 0.34))
    ax4 = plt.axes((0.1, 0.1, 0.4, 0.34))
    ax3 = plt.axes((0.62, 0.1, 0.26, 0.34))


    c1 = ax1.contourf(X, Y,  da1.T,
                     # cmap='RdYlBu_r',
                      cmap=cmap1,
                      levels=np.arange(-8, 8 + .1, 1),
                     norm=mcolors.CenteredNorm(),
                     # linewidths=3
                     )

    # _mark_extreme(ax1, da1.T, X, Y, mode='max')

    cax1 = fig.add_axes([0.92, 0.25, 0.02, 0.55])  # (left, bottom, width, height)
    cbar1 = fig.colorbar(c1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')
    cbar1.ax.tick_params(labelsize=20,)

    X_Y_Spline1 = make_interp_spline(radius, np.array(v1_max) * 3600)
    X1 = np.linspace(np.min(radius), np.max(radius), 500)
    Y1 = X_Y_Spline1(X1)

    ax2.plot(radius,
             np.array(v1_max) * 3600,
             color='#d6604d',
             marker='^',
             linewidth=0,
             )

    ax2.plot(X1, Y1,
             color='#d6604d',
             linewidth=2.5,
             label=r'Max V Tendency'
             )

    c2 = ax3.contourf(X, Y, da2.T,
                     levels=np.arange(-8, 8 + .1, 1),
                     # cmap='RdYlBu_r',
                      cmap=cmap1,
                     norm=mcolors.CenteredNorm(),
                     # linewidths=3
                     )

    # _mark_extreme(ax3, da2.T, X, Y, mode='min')

    #
    X_Y_Spline2 = make_interp_spline(radius, np.array(v2_max) * 3600)
    X2 = np.linspace(np.min(radius), np.max(radius), 500)
    Y2 = X_Y_Spline2(X2)

    ax4.plot(radius, np.array(v2_max) * 3600,
             color='#4393c3',
             marker='o',
             linewidth=0,
             )
    ax4.plot(X2, Y2,
             color='#4393c3',
             linewidth=2.5,
             label=r'Max V Tendency'
             )

    labels = [r'(b) $\frac{\partial{v^{\prime}}}{\partial t}$  ',
              r'(d) $\frac{\partial{v^{\prime}}}{\partial t}$  ']
    equation_names = [
        r'${\frac{\partial}{\partial r}(\frac{g}{\bar{\theta}}F_\theta^\prime)}$',
        r'${-\frac{\partial}{\partial z}(\bar{\xi}F_\nu^\prime)}$',
    ]
    for i, ax in zip(range(2), [ax1, ax3]):

        ax.xaxis.set_major_locator(MultipleLocator(50))

        ax.xaxis.set_minor_locator(MultipleLocator(10))
        ax.yaxis.set_major_locator(MultipleLocator(50))
        ax.yaxis.set_minor_locator(MultipleLocator(10))

        ax.set_xlabel('Distance from Center (km)', fontsize=25, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=25, fontproperties='Times New Roman')

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.text(0.0, 1.0, labels[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.text(1.0, 1.0, r'$\mathrm{m \, s^{-1} h^{-1}}$', transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                va='bottom', ha='right')


    labels_1 = ['(a) Heat source location', '(c) Momentum source location']
    ylabels = ['Maximum Wind Tendency', 'Minimum Wind Tendency']
    for i, ax in zip(range(2), [ax2, ax4]):
        ax.grid(which='major',
                 ls='--',
                 alpha=0.5)

        ax.tick_params(axis="both", which="major", direction="out", width=1, length=8, labelsize=20)
        ax.tick_params(axis="both", which="minor", direction="out", width=1, length=4)

        ax.xaxis.set_major_locator(MultipleLocator(30))

        ax.xaxis.set_minor_locator(MultipleLocator(5))
        ax.set_xlabel('Radius (km)', fontsize=25, fontproperties='Times New Roman')
        ax.set_ylabel(ylabels[i], fontsize=22, fontproperties='Times New Roman')
        ax.set_xlim(0, 150)

        ax.text(0.0, 1.0, labels_1[i], transform=ax.transAxes,
                fontsize=25, fontfamily='Times New Roman',
                # fontweight='bold',
                va='bottom', ha='left')

        ax.axvline(35,
                    # linestyle='dashdot',
                   linestyle='--',
                    color='k',
                    linewidth=2)

    ax1.set_xlim(-100, 100)
    ax1.set_ylim(-100, 100)
    ax3.set_xlim(-100, 100)
    ax3.set_ylim(-100, 100)


    plt.show()



mj_response2_sources()
mj_response2_vtends()