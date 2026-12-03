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

def planview_u_high(da1, da2, da3, da4, namz=101):

    da1 = np.mean(da1[24:33, :101, :], axis=0)
    da2 = np.mean(da2[24:33, :101, :], axis=0)
    da3 = np.mean(da3[24:33, :101, :], axis=0)
    da4 = np.mean(da4[24:33, :101, :], axis=0)

    datas = [da1, da2, da3, da4]

    # figure settings
    fig = plt.figure(figsize=(11, 10))
    titles = [r'(a) u$\prime$ (n=1)',
              r'(b) u$\prime$ (n=1)',
              r'(c) u$\prime$ (n=1)',
              r'(d) u$\prime$ (n=1)']
    texts = [r'$p\prime$',
             r'$\theta\prime$',
             r'$F_\theta\prime$',
             r'$F_\lambda\prime$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    cmap1 = cmaps.MPL_RdBu
    cmap1 = cmap1.reversed()
    cmap2 = cmaps.BlueWhiteOrangeRed

    # grid settings
    r = np.arange(namz) * dx / 1000  # km
    # deg = np.deg2rad(np.linspace(0, 360, 361))
    deg = np.linspace(0, 360, 361)
    # new_deg = np.linspace(1, 360, 360)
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
                           levels=np.arange(-4, 4 + .1, 0.5),
                           # cmap='RdBu_r',
                           cmap=cmap1,
                           norm=mcolors.CenteredNorm())
        ct = ax.contour(X, Y, da,
                         levels=[-4, -3, -2, -1, 1, 2, 3, 4],
                         linewidths=1,
                         colors='black'
                         )

        ct0 = ax.contour(X, Y, da,
                        levels=[0],
                        colors='green',
                         linewidths=1.5,
                        )

        if i == 0:
            cax2 = fig.add_axes([0.94, 0.2, 0.02, 0.6])  # (left, bottom, width, height)
            cbar = fig.colorbar(cf, cax=cax2,
                         pad=0.3,
                         orientation='vertical', )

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

    plt.subplots_adjust(left=0.1, right=0.9,
                        top=0.93, bottom=0.1,
                        wspace=0.35,
                        hspace=0.32
                        )

    plt.show()


def planview_u_low(da1, da2, da3, da4, namz=101):

    da1 = np.mean(da1[1:3, :101, :], axis=0)
    da2 = np.mean(da2[1:3, :101, :], axis=0)
    da3 = np.mean(da3[1:3, :101, :], axis=0)
    da4 = np.mean(da4[1:3, :101, :], axis=0)
    datas = [da1, da2, da3, da4]

    print(np.min(da1), np.max(da1))
    print(np.min(da2), np.max(da2))
    print(np.min(da3), np.max(da3))
    print(np.min(da4), np.max(da4))

    # figure settings
    fig = plt.figure(figsize=(11.5, 10))
    titles = [r'(a) u$\prime$ (n=1)',
              r'(b) u$\prime$ (n=1)',
              r'(c) u$\prime$ (n=1)',
              r'(d) u$\prime$ (n=1)']
    texts = [r'$p\prime$',
             r'$\theta\prime$',
             r'$F_\theta\prime$',
             r'$F_\lambda\prime$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }

    # cmap2 = cmaps.BlueWhiteOrangeRed
    # cmap2 = cmaps.MPL_RdBu
    cmap2 = 'bwr'
    # cmap2 = cmaps.MPL_BrBG
    # cmap2 = cmap2.reversed()
    # cmap2 = cmaps.NCV_blu_red

    # grid settings
    r = np.arange(namz) * dx / 1000  # km
    # deg = np.deg2rad(np.linspace(0, 360, 361))
    deg = np.linspace(0, 360, 361)
    # new_deg = np.linspace(1, 360, 360)
 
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
        tt = titles[i]
        ax = axes[i]
        da = datas[i]

        cf = ax.contourf(X, Y, da,
                           # levels=np.arange(-2.5, 2.5 + .1, 0.5),
                         levels=np.arange(-2.5, 2.5 + .1, 0.1),
                         # cmap='RdBu_r',
                           cmap=cmap2,
                           norm=mcolors.CenteredNorm())
        ct = ax.contour(X, Y, da,
                         # levels=np.arange(-2.5, 2.5 + .1, 0.5),
                        levels=[-2.5, -2, -1.5, -1, -0.5, 0.5, 1, 1.5, 2, 2.5],
                         colors='black',
                        # colors='lightgreen',
                        linewidths=1
                         )
        ax.contour(X, Y, da,
                   levels=[0],
                   colors='g',
                   # colors='lightgreen',
                   linewidths=1.5
                   )
        # cl = ax.clabel(ct,
        #                  levels=[0],
        #                  )
        if i == 0:
            cax2 = fig.add_axes([0.91, 0.2, 0.02, 0.6])  # (left, bottom, width, height)
            cbar = fig.colorbar(cf, cax=cax2,
                         pad=0.3,
                         orientation='vertical')
            cbar.set_ticks(np.arange(-2.5, 2.5 + .1, 0.5))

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

    plt.subplots_adjust(left=0.1, right=0.87,
                        top=0.93, bottom=0.1,
                        wspace=0.35,
                        hspace=0.32
                        )

    plt.show()


def planview_w(da1, da2, da3, da4, namz=101):
    da1 = np.mean(da1[1:5, :namz, :], axis=0)
    da2 = np.mean(da2[1:5, :namz, :], axis=0)
    da3 = np.mean(da3[1:5, :namz, :], axis=0)
    da4 = np.mean(da4[1:5, :namz, :], axis=0)
    datas = [da1, da2, da3, da4]
    print(np.min(da1), np.max(da1))
    print(np.min(da2), np.max(da2))
    print(np.min(da3), np.max(da3))
    print(np.min(da4), np.max(da4))

    # figure settings
    fig = plt.figure(figsize=(11, 10))
    titles = [r'(a) w$\prime$ (n=1)',
              r'(b) w$\prime$ (n=1)',
              r'(c) w$\prime$ (n=1)',
              r'(d) w$\prime$ (n=1)']
    texts = [r'$p\prime$',
              r'$\theta\prime$',
              r'$F_\theta\prime$',
              r'$F_\lambda\prime$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }

    cmap1 = cmaps.BlWhRe
    # cmap1 = cmaps.MPL_BrBG


    # grid settings
    r = np.arange(namz) * dx / 1000  # km
    # deg = np.deg2rad(np.linspace(0, 360, 361))
    deg = np.linspace(0, 360, 361)
    # new_deg = np.linspace(1, 360, 360)
    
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
        tt = titles[i]
        ax = axes[i]
        da = datas[i]

        cf = ax.contourf(X, Y, da,
                           levels=np.arange(-0.4, 0.4 + 0.0001, 0.005),
                           # cmap='RdBu_r',
                           cmap=cmap1,
                           norm=mcolors.CenteredNorm())
        ct = ax.contour(X, Y, da,
                           levels=np.arange(-0.4, 0.4, 0.05),
                        # levels=[-0.3, -0.25, -0.2, -0.15, -0.1, -0.05,  0.05, 0.1, 0.15, 0.2, 0.25, 0.3],
                        # levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                        # levels=[ -0.1, 0.1],
                        colors='black',
                          linewidths=0.5
                         )
        ax.contour(X, Y, da,
                   levels=[0],
                   colors='g',
                   linewidths=1
                   )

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

        if i == 0:
            cax = fig.add_axes([0.915, 0.2, 0.02, 0.6])  # (left, bottom, width, height)
            cbar = fig.colorbar(cf, cax=cax,
                         pad=0.3,
                         orientation='vertical')
            cbar.set_ticks(np.arange(-0.4, 0.4 + .1, 0.1))

    plt.subplots_adjust(left=0.1, right=0.89,
                        top=0.93, bottom=0.1,
                        wspace=0.35,
                        hspace=0.32
                        )

    plt.show()


def planview_w_high(da1, da2, da3, da4, namz=101):
    da1 = np.mean(da1[18:23, :namz, :], axis=0)
    da2 = np.mean(da2[18:23, :namz, :], axis=0)
    da3 = np.mean(da3[18:23, :namz, :], axis=0)
    da4 = np.mean(da4[18:23, :namz, :], axis=0)
    datas = [da1, da2, da3, da4]
    print(np.min(da1), np.max(da1))
    print(np.min(da2), np.max(da2))
    print(np.min(da3), np.max(da3))
    print(np.min(da4), np.max(da4))

    # figure settings
    fig = plt.figure(figsize=(11, 10))
    titles = [r'(a) w$\prime$ (n=1)',
              r'(b) w$\prime$ (n=1)',
              r'(c) w$\prime$ (n=1)',
              r'(d) w$\prime$ (n=1)']
    texts = [r'$p\prime$',
             r'$\theta\prime$',
             r'$F_\theta\prime$',
             r'$F_\lambda\prime$']
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }

    cmap1 = cmaps.MPL_RdBu
    cmap1 = cmap1.reversed()

    # grid settings
    r = np.arange(namz) * dx / 1000  # km
    # deg = np.deg2rad(np.linspace(0, 360, 361))
    deg = np.linspace(0, 360, 361)
    # new_deg = np.linspace(1, 360, 360)
    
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
        tt = titles[i]
        ax = axes[i]
        da = datas[i]

        cf = ax.contourf(X, Y, da,
                         levels=np.arange(-0.8, 0.8 + 0.0001, 0.1),
                         # cmap='RdBu_r',
                         cmap=cmap1,
                         norm=mcolors.CenteredNorm())
        ct = ax.contour(X, Y, da,
                        levels=np.arange(-0.8, 0.8 + 0.0001, 0.2),
                        colors='black',
                        linewidths=0.5
                        )
        ax.contour(X, Y, da,
                   levels=[0],
                   colors='g',
                   linewidths=1
                   )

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

        if i == 0:
            cax = fig.add_axes([0.915, 0.2, 0.02, 0.6])  # (left, bottom, width, height)
            cbar = fig.colorbar(cf, cax=cax,
                                pad=0.3,
                                orientation='vertical')
            # cbar.set_ticks(np.arange(-0.4, 0.4 + .1, 0.1))

    plt.subplots_adjust(left=0.1, right=0.89,
                        top=0.93, bottom=0.1,
                        wspace=0.35,
                        hspace=0.32
                        )
    plt.show()

def pie_master(pie):
    masterPie = np.zeros((mkx, namz, 361))
    masterPie[:, :, :-1] = pie
    masterPie[:, :, -1] = pie[:, :, 0]
    return masterPie


# 主程序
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

    newdir = rf"resubmit1"


    u_prs = np.load(newdir + r'\u_prs.npy')  # (41, 101, 360)
    w_prs = np.load(newdir + r'\w_prs.npy')
    u_th = np.load(newdir + r'\u_th.npy')
    w_th = np.load(newdir + r'\w_th.npy')
    u_hdia = np.load(newdir + r'\u_hdia.npy')
    w_hdia = np.load(newdir + r'\w_hdia.npy')
    u_mts = np.load(newdir + r'\u_mts.npy')
    w_mts = np.load(newdir + r'\w_mts.npy')

    u_prs = pie_master(u_prs)
    w_prs = pie_master(w_prs)
    u_hdia = pie_master(u_hdia)
    w_hdia = pie_master(w_hdia)
    u_mts = pie_master(u_mts)
    w_mts = pie_master(w_mts)
    u_th = pie_master(u_th)
    w_th = pie_master(w_th)


    planview_u_high(u_prs, u_th, u_hdia, u_mts)
    planview_u_low(u_prs, u_th, u_hdia, u_mts)

    planview_w(w_prs, w_th, w_hdia, w_mts, 68)
    planview_w_high(w_prs, w_th, w_hdia, w_mts, 68)
    print(grid_z[1:5], grid_z[18:23])


