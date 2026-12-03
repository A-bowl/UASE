import numpy as np
import pandas as pd
import cmaps
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
from mpmath import extend

plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams.update({'font.size': 18})


def planview_u(da3, da4, da1, da2, namz=68):
    # figure settings
    fig = plt.figure(figsize=(11, 10))
    titles = [
              r'(a) u$\prime$ (n=1)              COUP',
              r'(b) u$\prime$ (n=1)              UASE',
                r'(c) u$\prime$ (n=1)              COUP',
                r'(d) u$\prime$ (n=1)              UASE',
            ]
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    # cmap1 = cmaps.GMT_polar
    cmap2 = cmaps.MPL_RdBu
    cmap2 = cmap2.reversed()
    # cmap2 = cmaps.BlueWhiteOrangeRed
    cmap1 = 'bwr'
    # cmap2 = cmaps.MPL_RdBu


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
    cf1 = ax1.contourf(X, Y, da1,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       # cmap='RdBu_r',
                       extend='both',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct = ax1.contour(X, Y, da1,
                     levels=[-6, -4.5, -3, -1.5, 1.5, 3.0, 4.5, 6.0],
                     colors='black',
                linewidths=1
                     )
    ax1.contour(X, Y, da1,
                levels=[0],
                colors='green',
                linewidths=1.5
                )


    ax2 = plt.subplot(2, 2, 2)
    cf2 = ax2.contourf(X, Y, da2,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       # cmap='RdBu_r',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(X, Y, da2,
                       levels=[-6, -4.5, -3, -1.5, 1.5, 3.0, 4.5, 6.0],
                      colors='black',
                linewidths=1
                      )
    ax2.contour(X, Y, da2,
            levels=[0],
            colors='green',
            linewidths=1.5
            )

    cax1 = fig.add_axes([0.92, 0.57, 0.02, 0.357])  # (left, bottom, width, height)
    fig.colorbar(cf1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')

    ax3 = plt.subplot(2, 2, 3)
    cf3 = ax3.contourf(X, Y, da3,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       extend='both',
                       # cmap='RdBu_r',
                       cmap=cmap2,
                       norm=mcolors.CenteredNorm())
    ct3 = ax3.contour(X, Y, da3,
                     levels=[-6, -4.5, -3, -1.5, 1.5, 3.0, 4.5, 6.0],
                      colors='black',
                linewidths=1
                     )
    ax3.contour(X, Y, da3,
                levels=[0],
                colors='green',
                linewidths=1.5
                )



    ax4 = plt.subplot(2, 2, 4)
    cf4 = ax4.contourf(X, Y, da4,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       # cmap='RdBu_r',
                       cmap=cmap2,
                       norm=mcolors.CenteredNorm())
    ct4 = ax4.contour(X, Y, da4,
                     levels=[-6, -4.5, -3, -1.5, 1.5, 3.0, 4.5, 6.0],
                      colors='black',
                linewidths=1
                     )
    ax4.contour(X, Y, da4,
                levels=[0],
                colors='green',
                linewidths=1.5
                )


    cax2 = fig.add_axes([0.92, 0.1, 0.02, 0.357])  # (left, bottom, width, height)
    fig.colorbar(cf3, cax=cax2,
                 pad=0.3,
                 orientation='vertical')



    for ax, tt in zip([ax1, ax2, ax3, ax4], titles):
        ax.xaxis.set_major_locator(MultipleLocator(100))
        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.yaxis.set_major_locator(MultipleLocator(100))
        ax.yaxis.set_minor_locator(MultipleLocator(20))

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')

        ax.set_title(tt,
                     fontdict=title_font,
                     loc='left')

    plt.subplots_adjust(left=0.1, right=0.9,
                        top=0.93, bottom=0.1,
                        wspace=0.35,
                        hspace=0.32
                        )
    plt.show()


def planview_w(da1, da2, namz=101):
    print(np.min(da1), np.max(da1))
    print(np.min(da2), np.max(da2))
    print(np.mean(da1), np.mean(da2))

    # figure settings
    fig = plt.figure(figsize=(13, 6))
    titles = [r'(a) w$\prime$ (n=1)                      COUP',
              r'(b) w$\prime$ (n=1)                      UASE',
              ]
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    cmap1 = cmaps.GMT_polar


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
    ax1 = plt.subplot(1, 2, 1)
    cf1 = ax1.contourf(X, Y, da1,
                       # levels=np.arange(-0.4, 0.4 + 0.001, 0.08),
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                       levels=np.arange(-0.3, 0.3 + .1, 0.05),
                       extend='both',
                       # cmap='RdBu_r',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct = ax1.contour(X, Y, da1,
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                     levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                     colors='black',
                     linewidths=0.8
                     )

    ax1.contour(X, Y, da1,
                # levels=np.arange(-0.32, 0.32 + .01, .08),
                levels=[-0],
                colors='green',
                linewidths=1.3
                )



    ax2 = plt.subplot(1, 2, 2)
    cf2 = ax2.contourf(X, Y, da2,
                       levels=np.arange(-0.3, 0.3 + .001, 0.05),
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                       cmap=cmap1,
                       extend='both',
                       norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(X, Y, da2,
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                      levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                      colors='black',
                      linewidths=0.8
                      )
    ax2.contour(X, Y, da2,
                # levels=np.arange(-0.32, 0.32 + .01, .08),
                levels=[0],
                colors='green',
                linewidths=1.3
                )
    cax1 = fig.add_axes([0.92, 0.15, 0.02, 0.75])  # (left, bottom, width, height)
    fig.colorbar(cf1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')

    for ax, tt in zip([ax1, ax2], titles):
        ax.xaxis.set_major_locator(MultipleLocator(100))

        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.yaxis.set_major_locator(MultipleLocator(100))
        ax.yaxis.set_minor_locator(MultipleLocator(20))

        ax.set_xlim(-200, 200)
        ax.set_ylim(-200, 200)

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')

        ax.set_title(tt,
                     fontdict=title_font,
                     loc='left')

    plt.subplots_adjust(left=0.1, right=0.9,
                        top=0.9, bottom=0.15,
                        wspace=0.3,
                        hspace=0.3
                        )

    plt.show()


def planview_u2(da1, da2, da3, da4, namz=68):
    # 极坐标投影绘图 + 正北0°顺时针
    fig = plt.figure(figsize=(13, 10))
    titles = [r'(a) u$\prime$                                  COUP',
              r'(b) u$\prime$                                  UASE',
              r'(c) u$\prime$                                  COUP',
              r'(d) u$\prime$                                  UASE']
    title_font = {'fontsize': 25, 'fontfamily': 'Times New Roman'}
    cmap1 = cmaps.GMT_polar
    cmap2 = cmaps.BlueWhiteOrangeRed


    r = np.arange(namz) * dx / 1000 
    theta = np.deg2rad(np.linspace(0, 360, 361)) 
    Theta, R = np.meshgrid(theta, r)

    # ---------------- 1 ----------------
    ax1 = plt.subplot(2, 2, 1, projection='polar')
    ax1.set_theta_zero_location('N')
    ax1.set_theta_direction(-1)
    cf1 = ax1.contourf(Theta, R, da1,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       cmap=cmap1, norm=mcolors.CenteredNorm())
    ct = ax1.contour(Theta, R, da1, levels=np.arange(-6, 6 + .1, 1.5), colors='black')
    ax1.clabel(ct, levels=[0])
    ax1.set_rlabel_position(0) 
    ax1.set_title(titles[0], fontdict=title_font, loc='left')

    # ---------------- 2 ----------------
    ax2 = plt.subplot(2, 2, 2, projection='polar')
    ax2.set_theta_zero_location('N')
    ax2.set_theta_direction(-1)
    cf2 = ax2.contourf(Theta, R, da2,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       cmap=cmap1, norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(Theta, R, da2, levels=np.arange(-6, 6 + .1, 1.5), colors='black')
    ax2.clabel(ct2, levels=[0])
    ax2.set_rlabel_position(0)
    ax2.set_title(titles[1], fontdict=title_font, loc='left')

    cax1 = fig.add_axes([0.93, 0.58, 0.02, 0.37])
    fig.colorbar(cf1, cax=cax1, orientation='vertical')

    # ---------------- 3 ----------------
    ax3 = plt.subplot(2, 2, 3, projection='polar')
    ax3.set_theta_zero_location('N')
    ax3.set_theta_direction(-1)
    cf3 = ax3.contourf(Theta, R, da3,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       cmap=cmap2, norm=mcolors.CenteredNorm())
    ct3 = ax3.contour(Theta, R, da3, levels=np.arange(-6, 6 + .1, 1.5), colors='black')
    ax3.clabel(ct3, levels=[0])
    ax3.set_rlabel_position(0)
    ax3.set_title(titles[2], fontdict=title_font, loc='left')

    # ---------------- 4 ----------------
    ax4 = plt.subplot(2, 2, 4, projection='polar')
    ax4.set_theta_zero_location('N')
    ax4.set_theta_direction(-1)
    cf4 = ax4.contourf(Theta, R, da4,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       cmap=cmap2, norm=mcolors.CenteredNorm())
    ct4 = ax4.contour(Theta, R, da4, levels=np.arange(-6, 6 + .1, 1.5), colors='black')
    ax4.clabel(ct4, levels=[0])
    ax4.set_rlabel_position(0)
    ax4.set_title(titles[3], fontdict=title_font, loc='left')

    cax2 = fig.add_axes([0.93, 0.1, 0.02, 0.37])
    fig.colorbar(cf3, cax=cax2, orientation='vertical')

    plt.subplots_adjust(left=0.1, right=0.9, top=0.95, bottom=0.1, wspace=0.3, hspace=0.32)
    plt.show()


def planview_w2(da1, da2, namz=35):

    fig = plt.figure(figsize=(13, 6))
    titles = [r'(a) w$\prime$                                 COUP',
              r'(b) w$\prime$                                UASE']
    title_font = {'fontsize': 25, 'fontfamily': 'Times New Roman'}
    cmap1 = cmaps.GMT_polar

    r = np.arange(namz) * dx / 1000
    theta = np.deg2rad(np.linspace(0, 360, 361))
    Theta, R = np.meshgrid(theta, r)

    # ---------------- 1 ----------------
    ax1 = plt.subplot(1, 2, 1, projection='polar')
    ax1.set_theta_zero_location('N')  
    ax1.set_theta_direction(-1)       
    cf1 = ax1.contourf(Theta, R, da1,
                       levels=np.arange(-0.32, 0.32 + .01, .08),
                       cmap=cmap1, norm=mcolors.CenteredNorm())
    ax1.contour(Theta, R, da1, levels=np.arange(-0.32, 0.32 + .01, .08), colors='black')
    ax1.set_rlabel_position(0)
    ax1.set_title(titles[0], fontdict=title_font, loc='left')

    # ---------------- 2 ----------------
    ax2 = plt.subplot(1, 2, 2, projection='polar')
    ax2.set_theta_zero_location('N')
    ax2.set_theta_direction(-1)
    cf2 = ax2.contourf(Theta, R, da2,
                       levels=np.arange(-0.32, 0.32 + .01, .08),
                       cmap=cmap1, norm=mcolors.CenteredNorm())
    ax2.contour(Theta, R, da2, levels=np.arange(-0.32, 0.32 + .01, .08), colors='black')
    ax2.set_rlabel_position(0)
    ax2.set_title(titles[1], fontdict=title_font, loc='left')

    
    cax1 = fig.add_axes([0.92, 0.15, 0.02, 0.75])
    fig.colorbar(cf1, cax=cax1, orientation='vertical')

    plt.subplots_adjust(left=0.1, right=0.9, top=0.9, bottom=0.15, wspace=0.3)
    plt.show()


def planview_w_low(da1, da2, namz=68):
    print(np.min(da1), np.max(da1))
    print(np.min(da2), np.max(da2))
    print(np.mean(da1), np.mean(da2))

    # figure settings
    fig = plt.figure(figsize=(13, 6))
    titles = [r'(a) w$\prime$ (n=1)                      COUP',
              r'(b) w$\prime$ (n=1)                      UASE',
              ]
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    cmap1 = cmaps.GMT_polar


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
    ax1 = plt.subplot(1, 2, 1)
    cf1 = ax1.contourf(X, Y, da1,
                       # levels=np.arange(-0.4, 0.4 + 0.001, 0.08),
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                       levels=np.arange(-0.3, 0.3 + .1, 0.05),
                       extend='both',
                       # cmap='RdBu_r',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct = ax1.contour(X, Y, da1,
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                     levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                     colors='black',
                     linewidths=0.8
                     )

    ax1.contour(X, Y, da1,
                # levels=np.arange(-0.32, 0.32 + .01, .08),
                levels=[-0],
                colors='green',
                linewidths=1.3
                )



    ax2 = plt.subplot(1, 2, 2)
    cf2 = ax2.contourf(X, Y, da2,
                       levels=np.arange(-0.3, 0.3 + .001, 0.05),
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                       cmap=cmap1,
                       extend='both',
                       norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(X, Y, da2,
                       # levels=np.arange(-0.32, 0.32 + .01, .08),
                      levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                      colors='black',
                      linewidths=0.8
                      )
    ax2.contour(X, Y, da2,
                # levels=np.arange(-0.32, 0.32 + .01, .08),
                levels=[0],
                colors='green',
                linewidths=1.3
                )
    cax1 = fig.add_axes([0.92, 0.15, 0.02, 0.75])  # (left, bottom, width, height)
    fig.colorbar(cf1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')

    for ax, tt in zip([ax1, ax2], titles):
        ax.xaxis.set_major_locator(MultipleLocator(100))
        
        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.yaxis.set_major_locator(MultipleLocator(100))
        ax.yaxis.set_minor_locator(MultipleLocator(20))

        ax.set_xlim(-200, 200)
        ax.set_ylim(-200, 200)

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')

        ax.set_title(tt,
                     fontdict=title_font,
                     loc='left')

    plt.subplots_adjust(left=0.1, right=0.9,
                        top=0.9, bottom=0.15,
                        wspace=0.3,
                        hspace=0.3
                        )
    plt.show()

def planview_u_mid(da1, da2, namz=68):

    # figure settings
    fig = plt.figure(figsize=(13, 6))
    titles = [r'(a) u$\prime$ (n=1)              COUP',
              r'(b) u$\prime$ (n=1)              UASE',
        ]
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    # cmap1 = cmaps.GMT_polar
    cmap1 = cmaps.MPL_RdBu
    cmap1 = cmap1.reversed()
    # cmap2 = cmaps.BlueWhiteOrangeRed
    cmap2 = 'bwr'
    # cmap2 = cmaps.MPL_RdBu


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
    ax1 = plt.subplot(1, 2, 1)
    cf1 = ax1.contourf(X, Y, da1,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       # cmap='RdBu_r',
                       extend='both',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct = ax1.contour(X, Y, da1,
                     levels=[-6, -4.5, -3, -1.5, 1.5, 3.0, 4.5, 6.0],
                     colors='black',
                linewidths=1
                     )
    ax1.contour(X, Y, da1,
                levels=[0],
                colors='green',
                linewidths=1.5
                )


    ax2 = plt.subplot(1, 2, 2)
    cf2 = ax2.contourf(X, Y, da2,
                       levels=np.arange(-6, 6 + .1, 1.5),
                       # cmap='RdBu_r',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(X, Y, da2,
                       levels=[-6, -4.5, -3, -1.5, 1.5, 3.0, 4.5, 6.0],
                      colors='black',
                linewidths=1
                      )
    ax2.contour(X, Y, da2,
            levels=[0],
            colors='green',
            linewidths=1.5
            )

    cax1 = fig.add_axes([0.92, 0.15, 0.02, 0.75])  # (left, bottom, width, height)
    fig.colorbar(cf1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')


    for ax, tt in zip([ax1, ax2], titles):
        ax.xaxis.set_major_locator(MultipleLocator(100))
        
        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.yaxis.set_major_locator(MultipleLocator(100))
        ax.yaxis.set_minor_locator(MultipleLocator(20))

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')

        ax.set_title(tt,
                     fontdict=title_font,
                     loc='left')

    plt.subplots_adjust(left=0.1, right=0.9,
                        top=0.9, bottom=0.15,
                        wspace=0.3,
                        hspace=0.3
                        )

    plt.show()

def pie_master(pie):
    masterPie = np.zeros((mkx, namz, 361))
    masterPie[:, :, :-1] = pie
    masterPie[:, :, -1] = pie[:, :, 0]
    return masterPie

def planview_w_Re2(da3, da4, da1, da2, namz=68):
    print(np.min(da1), np.max(da1))
    print(np.min(da3), np.max(da3))

    # figure settings
    fig = plt.figure(figsize=(11, 10))
    titles = [
              r'(a) w$\prime$ (n=1)              COUP',
              r'(b) w$\prime$ (n=1)              UASE',
                r'(c) w$\prime$ (n=1)              COUP',
                r'(d) w$\prime$ (n=1)              UASE',
            ]
    title_font = {
        'fontsize': 25,
        'fontfamily': 'Times New Roman',
        # 'fontweight': 'bold'
    }
    # cmap1 = cmaps.GMT_polar
    cmap2 = cmaps.MPL_RdBu
    cmap2 = cmap2.reversed()
    # cmap2 = cmaps.BlueWhiteOrangeRed
    cmap1 = 'bwr'
    # cmap2 = cmaps.MPL_RdBu


    # grid settings
    r = np.arange(namz) * dx / 1000  # km
    deg = np.linspace(0, 360, 361)
    new_deg = np.deg2rad(deg)

    # T, R = np.meshgrid(deg, r)
    T, R = np.meshgrid(new_deg, r)
    X = R * np.sin(T)
    Y = R * np.cos(T)

    # ----------------higher levels-------------------------
    ax1 = plt.subplot(2, 2, 1)
    cf1 = ax1.contourf(X, Y, da1,
                       levels=np.arange(-0.3, 0.3 + .1, 0.05),
                       extend='both',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct = ax1.contour(X, Y, da1,
                     levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                     colors='black',
                linewidths=1
                     )
    ax1.contour(X, Y, da1,
                levels=[0],
                colors='green',
                linewidths=1.5
                )


    ax2 = plt.subplot(2, 2, 2)
    cf2 = ax2.contourf(X, Y, da2,
                       levels=np.arange(-0.3, 0.3 + .1, 0.05),
                       # cmap='RdBu_r',
                       cmap=cmap1,
                       norm=mcolors.CenteredNorm())
    ct2 = ax2.contour(X, Y, da2,
                       levels=[-0.3, -0.2, -0.1, 0.1, 0.2, 0.3],
                      colors='black',
                linewidths=1
                      )
    ax2.contour(X, Y, da2,
            levels=[0],
            colors='green',
            linewidths=1.5
            )

    cax1 = fig.add_axes([0.92, 0.57, 0.02, 0.357])  # (left, bottom, width, height)
    fig.colorbar(cf1, cax=cax1,
                 pad=0.3,
                 orientation='vertical')

    ax3 = plt.subplot(2, 2, 3)
    cf3 = ax3.contourf(X, Y, da3,
                       levels=np.arange(-0.6, 0.6 + .1, 0.1),
                       extend='both',
                       # cmap='RdBu_r',
                       cmap=cmap2,
                       norm=mcolors.CenteredNorm())
    ct3 = ax3.contour(X, Y, da3,
                     np.arange(-0.6, 0.6 + .1, 0.2),
                      colors='black',
                linewidths=1
                     )
    ax3.contour(X, Y, da3,
                levels=[0],
                colors='green',
                linewidths=1.5
                )



    ax4 = plt.subplot(2, 2, 4)
    cf4 = ax4.contourf(X, Y, da4,
                       levels=np.arange(-0.6, 0.6 + .1, 0.1),
                       # cmap='RdBu_r',
                       cmap=cmap2,
                       extend='both',
                       norm=mcolors.CenteredNorm())
    ct4 = ax4.contour(X, Y, da4,
                     np.arange(-0.6, 0.6 + .1, 0.2),
                      colors='black',
                linewidths=1
                     )
    ax4.contour(X, Y, da4,
                levels=[0],
                colors='green',
                linewidths=1.5
                )


    cax2 = fig.add_axes([0.92, 0.1, 0.02, 0.357])  # (left, bottom, width, height)
    fig.colorbar(cf3, cax=cax2,
                 pad=0.3,
                 orientation='vertical')



    for ax, tt in zip([ax1, ax2, ax3, ax4], titles):
        ax.xaxis.set_major_locator(MultipleLocator(100))
        
        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.yaxis.set_major_locator(MultipleLocator(100))
        ax.yaxis.set_minor_locator(MultipleLocator(20))

        ax.set_xlabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')
        ax.set_ylabel('Distance from Center (km)', fontsize=20, fontproperties='Times New Roman')

        ax.set_title(tt,
                     fontdict=title_font,
                     loc='left')

    plt.subplots_adjust(left=0.1, right=0.9,
                        top=0.93, bottom=0.1,
                        wspace=0.35,
                        hspace=0.32
                        )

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

    u_prs = np.load('u_prs.npy')
    w_prs = np.load('w_prs.npy')
    u_th = np.load('u_th.npy')
    w_th = np.load('w_th.npy')
    u_hdia = np.load('u_hdia.npy')
    w_hdia = np.load('w_hdia.npy')
    u_mts = np.load('u_mts.npy')
    w_mts = np.load('w_mts.npy')

    u_UASE = pie_master(u_prs) + pie_master(u_th) + pie_master(u_hdia) + pie_master(u_mts)
    w_UASE = pie_master(w_prs) + pie_master(w_th) + pie_master(w_hdia) + pie_master(w_mts)

    with open(r"fourier_output_5.dat", 'rb') as f:
        data = np.fromfile(f, dtype='>f4')
    aw = data[0: 360 * 5 * namz * mkx * t].reshape((t, mkx, namz, 360, 5))
    au = data[360 * 5 * namz * mkx * t: 2 * 360 * 5 * namz * mkx * t].reshape((t, mkx, namz, 360, 5))

    aw = np.mean(aw[:, :, :, :, 1], axis=0)
    au = np.mean(au[:, :, :, :, 1], axis=0)

    au = pie_master(au)
    aw = pie_master(aw)

    planview_u(np.mean(au[24:33, :101, :], axis=0), np.mean(u_UASE[24:33, :101, :], axis=0),  # 24:31
               np.mean(au[1:3, :101, :], axis=0), np.mean(u_UASE[1:3, :101, :], axis=0),
               101)

    planview_w_Re2(np.mean(aw[18:23, :68, :],  axis=0), np.mean(w_UASE[18:23, :68, :], axis=0),
                            np.mean(aw[1:5, :68, :], axis=0), np.mean(w_UASE[1:5, :68, :], axis=0), 68 )
