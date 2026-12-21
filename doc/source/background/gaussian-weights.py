import numpy as np
import gravity_toolkit as gravtk
import matplotlib.pyplot as plt
import matplotlib.offsetbox as offsetbox

# adjust style
facecolor = '#fcfcfc'
plt.rcParams['figure.facecolor'] = facecolor
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Lato']

# create figure and subplots
fig, ax = plt.subplots(num=1, ncols=2, figsize=(9, 3.5))

# maximum spherical harmonic degree
LMAX = 120
l = np.arange(LMAX + 1)
# radius of the Earth in km
rad_e = 6371.0
# angular distance from center of the averaging function (km)
dist = np.linspace(0, 1200, 241)
psi = dist / rad_e
# smoothing radii (km) and colors
radii = [150.0, 250.0, 350.0, 500.0]
colors = ['mediumseagreen', 'darkorchid', 'darkorange', 'red']
for RAD, color in zip(radii, colors):
    # normalized Gaussian weights as a function of degree
    wl = 2.0 * np.pi * gravtk.math.gauss_weights(RAD, LMAX)
    ax[0].plot(l, wl, color=color)
    # spatial averaging function normalized to 1 at the center
    b = np.log(2.0) / (1.0 - np.cos(RAD / rad_e))
    ax[1].plot(
        dist,
        np.exp(-b * (1.0 - np.cos(psi))),
        color=color,
        label=f'{RAD:0.0f} km',
    )

# add reference lines for half-weight
ax[1].axhline(0.5, color='0.8', lw=0.75, ls='--', zorder=0)
# set axis limits and labels
ax[0].set_xlim(0, LMAX)
ax[0].set_ylim(0, 1.02)
ax[1].set_xlim(0, dist.max())
ax[1].set_ylim(0, 1.02)
ax[0].set_xlabel('Degree $l$', labelpad=3)
ax[0].set_ylabel('$W_l$', labelpad=3)
ax[1].set_xlabel('Distance [km]', labelpad=3)
ax[1].set_ylabel(r'$W(\psi)/W(0)$', labelpad=3)
# add legend
lgd = ax[1].legend(loc=1, frameon=False, title='Radius')
for line in lgd.get_lines():
    line.set_linewidth(6)

labels = ['a)', 'b)']
for i, label in enumerate(labels):
    ax[i].tick_params(which='both', direction='in')
    at = offsetbox.AnchoredText(
        label,
        loc=3,
        pad=0.0,
        borderpad=0.5,
        frameon=False,
        prop=dict(size=12, weight='bold', color='k'),
    )
    ax[i].axes.add_artist(at)

# adjust subplots
fig.subplots_adjust(left=0.07, right=0.98, bottom=0.14, top=0.97, wspace=0.22)
plt.show()
