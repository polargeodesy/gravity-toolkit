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
fig, ax = plt.subplots(
    num=1,
    nrows=3,
    sharex=True,
    figsize=(6, 5),
)

# load Love numbers and their native maximum degree
models = {}
models['Han and Wahr (1995)'] = (0, 696)
models['Gegout et al. (2010)'] = (1, 1024)
models['Wang et al. (2012)'] = (2, 5000)
colors = ['mediumseagreen', 'darkorchid', 'darkorange']
for (label, (LOVE, LMAX)), color in zip(models.items(), colors):
    hl, kl, ll = gravtk.load_love_numbers(
        LMAX, LOVE_NUMBERS=LOVE, REFERENCE='CF'
    )
    # array of spherical harmonic degrees
    l = np.arange(LMAX + 1)
    # plot load Love numbers
    ax[0].semilogx(l, hl, color=color, label=label)
    ax[1].semilogx(l, l * kl, color=color, label=label)
    ax[2].semilogx(l, l * ll, color=color, label=label)

ax[0].set_xlim(1, 1000)
# set axis labels
ax[2].set_xlabel('Degree $l$', labelpad=3)
ax[0].yaxis.set_major_formatter('{x:.1f}')
ax[0].set_ylabel('$h_l$', labelpad=3)
ax[1].set_ylabel('$k_l$ (scaled)', labelpad=3)
ax[2].set_ylabel('$l_l$ (scaled)', labelpad=9)
# add legend
lgd = ax[0].legend(loc=3, frameon=False, fontsize=9)
for line in lgd.get_lines():
    line.set_linewidth(6)

labels = ['a)', 'b)', 'c)']
for i, label in enumerate(labels):
    ax[i].tick_params(which='both', direction='in')
    at = offsetbox.AnchoredText(
        label,
        loc=1,
        pad=0.0,
        borderpad=0.5,
        frameon=False,
        prop=dict(size=12, weight='bold', color='k'),
    )
    ax[i].axes.add_artist(at)

# adjust subplots
fig.subplots_adjust(top=0.99, bottom=0.085, left=0.10, right=0.95, hspace=0.1)
plt.show()
