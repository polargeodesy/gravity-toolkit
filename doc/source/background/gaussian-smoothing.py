import numpy as np
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import matplotlib.patheffects as patheffects
import matplotlib.offsetbox as offsetbox
import gravity_toolkit as gravtk

# adjust style
facecolor = '#fcfcfc'
plt.rcParams['figure.facecolor'] = facecolor
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Lato']

# maximum spherical harmonic degree
LMAX = 60
# read synthetic harmonics for Greenland ice mass change
harmonics_file = gravtk.utilities.get_data_path(
    ['data', 'out.geoid.green_ice.0.5.2008.60.gz']
)
Ylms = gravtk.harmonics(lmax=LMAX, mmax=LMAX).from_ascii(
    harmonics_file, date=False, compression='gzip'
)
# read load Love numbers
hl, kl, ll = gravtk.load_love_numbers(LMAX, LOVE_NUMBERS=0, REFERENCE='CF')
# degree dependent factors to convert to centimeters water equivalent
dfactor = gravtk.units(lmax=LMAX).harmonic(hl, kl, ll).cmwe

# output grid
dlon, dlat = 0.5, 0.25
lon = np.arange(-90.0 + dlon / 2.0, 10.0, dlon)
lat = np.arange(50.0 + dlat / 2.0, 90.0, dlat)
# calculate associated Legendre functions
theta = np.radians(90.0 - lat)
PLM, dPLM = gravtk.math.associated_legendre(LMAX, np.cos(theta))

# white halo for text drawn over the maps
halo = [patheffects.withStroke(linewidth=3, foreground='white')]


# create figure and subplots
# NSIDC polar stereographic north (EPSG:3413)
projection = ccrs.Stereographic(
    central_longitude=-45.0,
    central_latitude=+90.0,
    true_scale_latitude=+70.0,
)
xlimits = (-800e3, 860e3)
ylimits = (-3400e3, -655e3)
fig, ax = plt.subplots(
    num=1,
    ncols=5,
    figsize=(11, 4.6),
    subplot_kw=dict(projection=projection),
)

# smoothing radii (km)
radii = [0.0, 150.0, 250.0, 350.0, 500.0]
for i, RAD in enumerate(radii):
    # normalized Gaussian weights
    if RAD > 0:
        wt = 2.0 * np.pi * gravtk.math.gauss_weights(RAD, LMAX)
        title = f'{RAD:0.0f} km'
    else:
        wt = np.ones((LMAX + 1))
        title = 'Unsmoothed'
    # convert to smoothed equivalent water thickness
    smooth = Ylms.copy().convolve(dfactor * wt)
    # convert to spatial field
    grid = gravtk.harmonic_summation(
        smooth.clm, smooth.slm, lon, lat, LMAX=LMAX, PLM=PLM
    )
    # plot spatial field
    im = ax[i].pcolormesh(
        lon,
        lat,
        grid.T,
        transform=ccrs.PlateCarree(),
        cmap='RdBu',
        vmin=-30,
        vmax=30,
        rasterized=True,
    )
    ax[i].coastlines(lw=0.5)
    ax[i].set_xlim(xlimits)
    ax[i].set_ylim(ylimits)
    ax[i].set_title(title, fontsize=12)
    # add panel label
    at = offsetbox.AnchoredText(
        f'{chr(97 + i)})',
        loc=3,
        pad=0.0,
        borderpad=0.5,
        frameon=False,
        prop=dict(size=14, weight='bold', color='k', path_effects=halo),
    )
    ax[i].add_artist(at)

# add colorbar
cax = fig.add_axes([0.2, 0.1, 0.6, 0.045])
cbar = fig.colorbar(
    im, cax=cax, orientation='horizontal', extend='both', extendfrac=0.0375
)
cbar.ax.set_title('Equivalent Water Thickness', fontsize=12, y=-1.65, va='top')
cbar.ax.set_xlabel('cm', fontsize=12, rotation=0, va='center')
cbar.ax.xaxis.set_label_coords(1.07, 0.5)

# adjust subplots
fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.18, wspace=0.04)
# inward colorbar ticks that cross the full height of the bar
fig.canvas.draw()
height = cax.get_window_extent().height * 72.0 / fig.dpi
cbar.ax.tick_params(
    which='both', direction='in', length=height, labelsize=12, width=1
)
plt.show()
