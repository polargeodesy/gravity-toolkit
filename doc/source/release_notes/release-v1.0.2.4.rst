.. _release-v1.0.2.4:

======================================
:release:`Release v1.0.2.4 <v1.0.2.4>`
======================================

* ``fix``: uncertainties for SLR CS21 and CS22
* ``feat``: add option for setting input format of the mascon files :pull:`46`
* ``feat``: add averaging kernel program :pull:`46`
* ``feat``: time-variable gravity data from COST-G, GRAZ, SWARM  :issue:`37` :pull:`47`
* ``feat``: time-variable gravity data from COST-G GRAZ, SWARM  :issue:`37` :pull:`47`
* ``feat``: need to add sync programs for all products :pull:`47`
* ``refactor``: call read ICGEM from read gfc :pull:`47`
* ``fix``: Swarm strings and titles :pull:`47`
* ``docs``: update documentation to add additional information :pull:`47`
* ``feat``: add sync programs for Swarm and GRACE COST-G :pull:`47`
* ``feat``: add ITSG GRAZ GRACE sync :pull:`47`
* ``fix``: accidental copy paste :pull:`47`
* ``fix``: output index in separate loop for COST-G :pull:`47`
* ``test``: add tests for COST-G, GRAZ and Swarm gfc files :pull:`47`
* ``test``: use fixture to download geocenter files :pull:`47`
* ``refactor``: merged integration and fourier harmonics programs ``fix``: use fill values for input ascii files in convert_harmonics ``fix``: update grid attributes after allocating for data in combine_harmonics ``ci``: install proj from source for cartopy dependency ``ci``: install devel cartopy from repo :pull:`48`
* ``refactor``: adding new tools module to simplify notebooks :pull:`49`
* ``feat``: adding new time functions for to/from grace months :pull:`49`
* ``docs``: add documentation for tools :pull:`49`
* ``fix``: adjust months if final in time series :pull:`49`
* ``fix``: adjustable minimum in gaussian weights
* ``refactor``: slim requirements :pull:`50`
* ``refactor``: using python logging for handling verbose output :pull:`51`
* ``feat``: add version program and add package __version__ attribute :pull:`51`
* ``feat``: add more remove file options in GRACE maps :pull:`52`
* ``fix``: remove file choices in calc mascon :pull:`52`
* ``fix``: logging ``CRITICAL``
* ``fix``: logging with filenames
* ``feat``: grid conversion routines for publicly available mascon solutions :pull:`53`
* ``test``: attempt to download cost-g from http :pull:`53`
* ``refactor``: use logging to print multiprocessing exceptions
* ``refactor``: netCDF4 and HDF5 input programs :pull:`54`
* ``ci``: update for geoid-toolkit dependencies :pull:`54`
* ``docs``: pin docutils to 0.18 :pull:`54`
* ``fix``: modify legendre normalization to prevent high degree overflows :pull:`55`
* ``test``: add legendre test :pull:`55`
* ``test``: add associated legendre polynomial test :pull:`56`
* ``fix``: HDF5 and netCDF4 io for single time case :pull:`56`
* ``fix``: format for index in notebooks :pull:`56`
* ``feat``: use new GSFC weekly 5x5s for CS2 and C50 :pull:`57`
* ``refactor``: create geocenter program for reading and operating :pull:`58`
* ``test``: include new geocenter class :pull:`58`
* ``feat``: add load love numbers for unit conversion :pull:`58`
* ``feat``: add mean function to geocenter :pull:`58`
* ``refactor``: rename SLF geocenter reader :pull:`58`
* ``feat``: add more geocenter operations :pull:`58`
* ``feat``: add geocenter figure programs from Sutterley and Velicogna (2019)
* ``feat``: update geocenter plot programs for AGU :pull:`60`
* ``feat``: added netCDF4 reader for UCI iteration files :pull:`60`
* ``feat``: added custom colormap function for some common scales :pull:`60`
* ``feat``: added UNITS list option for converting from custom units :pull:`60`
* ``feat``: option to specify a specific geocenter correction file :pull:`61`
* ``feat``: can use variable loglevels for verbose output :pull:`61`
* ``fix``: fix default file prefix to include center and release information :pull:`61`

