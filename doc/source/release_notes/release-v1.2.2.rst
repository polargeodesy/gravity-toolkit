.. _release-v1.2.2:

================
:release:`1.2.2`
================

* ``feat``: add land_stokes function to parallel ocean_stokes :pull:`138`
* ``docs``: update font and style of flowchart :pull:`138`
* ``feat``: add zorder to quick mascon plot :pull:`138`
* ``fix``: environment for auto update :pull:`138`
* ``feat``: add string representation of major classes :pull:`139`
* ``feat``: add raster program for GRACE projected fields :pull:`139`
* ``ci``: bump versions of imported actions :pull:`139`
* ``ci``: use mamba for builds :pull:`140`
* ``docs``: use micromamba for RTD builds :pull:`140`
* ``fix``: check that collection metadata urls exist :pull:`141`
* ``fix``: don't restrict version number to a set list of presently available :pull:`141`
* ``feat``: output netCDF4 files for all geocenter runs :pull:`142`
* ``fix``: plot S11 :pull:`142`
* ``fix``: prevent double printing of filenames when using debug :pull:`143`
* ``refactor``: simplify I-matrix and G-matrix calculations :pull:`143`
* ``feat``: add widget for setting endpoint for accessing PODAAC data :pull:`145`
* ``fix``: added check to verify access to s3 buckets :pull:`145`
* ``feat``: add Greenland 5 map code :pull:`145`
* ``fix``: autoupdate files :pull:`145`
* ``fix``: add ssl context update for deprecation :pull:`145`
* ``fix``: spelling mistakes :pull:`145`
* ``fix``:  place time and month variables in try/except block :pull:`145`
* ``feat``: added argument for products in CMR shortname query :pull:`145`
* ``fix``: increase mask buffer to twice the smoothing radius in raster :pull:`145`
* ``refactor``: use wrapper to importlib for optional dependencies :pull:`146`
* ``feat``: make classes subscriptable and allow item assignment :pull:`146`
* ``feat``: add lomb scargle wrapper program :pull:`146`
* ``refactor``: remove timescale class and leap second calculations :pull:`146`
* ``fix``: update CMR search utility to replace deprecated scrolling :pull:`147`
* ``fix``: endpoint for TN-13 and TN-14 is now documentation :pull:`148`
* ``feat``: add function to scrape GSFC website for GRACE mascons :pull:`149`
* ``fix``: deprecated widget object copies for  :issue:`150` :pull:`151`
* ``fix``: add polar argument for x == +/-1 to prevent drift :pull:`151`
* ``feat``: allow reading love numbers where degree is infinite :pull:`151`
* ``fix``: check if the GRACE/GRACE-FO files are gfc format for  :issue:`152` :pull:`153`
* ``docs``: use ``sphinxcontrib-bibtex`` for citations :pull:`154`
* ``fix``: deprecated tick label resizing :pull:`155`
* ``docs``: merge multiple bibtex citations together :pull:`156`
* ``fix``: deprecated tick label resizing :pull:`156`

