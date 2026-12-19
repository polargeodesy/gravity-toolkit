.. _release-v1.0.2.5:

======================================
:release:`Release v1.0.2.5 <v1.0.2.5>`
======================================

* ``fix``: add try/except for read_GRACE_geocenter import
* ``feat``: S3 access using PO.DAAC cumulus to address  :issue:`59` :pull:`63`
* ``fix``: update readable granule for L1A/B grav
* ``fix``: for now use podaac drive provider
* ``docs``: updated docstrings to numpy documentation format :pull:`65`
* ``docs``: use autodoc to build documentation :pull:`65`
* ``feat``: new internal ncdf/hdf5 read/write within harmonics and spatial classes :pull:`65`
* ``feat``: add citations and references to read_GIA_model :pull:`65`
* ``docs``: update headers to remove deprecated ncdf/hdf5 read/write modules :pull:`65`
* ``refactor``: moved Load love number wrapper function to within read :pull:`66`
* ``feat``: change badge for pangeo to aws us-west-2 for podaac cloud access :pull:`66`
* ``fix``: pin markupsafe to 2.0.1 to prevent soft_unicode error :pull:`66`
* ``fix``: change function name back to load_love_numbers :pull:`67`
* ``docs``: update history in headers :pull:`67`
* ``test``: try docker build with windows to address  :issue:`64` :pull:`68`
* ``fix``: include utf-8 encoding in reads to be windows compliant :pull:`68`
* ``fix``:  only sync newsletters for mission of interest
* ``fix``: spatial field mapping for output
* ``fix``: mask in sea level equation
* ``feat``: add from_GIA to harmonics class :pull:`69`
* ``feat``: prepare CMR queries for version 1 of RL06 :pull:`69`
* ``fix``: expansion and squeezing of mask variable if None :pull:`69`
* ``feat``: add option for L2 version in sync programs :pull:`69`
* ``fix``: improved passing of filename attribute in harmonic objects :pull:`70`
* ``fix``: include filename when copying spatial objects :pull:`70`
* ``refactor``: always try syncing from both grace and grace-fo missions :pull:`71`
* ``feat``: added AW13 models using IJ05-R2 ice history :pull:`71`
* ``feat``: allow input ascii harmonic files to have additional columns :pull:`71`
* ``docs``: update environment file :pull:`71`
* ``fix``: index using granules :pull:`71`

