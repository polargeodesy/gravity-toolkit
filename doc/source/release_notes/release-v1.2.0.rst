.. _release-v1.2.0:

================
:release:`1.2.0`
================

* ``refactor``: new repo name following  :issue:`84` :pull:`99`
* ``docs``: update docstrings :pull:`100`
* ``fix``: verify warnings have type and filtered after :pull:`101`
* ``feat``: added function to retrieve named units :pull:`102`
* ``fix``: set custom units as top option in if/else statements :pull:`102`
* ``feat``: added wrapper function for smoothing and converting to output units :pull:`102`
* ``test``: add test for getting units :pull:`102`
* ``fix``: expand harmonics case where data is a single degree :pull:`103`
* ``fix``: harmonics case where maximum spherical harmonic degree is 0 :pull:`103`
* ``fix``: units case where maximum spherical harmonic degree is 0 :pull:`103`
* ``fix``: load love number case with maximum spherical harmonic degree is 0 :pull:`103`
* ``feat``: add PREM hard and soft sediment love numbers :pull:`104`
* ``feat``: data class for load love numbers with attributes for model :pull:`105`
* ``feat``: customizable file-level attributes to netCDF4 and HDF5 :pull:`106`
* ``feat``: add root attributes to output netCDF4 and HDF5 files :pull:`107`
* ``fix``: only attempt to squeeze from final dimension in harmonics objects :pull:`108`
* ``feat``: add indexing of filenames to object iterators :pull:`109`
* ``feat``: new ``scaling_factors`` inheritance of ``spatial`` class :pull:`110`
* ``refactor``: simplified unit factors in spherical caps and disc loads :pull:`111`
* ``fix``: case insensitive searching for HDF5 and netCDF4 GIA attributes :pull:`111`
* ``docs``: slimmer builds by placing imports within try/except :pull:`111`
* ``refactor``: remove deprecated functions :pull:`112`

