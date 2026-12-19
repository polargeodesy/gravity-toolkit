.. _release-v1.2.1:

================
:release:`1.2.1`
================

* ``feat``: add global dealiasing uplift program :pull:`113`
* ``refactor``: in monthly dealiasing, read data into flattened ``harmonics`` objects :pull:`113`
* ``feat``:  debug-level logging of member names and header lines :pull:`113`
* ``feat``: add ``extend_matrix`` function :pull:`113`
* ``feat``: add ``wrap_longitudes`` to ``tools`` :pull:`113`
* ``refactor``: convert ``shape`` and ``ndim`` to ``harmonics`` and ``spatial`` class properties :pull:`113`
* ``refactor``: updated inputs to ``spatial`` ``from_ascii`` function :pull:`113`
* ``fix``: scale and dimensions :pull:`113`
* ``fix``: ``spatial`` ``extend_matrix`` :pull:`113`
* ``feat``: add mapping programs from Sutterley et al. 2019 and 2020 :pull:`114`
* ``fix``: output file append in regress_grace_maps.py :pull:`114`
* ``refactor``: merge regional plot programs into single program :pull:`114`
* ``docs``: add documentation for graphing programs :pull:`114`
* ``fix``: place cmap set in try/except :pull:`114`
* ``refactor``: add descriptive file-level attributes to output netCDF4/HDF5 files :pull:`115`
* ``feat``: include option to not compensate for elastic deformation for  :issue:`37` :pull:`115`
* ``feat``: added regex formatting for CNES GRGS harmonics :pull:`115`
* ``feat``: added functions for getting unit attributes for known types :pull:`116`
* ``docs``: improve typing for variables in docstrings :pull:`116`
* ``feat``: add initial geostrophic current program :pull:`117`
* ``feat``: add angular velocity of the Earth to ``units`` :pull:`117`
* ``fix``: set ``case_insensitive_filename`` to ``None`` if filename is empty :pull:`117`
* ``feat``: add solver option to geocenter and mascons :pull:`118`
* ``feat``: allow option ``0`` in ``combine_harmonics.py`` for no unit conversion :pull:`118`
* ``fix``: ``remove_label`` in ``tools.py`` :pull:`118`
* ``fix``: frame in geostrophic currents notebook :pull:`118`
* ``fix``: allow love numbers to be None for custom units case :pull:`119`
* ``fix``: headers in plot script documentation :pull:`119`
* ``feat``: add notes about shida numbers :pull:`119`
* ``fix``: podaac now has different openers for s3 and data endpoints :pull:`120`
* ``feat``: add piecewise program :pull:`120`
* ``feat``: add additional fit term options to regression programs :pull:`120`
* ``docs``: remove binder links :( :pull:`120`
* ``fix``: add podaac cumulus test and skip drive :pull:`120`
* ``fix``: bump GFZ GravIS files to Release-03 :pull:`120`
* ``feat``: split S2 tidal aliasing terms into GRACE and GRACE-FO eras :pull:`121`
* ``feat``: add reify decorator for evaluation of properties :pull:`121`
* ``refactor``: use formatting for reading from date file :pull:`121`
* ``refactor``: use ``pathlib`` to define and operate on paths :pull:`123`
* ``feat``: split S2 tidal aliasing terms into GRACE and GRACE-FO eras :pull:`123`
* ``fix``: remove deprecated podaac drive sync programs :pull:`123`
* ``docs``: remove references to deprecated sync programs :pull:`123`
* ``refactor``: use fit module for getting tidal aliasing terms :pull:`125`
* ``feat``: add functions to retrieve and revoke Earthdata tokens :pull:`125`
* ``feat``: more operatations on spatial error if in possible data keys :pull:`125`
* ``docs``: scrub PO.DAAC Drive and WebDAV :pull:`126`
* ``fix``: append amplitude and phase titles when creating flags :pull:`127`
* ``refactor``: modified custom units in spherical caps and disc loads :pull:`129`
* ``fix``: GRACE/GRACE-FO months in drift function for  :issue:`131` :pull:`132`
* ``feat``: can choose different tidal aliasing periods :pull:`132`
* ``feat``: add timescale class for converting between time scales :pull:`133`
* ``feat``: add functions for retrieving leap seconds from NIST or IERF servers :pull:`133`

