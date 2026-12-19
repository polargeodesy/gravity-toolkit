.. _release-v1.2.8:

================
:release:`1.2.8`
================

* ``refactor``: adjust format of logfiles :pull:`187`
* ``refactor``: reorganize for modern ``setuptools`` builds :pull:`187`
* ``fix``: simplify Clenshaw summation to reduce memory usage :pull:`187`
* ``docs``: fix some broken links :pull:`189`
* ``feat``: save start and end date of files :pull:`190`
* ``refactor``: output rasters using structured netCDF4 function from ``geoid-toolkit`` :pull:`190`
* ``fix``: include additional attributes to output files for CF compliance :pull:`190`
* ``refactor``: spherical harmonic errors using euler's formula and ``np.einsum`` :pull:`190`
* ``fix``: add ``astype`` to ``calendar_days`` function :pull:`190`
* ``refactor``: add ocean and land geocenter functions to class :pull:`192`
* ``refactor``: change assertions to value errors :pull:`192`
* ``test``: add geocenter tests :pull:`192`
* ``refactor``: separate the Gaussian kernel function :pull:`194`
* ``test``: add a gaussian weight test :pull:`194`
* ``chore``: transfer ownership to ``polargeodesy`` :pull:`195`
* ``fix``: allocate for and then fill output spherical harmonics :pull:`196`
* ``fix``: check dimensions of input element x :pull:`196`
* ``fix``: ``plt.get_cmap`` instead of ``cm.get_cmap`` :pull:`196`
* ``refactor``: format ``pyproject.toml`` with ``taplo`` :pull:`196`
* ``fix``: root attributes for spatial output :pull:`197`
* ``fix``: convert back to just using ``np.sum`` for point loads :pull:`199`
* ``feat``: add options to use ridge regression with tunable lambda :pull:`201`

