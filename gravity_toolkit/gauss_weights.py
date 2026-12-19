#!/usr/bin/env python
"""
gauss_weights.py
Original IDL code gauss_weights.pro written by Sean Swenson
Adapted by Tyler Sutterley (12/2026)

Computes the Gaussian weights as a function of degree
A normalized version of Jekeli's Gaussian averaging function

Christopher Jekeli (1981)
Alternative Methods to Smooth the Earth's Gravity Field
http://www.geology.osu.edu/~jekeli.1/OSUReports/reports/report_327.pdf

CALLING SEQUENCE:
    wl = gauss_weights(hw, LMAX)

INPUTS:
    hw: Gaussian smoothing radius in kilometers
        Radius r corresponds to the distance at which the weight
        drops to half its peak value at the shortest wavelength
    LMAX: Maximum degree of spherical harmonic coefficients

OPTIONS:
    CUTOFF: minimum value for tail of Gaussian averaging function

OUTPUTS:
    wl: degree dependent weighting function

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python (https://numpy.org)

NOTES:
    Differences from recurs function in combine.mac.f:
        weighting from gauss_weights is normalized outside of the function
            wt = 2.0*pi*gauss_weights(rad,LMAX)
        weighting from recurs is normalized inside of the function
        call recurs(alpha,bcoef) calculates bcoef up to LMAX 150 (=wt[0:150])
            alpha = alog(2.)/(1.-cos(rad/6371.))

UPDATE HISTORY:
    Updated 12/2026: deprecated and moved functions to math module
    Updated 08/2026: add gauss_kernel function for averaging kernel routines
    Updated 03/2023: improve typing for variables in docstrings
    Updated 04/2022: updated docstrings to numpy documentation format
    Updated 09/2021: added option for setting minimum value threshold
    Updated 07/2020: added function docstrings
    Updated 06/2015: adjusted threshold from 1e-9 to 1e-10
    Updated 12/2014: updated comments and header text updating full reference
    Updated 02/2014: changed variables from ints to floats to prevent truncation
    Written 05/2013
"""

import warnings
import gravity_toolkit.math


def gauss_weights(*args, **kwargs):
    # add a deprecation warning
    warnings.warn(
        'gauss_weights is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.gauss_weights instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.gauss_weights(*args, **kwargs)


def gauss_kernel(*args, **kwargs):
    # add a deprecation warning
    warnings.warn(
        'gauss_kernel is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.gauss_kernel instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.gauss_kernel(*args, **kwargs)
