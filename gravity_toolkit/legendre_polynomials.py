#!/usr/bin/env python
"""
legendre_polynomials.py
Written by Tyler Sutterley (12/2026)

Computes fully normalized Legendre polynomials for an array of x values
    and their first derivative
Calculates Legendre polynomials for zonal harmonics (order 0)

CALLING SEQUENCE:
    Pl,dPl = legendre_polynomials(lmax, np.cos(theta))

INPUTS:
    lmax: maximum degree of Legendre polynomials
    x: elements ranging from -1 to 1
        typically cos(theta), where theta is the colatitude in radians

OUTPUT:
    pl: Legendre polynomials (geodesy normalization)
    dpl: first derivative of Legendre polynomials

OPTIONS:
    ASTYPE: output variable type.  Default is np.float64

NOTES:
    ptemp is a dummy array of length (0:lmax) storing unnormalized pl values

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python (https://numpy.org)

REFERENCES:
    Hofmann-Wellenhof and Moritz, "Physical Geodesy" (2005)
        http://www.springerlink.com/content/978-3-211-33544-4

UPDATE HISTORY:
    Updated 12/2026: deprecated and moved functions to math module
    Updated 09/2026: check dimensions of input element x
    Updated 08/2026: fixes for typing error with numpy updates
    Updated 11/2024: add polar argument for x == +/-1 to prevent drift
    Updated 03/2023: improve typing for variables in docstrings
    Updated 04/2022: updated docstrings to numpy documentation format
    Updated 05/2021: define int/float precision to prevent deprecation warning
    Updated 09/2020: verify dimensions of x variable
    Updated 08/2020: prevent zero divisions by changing u==0 to eps of data type
    Updated 07/2020: added function docstrings
    Updated 07/2017: added first derivative of Legendre polynomials (dpl)
        added option ASTYPE to output as different variable types e.g. np.float64
    Written 03/2013
"""

import warnings
import gravity_toolkit.math


def legendre_polynomials(*args, **kwargs):
    # add a deprecation warning
    warnings.warn(
        'gravity_toolkit.legendre_polynomials is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.legendre_polynomials instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.legendre_polynomials(*args, **kwargs)
