#!/usr/bin/env python
"""
fourier_legendre.py
Original IDL code gen_plms.pro written by Sean Swenson
Adapted by Tyler Sutterley (12/2026)

Computes Fourier coefficients of the associated Legendre functions

CALLING SEQUENCE:
    Almk = fourier_legendre(lmax,mmax)

INPUTS:
    lmax: maximum spherical harmonic degree
    mmax: maximum spherical harmonic order

OUTPUTS:
    Almk: Fourier coefficients

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python (https://numpy.org)

UPDATE HISTORY:
    Updated 12/2026: deprecated and moved functions to math module
    Updated 07/2026: add citations to docstrings
    Updated 03/2023: improve typing for variables in docstrings
    Updated 10/2022: add polynomial function for calculating gradients
    Updated 04/2022: updated docstrings to numpy documentation format
    Updated 09/2021: cleaned up program for public release
    Updated 07/2020: added function docstrings
    Updated 06/2019: using Python3 compatible division
    Written 04/2013
"""

import warnings
import gravity_toolkit.math


def fourier_legendre(*args):
    # add a deprecation warning
    warnings.warn(
        'gravity_toolkit.fourier_legendre.fourier_legendre is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.fourier_legendre instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.fourier_legendre(*args)


def legendre_gradient(*args):
    # add a deprecation warning
    warnings.warn(
        'gravity_toolkit.fourier_legendre.legendre_gradient is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.legendre_gradient instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.legendre_gradient(*args)
