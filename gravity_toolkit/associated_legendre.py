#!/usr/bin/env python
"""
associated_legendre.py
Written by Tyler Sutterley (12/2026)

Computes fully-normalized associated Legendre Polynomials

UPDATE HISTORY:
    Updated 12/2026: deprecated and moved functions to math module
    Updated 09/2026: check dimensions of input element x
    Updated 08/2026: use math notations for variables in docstrings
    Updated 03/2023: improve typing for variables in docstrings
    Updated 01/2023: refactored associated legendre polynomials
    Updated 04/2022: updated docstrings to numpy documentation format
    Updated 05/2021: define int/float precision to prevent deprecation warning
    Updated 09/2020: verify dimensions of input x variable
    Updated 08/2020: prevent zero divisions by changing u==0 to eps of data type
    Updated 07/2020: added function docstrings
    Updated 10/2018: using future division for python3 Compatibility
    Updated 07/2017: output first differential of legendre polynomials
    Updated 05/2015: added parameter MMAX for MMAX != LMAX
    Updated 09/2013: new format for file headers
    Written 03/2013
"""

import warnings
import gravity_toolkit.math


def associated_legendre(*args, **kwargs):
    # add a deprecation warning
    warnings.warn(
        'associated_legendre is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.associated_legendre instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.associated_legendre(*args, **kwargs)


def plm_colombo(*args, **kwargs):
    warnings.warn(
        'plm_colombo is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.plm_colombo instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.plm_colombo(*args, **kwargs)


def plm_holmes(*args, **kwargs):
    warnings.warn(
        'plm_holmes is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.plm_holmes instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.plm_holmes(*args, **kwargs)


def plm_mohlenkamp(*args, **kwargs):
    warnings.warn(
        'plm_mohlenkamp is deprecated and '
        'will be removed in a future version. '
        'Use gravity_toolkit.math.plm_mohlenkamp instead.',
        DeprecationWarning,
        stacklevel=2,
    )
    return gravity_toolkit.math.plm_mohlenkamp(*args, **kwargs)
