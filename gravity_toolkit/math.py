#!/usr/bin/env python
"""
math.py
Written by Tyler Sutterley (12/2026)
Special functions of mathematical physics

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python
        https://numpy.org
        https://numpy.org/doc/stable/user/numpy-for-matlab-users.html
    scipy: Scientific Tools for Python
        https://docs.scipy.org/doc/

UPDATE HISTORY:
    Written 12/2026
"""

from __future__ import division

import numpy as np
import scipy.linalg


def associated_legendre(LMAX, x, method='holmes', MMAX=None, astype=np.float64):
    r"""
    Computes fully-normalized associated Legendre Polynomials and their
    first derivative

    Parameters
    ----------
    LMAX: int
        maximum degree of Legendre polynomials
    x: np.ndarray
        elements ranging from -1 to 1

        Typically :math:`\cos(\theta)`, where :math:`\theta`
        is the colatitude in radians
    method: str, default 'holmes'
        Method for computing the associated Legendre polynomials

            - ``'colombo'``
            - ``'holmes'``
            - ``'mohlenkamp'``
    MMAX: int or NoneType, default None
        maximum order of Associated Legendre polynomials
    astype: np.dtype, default np.float64
        output variable data type

    Returns
    -------
    plms: np.ndarray
        fully-normalized Legendre polynomials
    dplms: np.ndarray
        first derivative of Legendre polynomials
    """
    if method.lower() == 'colombo':
        return plm_colombo(LMAX, x, MMAX=MMAX, astype=astype)
    elif method.lower() == 'holmes':
        return plm_holmes(LMAX, x, MMAX=MMAX, astype=astype)
    elif method.lower() == 'mohlenkamp':
        return plm_mohlenkamp(LMAX, x, MMAX=MMAX, astype=astype)
    raise ValueError(f'Unknown method {method}')


def fourier_legendre(lmax, mmax):
    """
    Computes Fourier coefficients of the associated Legendre functions
    :cite:p:`Hofsommer:1960wg,Gruber:2016hn`

    Parameters
    ----------
    lmax: int
        Upper bound of Spherical Harmonic Degrees
    mmax: int
        Upper bound of Spherical Harmonic Orders

    Returns
    -------
    Almk: np.ndarray
        Fourier coefficients

    Notes
    -----
    Adapted from the IDL program ``gen_plms.pro`` written by Sean Swenson
    """

    # allocate for output fourier coefficients
    Almk = np.zeros((lmax + 1, lmax + 1, lmax + 1))
    l_even = np.arange(0, lmax + 1, 2)
    l_odd = np.arange(1, lmax, 2)
    m_even = np.arange(0, mmax + 1, 2)
    m_odd = np.arange(1, mmax, 2)

    # First compute m=0, m=1 terms
    # Compute m = 0, l = even terms
    Almk[l_even, 0, 0] = 1.0
    a1 = (l_even * (l_even + 1.0)) * Almk[l_even, 0, 0]
    Almk[l_even, 0, 2] = a1 / (l_even * (l_even + 1.0) - 2.0)
    for j in range(2, lmax, 2):  # equivalent to 2:lmax-2
        a1 = 2.0 * (l_even * (l_even + 1.0) - j**2.0) * Almk[l_even, 0, j]
        a2 = ((j - 2.0) * (j - 1.0) - l_even * (l_even + 1.0)) * Almk[
            l_even, 0, j - 2
        ]
        dfactor = l_even * (l_even + 1.0) - (j + 2.0) * (j + 1.0)
        Almk[l_even, 0, j + 2] = (a1 + a2) / dfactor

    # Special case for j = 0 fourier coefficient
    Almk[l_even, 0, 0] = Almk[l_even, 0, 0] / 2.0
    # Normalize overall sum to 2 for m == 0
    norm = np.zeros((len(l_even)))
    for j in range(0, lmax + 2, 2):  # equivalent to 0:lmax
        ptemp = np.squeeze(Almk[l_even[:, np.newaxis], 0, m_even])
        dtemp = (
            1.0 / (1.0 - j - m_even)
            + 1.0 / (1.0 + j - m_even)
            + 1.0 / (1.0 - j + m_even)
            + 1.0 / (1.0 + j + m_even)
        )
        norm[l_even // 2] = (
            norm[l_even // 2] + Almk[l_even, 0, j] * np.dot(ptemp, dtemp) / 2.0
        )
    # normalize Almks
    norm = np.sqrt(norm / 2.0)
    for l in range(0, lmax + 2, 2):  # equivalent to 0:lmax
        Almk[l, 0, :] = Almk[l, 0, :] / norm[l // 2]

    # Compute m = 0, l = odd terms
    Almk[l_odd, 0, 1] = 1.0
    a1 = (2.0 - l_odd * (l_odd + 1.0)) * Almk[l_odd, 0, 1]
    Almk[l_odd, 0, 3] = a1 / (6.0 - l_odd * (l_odd + 1.0))
    for j in range(3, lmax - 1, 2):  # equivalent to 3:lmax-3
        a1 = 2.0 * (l_odd * (l_odd + 1.0) - j**2.0) * Almk[l_odd, 0, j]
        a2 = ((j - 2.0) * (j - 1.0) - l_odd * (l_odd + 1.0)) * Almk[
            l_odd, 0, j - 2
        ]
        dfactor = l_odd * (l_odd + 1.0) - (j + 2.0) * (j + 1.0)
        Almk[l_odd, 0, j + 2] = (a1 + a2) / dfactor

    # Normalize overall sum to 2 for m == 0
    norm = np.zeros((len(l_odd)))
    for j in range(1, lmax + 1, 2):  # equivalent to 1:lmax-1
        ptemp = np.squeeze(Almk[l_odd[:, np.newaxis], 0, m_odd])
        dtemp = (
            1.0 / (1.0 - j - m_odd)
            + 1.0 / (1.0 + j - m_odd)
            + 1.0 / (1.0 - j + m_odd)
            + 1.0 / (1.0 + j + m_odd)
        )
        norm[(l_odd - 1) // 2] = (
            norm[(l_odd - 1) // 2]
            + Almk[l_odd, 0, j] * np.dot(ptemp, dtemp) / 2.0
        )
    # normalize Almks
    norm = np.sqrt(norm / 2.0)
    for l in range(1, lmax + 1, 2):  # equivalent to 1:lmax-1
        Almk[l, 0, :] = Almk[l, 0, :] / norm[(l - 1) // 2]

    # Compute m = 1, l = even terms
    Almk[l_even, 1, 0] = 0.0
    Almk[l_even, 1, 2] = 1.0
    for j in range(2, lmax, 2):  # equivalent to 2:lmax-2
        a1 = 2.0 * (l_even * (l_even + 1) - j**2.0 - 2.0) * Almk[l_even, 1, j]
        a2 = ((j - 2.0) * (j - 1.0) - l_even * (l_even + 1)) * Almk[
            l_even, 1, j - 2
        ]
        dfactor = l_even * (l_even + 1.0) - (j + 2.0) * (j + 1.0)
        Almk[l_even, 1, j + 2] = (a1 + a2) / dfactor

    # Normalize overall sum to 4 for m == 1
    # different norm than that of the cosine series
    norm = np.zeros((len(l_even)))
    for j in range(0, lmax + 2, 2):  # equivalent to 0:lmax
        ptemp = np.squeeze(Almk[l_even[:, np.newaxis], 1, m_even])
        dtemp = (
            -1.0 / (1.0 - j - m_even)
            + 1.0 / (1 + j - m_even)
            + 1.0 / (1.0 - j + m_even)
            - 1.0 / (1 + j + m_even)
        )
        norm[l_even // 2] = (
            norm[l_even // 2] + Almk[l_even, 1, j] * np.dot(ptemp, dtemp) / 2.0
        )
    # normalize Almks
    norm = np.sqrt(norm / 4.0)
    for l in range(0, lmax + 2, 2):  # equivalent to 0:lmax
        Almk[l, 1, :] = Almk[l, 1, :] / norm[l // 2]

    # Compute m = 1, l = odd terms
    Almk[l_odd, 1, 1] = 1.0
    Almk[l_odd, 1, 3] = (
        3.0
        * (l_odd * (l_odd + 1) - 2)
        * Almk[l_odd, 1, 1]
        / (l_odd * (l_odd + 1) - 6)
    )
    for j in range(3, lmax - 1, 2):  # equivalent to 3:lmax-3
        a1 = 2.0 * (l_odd * (l_odd + 1.0) - j**2.0 - 2.0) * Almk[l_odd, 1, j]
        a2 = ((j - 2.0) * (j - 1.0) - l_odd * (l_odd + 1.0)) * Almk[
            l_odd, 1, j - 2
        ]
        dfactor = l_odd * (l_odd + 1.0) - (j + 2.0) * (j + 1.0)
        Almk[l_odd, 1, j + 2] = (a1 + a2) / dfactor

    # Normalize overall sum to 4 for m == 1
    norm = np.zeros((len(l_odd)))
    for j in range(1, lmax + 1, 2):  # equivalent to 1:lmax-1
        ptemp = np.squeeze(Almk[l_odd[:, np.newaxis], 1, m_odd])
        dtemp = (
            -1.0 / (1.0 - j - m_odd)
            + 1.0 / (1.0 + j - m_odd)
            + 1.0 / (1.0 - j + m_odd)
            - 1.0 / (1.0 + j + m_odd)
        )
        norm[(l_odd - 1) // 2] = (
            norm[(l_odd - 1) // 2]
            + Almk[l_odd, 1, j] * np.dot(ptemp, dtemp) / 2.0
        )
    # normalize Almks
    norm = np.sqrt(norm / 4.0)
    for l in range(1, lmax + 1, 2):  # equivalent to 1:lmax-1
        Almk[l, 1, :] = Almk[l, 1, :] / norm[(l - 1) // 2]

    # Compute coefficients for m > 0
    # m = 0 terms on rhs have different normalization
    m = 0
    # m = 0, l = even terms
    for l in range(m, lmax - 1):  # equivalent to m:lmax-2
        a1 = (
            np.sqrt((l + m + 2.0) * (l + m + 1.0) / (2.0 * l + 1.0))
            * Almk[l, m, m_even]
        )
        a2 = (
            np.sqrt((l - m + 1.0) * (l - m + 2.0) / (2.0 * l + 5.0))
            * Almk[l + 2, m, m_even]
        )
        a3 = (
            np.sqrt((l - m) * (l - m - 1.0) / (2.0 * l + 1.0) / 2.0)
            * Almk[l, m + 2, m_even]
        )
        dfactor = np.sqrt((l + m + 4.0) * (l + m + 3.0) / (2.0 * l + 5.0) / 2.0)
        Almk[l + 2, m + 2, m_even] = (a1 - a2 + a3) / dfactor

    # m = 0, l = odd terms
    for l in range(m + 1, lmax - 1):  # equivalent to m+1:lmax-2
        a1 = (
            np.sqrt((l + m + 2.0) * (l + m + 1.0) / (2.0 * l + 1.0))
            * Almk[l, m, m_odd]
        )
        a2 = (
            np.sqrt((l - m + 1.0) * (l - m + 2.0) / (2.0 * l + 5.0))
            * Almk[l + 2, m, m_odd]
        )
        a3 = (
            np.sqrt((l - m) * (l - m - 1.0) / (2.0 * l + 1.0) / 2.0)
            * Almk[l, m + 2, m_odd]
        )
        dfactor = np.sqrt((l + m + 4.0) * (l + m + 3.0) / (2.0 * l + 5.0) / 2.0)
        Almk[l + 2, m + 2, m_odd] = (a1 - a2 + a3) / dfactor

    # m = even terms
    for m in range(2, lmax, 2):  # equivalent to 2:lmax-2
        # m = even, > 2, l = even terms
        for l in range(m, lmax, 2):  # equivalent to m:lmax-2
            a1 = (
                np.sqrt((l + m + 2.0) * (l + m + 1.0) / (2.0 * l + 1.0))
                * Almk[l, m, m_even]
            )
            a2 = (
                np.sqrt((l - m + 1.0) * (l - m + 2.0) / (2.0 * l + 5.0))
                * Almk[l + 2, m, m_even]
            )
            a3 = (
                np.sqrt((l - m) * (l - m - 1.0) / (2.0 * l + 1.0))
                * Almk[l, m + 2, m_even]
            )
            dfactor = np.sqrt((l + m + 4.0) * (l + m + 3.0) / (2.0 * l + 5.0))
            Almk[l + 2, m + 2, m_even] = (a1 - a2 + a3) / dfactor

        # m = even, > 2, l = odd terms
        for l in range(m + 1, lmax - 1, 2):
            a1 = (
                np.sqrt((l + m + 2.0) * (l + m + 1.0) / (2.0 * l + 1.0))
                * Almk[l, m, m_odd]
            )
            a2 = (
                np.sqrt((l - m + 1.0) * (l - m + 2.0) / (2.0 * l + 5.0))
                * Almk[l + 2, m, m_odd]
            )
            a3 = (
                np.sqrt((l - m) * (l - m - 1.0) / (2.0 * l + 1.0))
                * Almk[l, m + 2, m_odd]
            )
            dfactor = np.sqrt((l + m + 4.0) * (l + m + 3.0) / (2.0 * l + 5.0))
            Almk[l + 2, m + 2, m_odd] = (a1 - a2 + a3) / dfactor

    # m = odd terms
    for m in range(1, lmax - 1, 2):  # equivalent to 1:lmax-3
        # m = odd, > 1, l = even terms
        for l in range(m + 1, lmax - 1, 2):  # equivalent to m+1,lmax-2
            a1 = (
                np.sqrt((l + m + 2.0) * (l + m + 1.0) / (2.0 * l + 1.0))
                * Almk[l, m, m_even]
            )
            a2 = (
                np.sqrt((l - m + 1.0) * (l - m + 2.0) / (2.0 * l + 5.0))
                * Almk[l + 2, m, m_even]
            )
            a3 = (
                np.sqrt((l - m) * (l - m - 1.0) / (2.0 * l + 1.0))
                * Almk[l, m + 2, m_even]
            )
            dfactor = np.sqrt((l + m + 4.0) * (l + m + 3.0) / (2.0 * l + 5.0))
            Almk[l + 2, m + 2, m_even] = (a1 - a2 + a3) / dfactor

        # m = odd, > 1, l = odd terms
        for l in range(m, lmax - 1, 2):  # equivalent to m:lmax-2
            a1 = (
                np.sqrt((l + m + 2.0) * (l + m + 1.0) / (2.0 * l + 1.0))
                * Almk[l, m, m_odd]
            )
            a2 = (
                np.sqrt((l - m + 1.0) * (l - m + 2.0) / (2.0 * l + 5.0))
                * Almk[l + 2, m, m_odd]
            )
            a3 = (
                np.sqrt((l - m) * (l - m - 1.0) / (2.0 * l + 1.0))
                * Almk[l, m + 2, m_odd]
            )
            dfactor = np.sqrt((l + m + 4.0) * (l + m + 3.0) / (2.0 * l + 5.0))
            Almk[l + 2, m + 2, m_odd] = (a1 - a2 + a3) / dfactor

    # return the fourier coefficients
    return Almk


def gauss_weights(hw, LMAX, CUTOFF=1e-10):
    """
    Computes the Gaussian weights as a function of degree using
    a normalized form of :cite:p:`Jekeli:1981vj`

    Parameters
    ----------
    hw: float
        Gaussian smoothing radius (km)

        The radius is the distance at which the weight drops to half
        its peak value at the shortest wavelength
    LMAX: int
        maximum degree of spherical harmonic coefficients
    CUTOFF: float, default 1e-10
        minimum value for tail of Gaussian averaging function

    Returns
    -------
    wl: np.ndarray
        degree dependent weighting function

    Notes
    -----
    Adapted from the IDL program ``gauss_weights.pro`` written by
    Sean Swenson

    The weights are normalized outside of the function:

    .. code-block:: python

        wt = 2.0 * np.pi * gauss_weights(hw, LMAX)

    This differs from the ``recurs`` subroutine in ``combine.mac.f``,
    which normalizes the weights inside the subroutine and calculates
    them up to degree 150 with ``alpha = log(2)/(1 - cos(hw/6371))``
    """
    # check if distance is smaller than cutoff
    if hw < CUTOFF:
        wl = 1.0 / (2.0 * np.pi)
        return wl
    # allocate for output weights
    wl = np.zeros((LMAX + 1))
    # radius of the Earth in km
    rad_e = 6371.0
    # calculate gaussian weights using recursion
    b = np.log(2.0) / (1.0 - np.cos(hw / rad_e))
    # weight for degree 0
    wl[0] = 1.0 / (2.0 * np.pi)
    # weight for degree 1
    wl[1] = wl[0] * (
        (1.0 + np.exp(-2.0 * b)) / (1.0 - np.exp(-2.0 * b)) - 1.0 / b
    )
    # valid flag
    valid = True
    # spherical harmonic degree
    l = 2
    # while valid (within cutoff)
    # and spherical harmonic degree is less than LMAX
    while valid and (l <= LMAX):
        # calculate weight with recursion
        wl[l] = (1.0 - 2.0 * l) / b * wl[l - 1] + wl[l - 2]
        # weight is less than cutoff
        if wl[l] < CUTOFF:
            # set all weights to cutoff
            wl[l : LMAX + 1] = CUTOFF
            # set valid flag
            valid = False
        # add 1 to l
        l += 1
    # return the gaussian weights
    return wl


def gauss_kernel(hw, LMAX, CUTOFF=1e-15):
    """
    Computes the Legendre coefficients of a Gaussian correlation
    function :cite:p:`Jekeli:1981vj,Swenson:2002hs`

    Parameters
    ----------
    hw: float
        half-width of the Gaussian kernel (km)
    LMAX: int
        maximum degree of spherical harmonic coefficients
    CUTOFF: float, default 1e-15
        minimum value for tail of Gaussian kernel

    Returns
    -------
    wl: np.ndarray
        degree dependent weighting function
    """
    # radius of the Earth in km
    rad_e = 6371.0
    # valid flag
    valid = True
    # allocate for gaussian function
    gl = np.zeros((LMAX + 1))
    # calculate gaussian kernel using recursion
    b = np.log(2.0) / (1.0 - np.cos(hw / rad_e))
    # weight for degree 0
    gl[0] = (1.0 - np.exp(-2.0 * b)) / b
    # weight for degree 1
    gl[1] = (1.0 + np.exp(-2.0 * b)) / b - (1.0 - np.exp(-2.0 * b)) / b**2
    # seed for other spherical harmonic degrees
    l = 2
    # generate Legendre coefficients of Gaussian correlation function
    while valid and (l <= LMAX):
        gl[l] = (1.0 - 2.0 * l) / b * gl[l - 1] + gl[l - 2]
        # check validity
        if gl[l] < CUTOFF:
            gl[l : LMAX + 1] = CUTOFF
            valid = False
        # add to counter for spherical harmonic degree
        l += 1
    # return the gaussian function
    return gl


def legendre(l, x, NORMALIZE=False):
    r"""
    Computes associated Legendre functions for a particular degree
    following :cite:t:`Abramowitz:1965vw,Jacobs:1987vv`

    Parameters
    ----------
    l: int
        degree of Legendre polynomials
    x: np.ndarray
        elements ranging from -1 to 1

        Typically :math:`\cos(\theta)`, where :math:`\theta`
        is the colatitude in radians
    NORMALIZE: bool, default False
        Fully-normalize the Legendre Functions

    Returns
    -------
    Pl: np.ndarray
        legendre polynomials of degree ``l``

    Notes
    -----
    Parallels the MATLAB ``legendre`` function

    Based on a Fortran program by Robert L. Parker, Scripps Institution
    of Oceanography, Institute for Geophysics and Planetary Physics,
    UCSD (1993)
    """
    # verify integer
    l = np.int64(l)
    # check dimensions of input elements
    singular_values = np.ndim(x) == 0
    # verify dimensions
    x = np.atleast_1d(x).flatten()
    # size of the x array
    nx = len(x)
    # tolerances for underflow
    tol = np.sqrt(np.finfo(np.float64).tiny)
    tstart = np.finfo(np.float64).eps

    # for the l = 0 case
    if l == 0:
        Pl = np.ones((1, nx), dtype=np.float64)
        return Pl

    # for all other degrees greater than 0
    rootl = np.sqrt(np.arange(0, 2 * l + 1))  # +1 to include 2*l
    # u is sine of colatitude (cosine of latitude) so that 0 <= u <= 1
    u = np.sqrt(1.0 - x**2)
    P = np.zeros((l + 3, nx), dtype=np.float64)
    # sine of -colatitude to power l
    upow = np.power(-u, l)

    # calculate legendre polynomials for underflow cases
    if np.any((u > 0) & (np.abs(upow) <= tol)):
        # find indices where the power terms are small
        ind = np.flatnonzero((u > 0) & (np.abs(upow) <= tol))
        # approximate solution of x*ln(x) = Pl
        v = 9.2 - np.log(tol) / (l * u[ind])
        w = 1.0 / np.log(v)
        m1 = 1 + l * u[ind] * v * w * (1.0058 + w * (3.819 - w * 12.173))
        m1 = np.where(l < np.floor(m1), l, np.floor(m1)).astype(np.int64)
        # column-by-column recursion
        for k, mm1 in enumerate(m1):
            col = ind[k]
            # calculate two*cotangent for underflow case
            twocot = -2.0 * x[col] / u[col]
            P[mm1 - 1 : l + 1, col] = 0.0
            # start recursion with proper sign
            P[mm1 - 1, col] = np.sign(np.fmod(mm1, 2) - 0.5) * tstart
            if x[col] < 0:
                P[mm1 - 1, col] = np.sign(np.fmod(l + 1, 2) - 0.5) * tstart
            # backwards recursion from m1 to m = 0
            # accumulate the normalization factor
            sumsq = tol.copy()
            for m in range(mm1 - 2, -1, -1):
                P[m, col] = (
                    (m + 1) * twocot * P[m + 1, col]
                    - rootl[l + m + 2] * rootl[l - m - 1] * P[m + 2, col]
                ) / (rootl[l + m + 1] * rootl[l - m])
                sumsq += P[m, col] ** 2
            # calculate scale
            scale = 1.0 / np.sqrt(2.0 * sumsq - P[0, col] ** 2)
            P[0 : mm1 + 1, col] = scale * P[0 : mm1 + 1, col]

    # calculate legendre polynomials for most (normal) cases
    # (no underflow and not polar)
    if np.any((x != 1) & (np.abs(upow) >= tol)):
        # find indices where the power terms are above tolerance
        ind = np.flatnonzero((x != 1) & (np.abs(upow) >= tol))
        # calculate two*cotangent for normal case
        twocot = -2.0 * x[ind] / u[ind]
        # produce normalization constant for the m = l function
        d = np.arange(2, 2 * l + 2, 2)
        c = np.prod(1.0 - 1.0 / d)
        # calculate for degree l and use backwards recursion for other degrees
        P[l, ind] = np.sqrt(c) * upow[ind]
        P[l - 1, ind] = P[l, ind] * twocot * l / rootl[-1]
        # recur downwards to m = 0
        for m in range(l - 2, -1, -1):
            P[m, ind] = (
                P[m + 1, ind] * twocot * (m + 1)
                - P[m + 2, ind] * rootl[l + m + 2] * rootl[l - m - 1]
            ) / (rootl[l + m + 1] * rootl[l - m])

    # polar case (x == +/-1)
    if np.any(u == 0):
        # find indices for values at the poles
        u0 = np.flatnonzero(u == 0)
        P[0, u0] = np.power(x[u0], l)

    # calculate Pl from P
    # and truncate to degree l
    Pl = np.copy(P[0 : l + 1, :])

    # calculate Fully Normalized Associated Legendre functions
    if NORMALIZE:
        # allocate for normalization array
        norm = np.zeros((l + 1))
        # normalization for degree 0
        norm[0] = np.sqrt(2.0 * l + 1)
        # normalization for all other degrees
        m = np.arange(1, l + 1)
        # apply the Condon-Shortley phase
        cs = np.power(-1.0, m)
        norm[1:] = cs * np.sqrt(2.0 * (2.0 * l + 1.0))
        # apply normalization to each row of Pl
        # reshape the normalization array to be compatible with Pl
        Pl *= np.kron(np.ones((1, nx)), norm[:, np.newaxis])
    else:
        # Calculate the unnormalized Legendre functions by multiplying each row
        # by: sqrt((l+m)!/(l-m)!) == sqrt(prod(n-m+1:n+m))
        # following Abramowitz and Stegun
        for m in range(1, l):
            Pl[m, :] *= np.prod(rootl[l - m + 1 : l + m + 1])
        # sectoral case (l = m) should be done separately to handle 0!
        Pl[l, :] *= np.prod(rootl[1:])

    # return the legendre polynomials
    # flattened to singular values if necessary
    if singular_values:
        return Pl[:, 0]
    else:
        return Pl


def legendre_gradient(lmax, mmax):
    """
    Calculates functions for evaluating the integral of a
    product of two fourier series

    Parameters
    ----------
    lmax: int
        Upper bound of Spherical Harmonic Degrees
    mmax: int
        Upper bound of Spherical Harmonic Orders

    Returns
    -------
    Vlmk: np.ndarray
        Fourier coefficients for meridional gradients
    Wlmk: np.ndarray
        Fourier coefficients for zonal gradients
    """
    # compute the fourier coefficients of the associated legendre functions
    Almk = fourier_legendre(lmax, mmax)
    # allocate for output fourier coefficients
    Vlmk = np.zeros((lmax + 1, lmax + 1, lmax + 1))
    Wlmk = np.zeros((lmax + 1, lmax + 1, lmax + 1))
    # for each spherical harmonic degree
    for l in range(1, lmax + 1):
        # degree dependent factor
        dfactor = np.sqrt((2.0 * l + 1.0) / (2.0 * l - 1.0))
        # m=0 special case
        Vfact = np.sqrt(l * (l + 1.0) / 2.0)
        Vlmk[l, 0, :] = Vfact * Almk[l, 1, :]
        for m in range(2, l + 1):  # from 2 to l
            Vfact = np.sqrt((l + m) * (l - m + 1.0) / 4.0)
            Wfact = dfactor * np.sqrt((l - m) * (l - m + 1) / 4.0)
            Vlmk[l, m - 1, :] = Vfact * Almk[l, m, :]
            Wlmk[l, m - 1, :] = -Wfact * Almk[l - 1, m, :]
        # m = 1 terms
        Vfact = np.sqrt(l * (l + 1.0) / 2.0)
        Wfact = dfactor * np.sqrt(l * (l + 1.0) / 2.0)
        Vlmk[l, 1, :] -= Vfact * Almk[l, 0, :]
        Wlmk[l, 1, :] += dfactor * Wfact * Almk[l - 1, 0, :]
        for m in range(2, l + 1):  # from 2 to l
            Vfact = np.sqrt((l + m) * (l - m + 1.0) / 4.0)
            Wfact = dfactor * np.sqrt((l + m) * (l + m - 1) / 4.0)
            Vlmk[l, m, :] -= Vfact * Almk[l, m - 1, :]
            Wlmk[l, m, :] += Wfact * Almk[l - 1, m - 1, :]
        # normalizations
        Vlmk[l, :, :] /= np.sqrt(l * (l + 1.0))
        Wlmk[l, :, :] /= np.sqrt(l * (l + 1.0))
    # return the coefficients
    return (Vlmk, Wlmk)


def legendre_polynomials(lmax, x, ASTYPE=np.float64):
    r"""
    Computes fully-normalized Legendre polynomials and their first derivative
    following :cite:t:`HofmannWellenhof:2006hy`

    Parameters
    ----------
    lmax: int
        maximum degree of Legendre polynomials
    x: np.ndarray
        elements ranging from -1 to 1

        Typically :math:`\cos(\theta)`, where :math:`\theta`
        is the colatitude in radians
    ASTYPE: np.dtype, default np.float64
        output variable data type

    Returns
    -------
    pl: np.ndarray
        fully-normalized Legendre polynomials
    dpl: np.ndarray
        first derivative of Legendre polynomials
    """
    # check dimensions of input elements
    singular_values = np.ndim(x) == 0
    # verify dimensions
    x = np.atleast_1d(x).flatten().astype(ASTYPE)
    # size of the x array
    nx = len(x)
    # verify data type of spherical harmonic truncation
    lmax = np.int64(lmax)
    # output matrix of normalized legendre polynomials
    pl = np.zeros((lmax + 1, nx), dtype=ASTYPE)
    # output matrix of First derivative of Legendre polynomials
    dpl = np.zeros((lmax + 1, nx), dtype=ASTYPE)
    # dummy matrix for the recurrence relation
    ptemp = np.zeros((lmax + 1, nx), dtype=ASTYPE)

    # u is sine of colatitude (cosine of latitude) so that 0 <= s <= 1
    # for x=cos(th): u=sin(th)
    u = np.sqrt(1.0 - x**2)
    # update where u==0 to eps of data type to prevent invalid divisions
    u0 = np.flatnonzero(u == 0)
    u[u0] = np.finfo(u.dtype).eps

    # Initialize the recurrence relation
    ptemp[0, :] = 1.0
    ptemp[1, :] = x
    # Normalization is geodesy convention
    pl[0, :] = ptemp[0, :]
    pl[1, :] = np.sqrt(3.0) * ptemp[1, :]
    for l in range(2, lmax + 1):
        ptemp[l, :] = (((2.0 * l) - 1.0) / l) * x * ptemp[l - 1, :] - (
            (l - 1.0) / l
        ) * ptemp[l - 2, :]
        # Normalization is geodesy convention
        pl[l, :] = np.sqrt((2.0 * l) + 1.0) * ptemp[l, :]
        # Overwrite polar case (x == +/-1)
        pl[l, u0] = np.sqrt((2.0 * l) + 1.0) * x[u0] ** l

    # First derivative of Legendre polynomials
    for l in range(1, lmax + 1):
        fl = np.sqrt(((l**2.0) * (2.0 * l + 1.0)) / (2.0 * l - 1.0))
        dpl[l, :] = (1.0 / u) * (l * x * pl[l, :] - fl * pl[l - 1, :])

    # return the legendre polynomials and their first derivative
    # flattened to singular values if necessary
    if singular_values:
        return (pl[:, 0], dpl[:, 0])
    else:
        return (pl, dpl)


def perturb(rng=None, size=None, DISTRIBUTION='normal'):
    """
    Draws random perturbations for scaling uncertainties in Monte Carlo
    simulations

    Parameters
    ----------
    rng: numpy.random.Generator, int or NoneType, default None
        random number generator or seed for a new generator
    size: int, tuple or NoneType, default None
        output shape
    DISTRIBUTION: str, default 'normal'
        Distribution of the uncertainties

            - ``'normal'``: uncertainties are one standard deviation
            - ``'uniform'``: uncertainties are half-widths of a uniform
              distribution

    Returns
    -------
    perturbation: np.ndarray or float
        random perturbations
    """
    # use existing generator or create a new one from the seed
    rng = np.random.default_rng(rng)
    if DISTRIBUTION == 'normal':
        return rng.standard_normal(size)
    elif DISTRIBUTION == 'uniform':
        return rng.uniform(-1.0, 1.0, size)
    raise ValueError(f'Unknown distribution {DISTRIBUTION}')


def plm_colombo(LMAX, x, MMAX=None, astype=np.float64):
    r"""
    Computes fully-normalized associated Legendre Polynomials and their
    first derivative using a Standard forward column method
    :cite:p:`Colombo:1981vh`

    Parameters
    ----------
    LMAX: int
        maximum degree of Legendre polynomials
    x: np.ndarray
        elements ranging from -1 to 1

        Typically :math:`\cos(\theta)`, where :math:`\theta`
        is the colatitude in radians
    MMAX: int or NoneType, default None
        maximum order of Associated Legendre polynomials
    astype: np.dtype, default np.float64
        output variable data type

    Returns
    -------
    plm: np.ndarray
        fully-normalized Legendre polynomials
    dplm: np.ndarray
        first derivative of Legendre polynomials
    """
    # check dimensions of input elements
    singular_values = np.ndim(x) == 0
    # removing singleton dimensions of x
    x = np.atleast_1d(x).flatten().astype(astype)
    # length of the x array
    jm = len(x)
    # verify data type of spherical harmonic truncation
    LMAX = np.int64(LMAX)
    # upper bound of spherical harmonic orders (default = LMAX)
    if MMAX is None:
        MMAX = np.copy(LMAX)

    # allocating for the plm matrix and differentials
    plm = np.zeros((LMAX + 1, LMAX + 1, jm))
    dplm = np.zeros((LMAX + 1, LMAX + 1, jm))

    # u is sine of colatitude (cosine of latitude) so that 0 <= s <= 1
    # for x=cos(th): u=sin(th)
    u = np.sqrt(1.0 - x**2)
    # update where u==0 to eps of data type to prevent invalid divisions
    u[u == 0] = np.finfo(u.dtype).eps

    # Calculating the initial polynomials for the recursion
    plm[0, 0, :] = 1.0
    plm[1, 0, :] = np.sqrt(3.0) * x
    plm[1, 1, :] = np.sqrt(3.0) * u
    # calculating first derivatives for harmonics of degree 1
    dplm[1, 0, :] = (1.0 / u) * (x * plm[1, 0, :] - np.sqrt(3) * plm[0, 0, :])
    dplm[1, 1, :] = (x / u) * plm[1, 1, :]
    for l in range(2, LMAX + 1):
        for m in range(0, l):  # Zonal and Tesseral harmonics (non-sectorial)
            # Computes the non-sectorial terms from previously computed
            # sectorial terms.
            alm = np.sqrt(
                ((2.0 * l - 1.0) * (2.0 * l + 1.0)) / ((l - m) * (l + m))
            )
            blm = np.sqrt(
                ((2.0 * l + 1.0) * (l + m - 1.0) * (l - m - 1.0))
                / ((l - m) * (l + m) * (2.0 * l - 3.0))
            )
            # if (m == l-1): plm[l-2,m,:] will be 0
            plm[l, m, :] = alm * x * plm[l - 1, m, :] - blm * plm[l - 2, m, :]
            # calculate first derivatives
            flm = np.sqrt(
                ((l**2.0 - m**2.0) * (2.0 * l + 1.0)) / (2.0 * l - 1.0)
            )
            dplm[l, m, :] = (1.0 / u) * (
                l * x * plm[l, m, :] - flm * plm[l - 1, m, :]
            )

        # Sectorial harmonics
        # The sectorial harmonics serve as seed values for the recursion
        # starting with P00 and P11 (outside the loop)
        plm[l, l, :] = (
            u
            * np.sqrt((2.0 * l + 1.0) / (2.0 * l))
            * np.squeeze(plm[l - 1, l - 1, :])
        )
        # calculate first derivatives for sectorial harmonics
        dplm[l, l, :] = np.longdouble(l) * (x / u) * plm[l, l, :]

    # return the legendre polynomials and their first derivative
    # truncating orders to MMAX
    # flattening to singular values if necessary
    if singular_values:
        return plm[:, : MMAX + 1, 0], dplm[:, : MMAX + 1, 0]
    else:
        return plm[:, : MMAX + 1, :], dplm[:, : MMAX + 1, :]


def plm_holmes(LMAX, x, MMAX=None, astype=np.float64):
    r"""
    Computes fully-normalized associated Legendre Polynomials and their
    first derivative using the :cite:t:`Holmes:2002ff` recursion relation

    Parameters
    ----------
    LMAX: int
        maximum degree of Legendre polynomials
    x: np.ndarray
        elements ranging from -1 to 1

        Typically :math:`\cos(\theta)`, where :math:`\theta`
        is the colatitude in radians
    MMAX: int or NoneType, default None
        maximum order of Associated Legendre polynomials
    astype: np.dtype, default np.float64
        output variable data type

    Returns
    -------
    plm: np.ndarray
        fully-normalized Legendre polynomials
    dplm: np.ndarray
        first derivative of Legendre polynomials
    """
    # check dimensions of input elements
    singular_values = np.ndim(x) == 0
    # removing singleton dimensions of x
    x = np.atleast_1d(x).flatten().astype(astype)
    # length of the x array
    jm = len(x)
    # verify data type of spherical harmonic truncation
    LMAX = np.int64(LMAX)
    # upper bound of spherical harmonic orders (default = LMAX)
    if MMAX is None:
        MMAX = np.copy(LMAX)
    # scaling factor
    scalef = 1.0e-280

    # allocate for multiplicative factors, and plms
    f1 = np.zeros(((LMAX + 1) * (LMAX + 2) // 2), dtype=astype)
    f2 = np.zeros(((LMAX + 1) * (LMAX + 2) // 2), dtype=astype)
    p = np.zeros(((LMAX + 1) * (LMAX + 2) // 2, jm), dtype=astype)
    plm = np.zeros((LMAX + 1, LMAX + 1, jm), dtype=astype)
    dplm = np.zeros((LMAX + 1, LMAX + 1, jm), dtype=astype)

    # Precompute multiplicative factors used in recursion relationships
    # Note that prefactors are not used for the case when m=l and m=l-1,
    # as a different recursion is used for these two values.
    k = 2  # k = l*(l+1)/2 + m
    for l in range(2, LMAX + 1):
        k += 1
        f1[k] = (
            np.sqrt(2.0 * l - 1.0) * np.sqrt(2.0 * l + 1.0) / np.longdouble(l)
        )
        f2[k] = (
            np.longdouble(l - 1.0)
            * np.sqrt(2.0 * l + 1.0)
            / (np.sqrt(2.0 * l - 3.0) * np.longdouble(l))
        )
        for m in range(1, l - 1):
            k += 1
            f1[k] = (
                np.sqrt(2.0 * l + 1.0)
                * np.sqrt(2.0 * l - 1.0)
                / (np.sqrt(l + m) * np.sqrt(l - m))
            )
            f2[k] = (
                np.sqrt(2.0 * l + 1.0)
                * np.sqrt(l - m - 1.0)
                * np.sqrt(l + m - 1.0)
                / (np.sqrt(2.0 * l - 3.0) * np.sqrt(l + m) * np.sqrt(l - m))
            )
        k += 2

    # u is sine of colatitude (cosine of latitude) so that 0 <= s <= 1
    # for x=cos(th): u=sin(th)
    u = np.sqrt(1.0 - x**2)
    # update where u==0 to eps of data type to prevent invalid divisions
    u[u == 0] = np.finfo(u.dtype).eps

    # Calculate P(l,0). These are not scaled.
    p[0, :] = 1.0
    p[1, :] = np.sqrt(3.0) * x
    k = 1
    for l in range(2, LMAX + 1):
        k += l
        p[k, :] = f1[k] * x * p[k - l, :] - f2[k] * p[k - 2 * l + 1, :]

    # Calculate P(m,m), P(m+1,m), and P(l,m)
    pmm = np.sqrt(2.0) * scalef
    rescalem = 1.0 / scalef
    kstart = 0

    for m in range(1, LMAX):
        rescalem = rescalem * u
        # Calculate P(m,m)
        kstart += m + 1
        pmm = pmm * np.sqrt(2 * m + 1) / np.sqrt(2 * m)
        p[kstart, :] = pmm
        # Calculate P(m+1,m)
        k = kstart + m + 1
        p[k, :] = x * np.sqrt(2 * m + 3) * pmm
        # Calculate P(l,m)
        for l in range(m + 2, LMAX + 1):
            k += l
            p[k, :] = x * f1[k] * p[k - l, :] - f2[k] * p[k - 2 * l + 1, :]
            p[k - 2 * l + 1, :] = p[k - 2 * l + 1, :] * rescalem
        # rescale
        p[k, :] = p[k, :] * rescalem
        p[k - LMAX, :] = p[k - LMAX, :] * rescalem

    # Calculate P(LMAX,LMAX)
    rescalem = rescalem * u
    kstart += m + 2
    p[kstart, :] = pmm * np.sqrt(2 * LMAX + 1) / np.sqrt(2 * LMAX) * rescalem
    # reshape Legendre polynomials to output dimensions
    for m in range(LMAX + 1):
        for l in range(m, LMAX + 1):
            lm = (l * (l + 1)) // 2 + m
            plm[l, m, :] = p[lm, :]
            # calculate first derivatives
            if l == m:
                dplm[l, m, :] = np.longdouble(m) * (x / u) * plm[l, m, :]
            else:
                flm = np.sqrt(
                    ((l**2.0 - m**2.0) * (2.0 * l + 1.0)) / (2.0 * l - 1.0)
                )
                dplm[l, m, :] = (1.0 / u) * (
                    l * x * plm[l, m, :] - flm * plm[l - 1, m, :]
                )

    # return the legendre polynomials and their first derivative
    # truncating orders to MMAX
    # flattening to singular values if necessary
    if singular_values:
        return plm[:, : MMAX + 1, 0], dplm[:, : MMAX + 1, 0]
    else:
        return plm[:, : MMAX + 1, :], dplm[:, : MMAX + 1, :]


def plm_mohlenkamp(LMAX, x, MMAX=None, astype=np.float64):
    r"""
    Computes fully-normalized associated Legendre Polynomials and their
    first derivative using the :cite:t:`Mohlenkamp:2016vv` recursion relation

    Derived from :cite:t:`Szego:1939tn` recurrence formula for Jacobi Polynomials

    Parameters
    ----------
    LMAX: int
        maximum degree of Legendre polynomials
    x: np.ndarray
        elements ranging from -1 to 1

        Typically :math:`\cos(\theta)`, where :math:`\theta`
        is the colatitude in radians
    MMAX: int or NoneType, default None
        maximum order of Associated Legendre polynomials
    astype: np.dtype, default np.float64
        output variable data type

    Returns
    -------
    plm: np.ndarray
        fully-normalized Legendre polynomials
    dplm: np.ndarray
        first derivative of Legendre polynomials
    """
    # check dimensions of input elements
    singular_values = np.ndim(x) == 0
    # Verify LMAX as integer
    LMAX = np.int64(LMAX)
    # upper bound of spherical harmonic orders (default = LMAX)
    if MMAX is None:
        MMAX = np.copy(LMAX)

    # removing singleton dimensions of x
    x = np.atleast_1d(x).flatten()
    # length of the x array
    sx = len(x)

    # Initialize the output Legendre polynomials
    plm = np.zeros((LMAX + 1, MMAX + 1, sx), dtype=astype)
    dplm = np.zeros((LMAX + 1, LMAX + 1, sx), dtype=astype)
    # Jacobi polynomial for the recurrence relation
    jlmm = np.zeros((LMAX + 1, MMAX + 1, sx))
    # for x=cos(th): u= sin(th)
    u = np.sqrt(1.0 - x**2)
    # update where u==0 to eps of data type to prevent invalid divisions
    u[u == 0] = np.finfo(u.dtype).eps

    # for all spherical harmonic orders of interest
    for mm in range(0, MMAX + 1):  # equivalent to 0:MMAX
        # Initialize the recurrence relation
        # J-1,m,m Term == 0
        # J0,m,m Term
        if mm > 0:
            # j ranges from 1 to mm for the product
            j = np.arange(0, mm) + 1.0
            jlmm[0, mm, :] = np.prod(np.sqrt(1.0 + 1.0 / (2.0 * j))) / np.sqrt(
                2.0
            )
        else:  # if mm == 0: jlmm = 1/sqrt(2)
            jlmm[0, mm, :] = 1.0 / np.sqrt(2.0)
        # Jk,m,m Terms
        for k in range(1, LMAX + 1):  # computation for SH degrees
            # Initialization begins at -1
            # this is to make the formula parallel the function written in
            # Martin Mohlenkamp's Guide to Spherical Harmonics
            # Jacobi General Terms
            if k == 1:  # for degree 1 terms
                jlmm[k, mm, :] = (
                    2.0
                    * x
                    * jlmm[k - 1, mm, :]
                    * np.sqrt(1.0 + (mm - 0.5) / k)
                    * np.sqrt(1.0 - (mm - 0.5) / (k + 2.0 * mm))
                )
            else:  # for all other spherical harmonic degrees
                jlmm[k, mm, :] = 2.0 * x * jlmm[k - 1, mm, :] * np.sqrt(
                    1.0 + (mm - 0.5) / k
                ) * np.sqrt(1.0 - (mm - 0.5) / (k + 2.0 * mm)) - jlmm[
                    k - 2, mm, :
                ] * np.sqrt(1.0 + 4.0 / (2.0 * k + 2.0 * mm - 3.0)) * np.sqrt(
                    1.0 - (1.0 / k)
                ) * np.sqrt(1.0 - 1.0 / (k + 2.0 * mm))
        # Normalization is geodesy convention
        for l in range(mm, LMAX + 1):  # equivalent to mm:LMAX
            if mm == 0:  # Geodesy normalization (m=0) == sqrt(2)*sin(th)^0
                # u^mm term is dropped as u^0 = 1
                plm[l, mm, :] = np.sqrt(2.0) * jlmm[l - mm, mm, :]
            else:  # Geodesy normalization all others == 2*sin(th)^mm
                plm[l, mm, :] = 2.0 * (u**mm) * jlmm[l - mm, mm, :]
            # calculate first derivatives
            if l == mm:
                dplm[l, mm, :] = np.longdouble(mm) * (x / u) * plm[l, mm, :]
            else:
                flm = np.sqrt(
                    ((l**2.0 - mm**2.0) * (2.0 * l + 1.0)) / (2.0 * l - 1.0)
                )
                dplm[l, mm, :] = (1.0 / u) * (
                    l * x * plm[l, mm, :] - flm * plm[l - 1, mm, :]
                )
    # return the legendre polynomials and their first derivative
    # flattening to singular values if necessary
    if singular_values:
        return plm[:, :, 0], dplm[:, :, 0]
    else:
        return plm, dplm


# PURPOSE: least-squares solutionm
def solve(A, B, SOLVER='lstsq', RIDGE_LAMBDA: float = 0.0):
    r"""
    Solve a linear system of equations with a specified solver

    Parameters
    ----------
    A: np.ndarray
        coefficient matrix of the linear system
    B: np.ndarray
        right-hand side vector of the linear system
    SOLVER: str, default 'lstsq'
        solver to use

        - ``'inv'``: matrix inversion
        - ``'lstsq'``: least squares solution
        - ``'gelsy'``: complete orthogonal factorization
        - ``'gelss'``: singular value decomposition (SVD)
        - ``'gelsd'``: SVD with divide and conquer method
        - ``'ridge'``: ridge regression
    RIDGE_LAMBDA: float, default 0.0
        ridge regression parameter that minimizes
        :math:`\|AX - B\|^2 + \lambda\|X\|^2`
        
        A parameter of 0 is the ordinary least squares solution

    Returns
    -------
    np.ndarray
        solution vector X of the linear system
    """
    if SOLVER == 'inv':
        return np.dot(np.linalg.inv(A), B)
    elif SOLVER == 'lstsq':
        return np.linalg.lstsq(A, B, rcond=-1)[0]
    elif SOLVER in ('gelsd', 'gelsy', 'gelss'):
        return scipy.linalg.lstsq(A, B, lapack_driver=SOLVER)[0]
    elif SOLVER == 'ridge':
        TM1 = np.dot(np.transpose(A), A)
        ridge = np.eye(A.shape[1]) * RIDGE_LAMBDA
        TM2 = np.dot(np.transpose(A), B)
        return np.dot(np.linalg.inv(TM1 + ridge), TM2)
    raise ValueError(f'Unknown solver {SOLVER}')
