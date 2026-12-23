#!/usr/bin/env python
"""
kernel_degree_one.py
Written by Tyler Sutterley (12/2026)

Calculates the sensitivity of geocenter calculations for each degree and order
Can be used to calculate geocenter variations by convolving spherical harmonics
    with the kernel, and to estimate the geocenter uncertainties for sets of
    harmonics (see kernel_degree_one_error.py)

Relation between Geocenter Motion in mm and Normalized Geoid Coefficients
    X = sqrt(3)*a*C11
    Y = sqrt(3)*a*S11
    Z = sqrt(3)*a*C10
where a is the average radius of the Earth (6.371e9 mm)

Load Love Number of Degree 1 for the Center of Figure (CF) Reference Frame:
    kl[1] = -(hl[1]+2*ll[1])/3
Where hl and ll are the displacement Love numbers when the origin is the center
    of mass of the deformed solid Earth
Meaning that kl is defined so that the (l == 1) terms describe the offset
    between the (center of mass of the surface mass + deformed solid Earth)
    and the (center of figure of the deformed solid Earth surface)

The degree one inversion of Swenson et al. (2008) and Sutterley and
    Velicogna (2019) is linear in the input spherical harmonics:

    D = I^-1 (C(Y) - G(Y))

    where I is the 3x3 ocean-function I-matrix
    C is the eustatic (land water) degree one component
    G is the ocean mass degree one component from degrees 2 and greater

Both C and G are linear functionals of the harmonics Y, so the solution
    can be written as a single (n_harm x 3) sensitivity kernel K:

    D[d] = sum_k K[k,d] Y[k]

    where K[k,d] = I^-1 (C_k - G_k) / dfactor[1] is the change in geocenter
    coefficient d (C10, C11, S11) for a unit change in harmonic k
    (both in fully-normalized geodesy units)

The kernel is ordered as [C10, C11, C20, ..., CLL, S11, S21, ..., SLL]
    The degree 1 entries are land-side only (the initial or iterated geocenter
    used for the land mass); the degree 2+ entries include both the land
    and ocean sides

Input harmonics to convolve_degree_one should be prepared in the same way
    as in calc_degree_one.py and monte_carlo_degree_one.py
    (GIA, atmospheric jump and auxiliary fields removed, filtered if
    specified, with degree 1 set to the initial land-side geocenter).
    The degree 1 terms of the removed fields must be restored afterwards,
    and the temporal mean removed

NOTE: with sea level fingerprints, the sea level equation solver stops when
    it converges (at a relative eps), which differs between inputs.
    The fingerprint kernel is linear to roughly that tolerance.

COMMAND LINE OPTIONS:
    --help: list the command line options
    -D X, --directory X: Working data directory
    -l X, --lmax X: maximum spherical harmonic degree
    -m X, --mmax X: maximum spherical harmonic order
    -R X, --radius X: Gaussian smoothing radius (km)
    -n X, --love X: Treatment of the Love Love numbers
        0: Han and Wahr (1995) values from PREM
        1: Gegout (2005) values from PREM
        2: Wang et al. (2012) values from PREM
        3: Wang et al. (2012) values from PREM with hard sediment
        4: Wang et al. (2012) values from PREM with soft sediment
    -k X, --kl X: Degree 1 Gravitational Load Love number
    -s X, --solver X: Least squares solver for degree one solutions
        inv: matrix inversion
        lstsq: least squares solution
        gelsy: complete orthogonal factorization
        gelss: singular value decomposition (SVD)
        gelsd: singular value decomposition (SVD) with divide and conquer method
    --fingerprint: Redistribute land-water flux using sea level fingerprints
    -e X, --expansion X: Spherical harmonic expansion for sea level fingerprints
    --slf-iterations X: Maximum number of iterations for the sea level equation
    --slf-tolerance X: Convergence tolerance for the sea level equation
        set to 0 to always use the maximum number of iterations
    --mask X: Land-sea mask for calculating ocean mass and land water flux
    --log: Output log of files created for each job
    -V, --verbose: Verbose output of processing run
    -M X, --mode X: Permissions mode of the files created

PYTHON DEPENDENCIES:
    numpy: Scientific Computing Tools For Python
        https://numpy.org
    netCDF4: Python interface to the netCDF C library
        https://unidata.github.io/netcdf4-python/netCDF4/index.html

PROGRAM DEPENDENCIES:
    read_love_numbers.py: reads Load Love Numbers from Han and Wahr (1995)
    associated_legendre.py: Computes fully normalized associated
        Legendre polynomials
    gauss_weights.py: Computes the Gaussian weights as a function of degree
    gen_stokes.py: converts a spatial field into a series of spherical harmonics
    sea_level_equation.py: pseudo-spectral sea level equation solver
    geocenter.py: converts between spherical harmonics and geocenter variations
    units.py: class for converting GRACE/GRACE-FO Level-2 data to specific units
    spatial.py: class for reading, writing and processing spatial data
    utilities.py: download and management utilities for files

REFERENCES:
    T C Sutterley, and I Velicogna, "Improved estimates of geocenter
        variability from time-variable gravity and ocean model outputs",
        Remote Sensing, 11(18), 2108, (2019).
        https://doi.org/10.3390/rs11182108

    S Swenson, D Chambers and J Wahr, "Estimating geocenter variations
        from a combination of GRACE and ocean model output,"
        Journal of Geophysical Research: Solid Earth, 113(B08410), (2008).
        https://doi.org/10.1029/2007JB005338

UPDATE HISTORY:
    Updated 12/2026: calculate the (n_harm x 3) sensitivity kernel directly
        fixes ordering of degree one harmonics excluded from the ocean mass
        fixes normalization of the kernel and love numbers for fingerprints
        add functions to convolve harmonics with the kernel
        output file of kernel replaces file of pairwise covariances
        add sensitivity of degree one to ocean model degree one
        use new structured netCDF4 output function from geoid-toolkit
        add options for sea level equation iterations and tolerance
    Updated 07/2026: use np.einsum for spherical harmonic summations
        use np.radians to convert from degrees to radians
    Updated 06/2024: use wrapper to importlib for optional dependencies
    Updated 09/2023: simplify I-matrix and G-matrix calculations
    Updated 05/2023: use pathlib to define and operate on paths
    Updated 04/2023: add options for least-squares solver
    Updated 02/2023: use love numbers class with additional attributes
    Updated 01/2023: refactored associated legendre polynomials
    Updated 12/2022: single implicit import of gravity toolkit
    Updated 11/2022: use f-strings for formatting verbose or ascii output
    Updated 08/2022: set default land-sea mask file in arguments
    Updated 05/2022: use argparse descriptions within documentation
        use command line option to set degree 1 gravitational love number
    Updated 04/2022: use wrapper function for reading load Love numbers
    Updated 12/2021: additional file level attributes in output file
        can use variable loglevels for verbose output
    Written 11/2021
"""

from __future__ import annotations

import sys
import os
import logging
import pathlib
import argparse
import traceback
import collections
import numpy as np
import gravity_toolkit as gravtk

# attempt imports
netCDF4 = gravtk.utilities.import_dependency('netCDF4')

__all__ = [
    'kernel_degree_one',
    'land_kernel',
    'land_feedback',
    'ocean_kernel',
    'convolve_degree_one',
    'read_kernel',
]


# PURPOSE: keep track of threads
def info(args):
    # get logger
    logger = logging.getLogger(__name__)
    logger.info(pathlib.Path(sys.argv[0]).name)
    logger.info(args)
    logger.info(f'module name: {__name__}')
    if hasattr(os, 'getppid'):
        logger.info(f'parent process: {os.getppid():d}')
    logger.info(f'process id: {os.getpid():d}')


# PURPOSE: calculate the degree one sensitivity kernel
def kernel_degree_one(
    base_dir,
    LMAX,
    RAD,
    MMAX=None,
    LOVE_NUMBERS=0,
    LOVE_K1=None,
    SOLVER='lstsq',
    FINGERPRINT=False,
    EXPANSION=None,
    SLF_ITERATIONS=3,
    SLF_TOLERANCE=1e-4,
    LANDMASK=None,
    MODE=0o775,
):
    # output directory
    base_dir = pathlib.Path(base_dir).expanduser().absolute()
    DIRECTORY = base_dir.joinpath('geocenter')
    # create output directory if non-existent
    DIRECTORY.mkdir(mode=MODE, parents=True, exist_ok=True)
    # list object of output files for file logs (full path)
    output_files = []

    # expansion used for the Legendre polynomials (and Love numbers)
    if EXPANSION is None:
        EXPANSION = LMAX

    # list object of output files for file logs (full path)
    output_files = []

    # output attributes for netCDF files
    attributes = dict(ROOT=collections.OrderedDict())
    # add attributes for software information
    attributes['ROOT']['software_reference'] = gravtk.version.project_name
    attributes['ROOT']['software_version'] = gravtk.version.full_version
    reference = f'Output from {pathlib.Path(sys.argv[0]).name}'
    attributes['ROOT']['reference'] = reference
    # global variables of NetCDF file
    attributes['ROOT']['title'] = 'Geocenter sensitivity kernel'
    attributes['ROOT']['creator_name'] = (
        'Tyler C. Sutterley and Isabella Velicogna'
    )
    attributes['ROOT']['creator_email'] = 'tsutterl@uw.edu and isabella@uci.edu'
    attributes['ROOT']['creator_url'] = (
        'https://www.ess.uci.edu/~velicogna/index.html'
    )
    attributes['ROOT']['reference'] = 'https://doi.org/10.3390/rs11182108'
    attributes['ROOT']['creator_type'] = 'group'
    attributes['ROOT']['creator_institution'] = (
        'University of Washington; University of California, Irvine'
    )
    attributes['ROOT']['source'] = 'derived'
    attributes['ROOT']['title'] = 'Geocenter sensitivity kernel'
    attributes['ROOT']['summary'] = (
        'Sensitivity of geocenter coefficients to each spherical harmonic '
        'degree and order.  Geocenter coefficients represent the '
        'largest-scale variability of hydrologic, cryospheric, and solid '
        'Earth processes.'
    )
    project = []
    project.append('NASA Gravity Recovery And Climate Experiment (GRACE)')
    project.append('GRACE Follow-On (GRACE-FO)')
    attributes['ROOT']['project'] = ', '.join(project)
    attributes['ROOT']['processing_level'] = 3
    ack = []
    ack.append('GRACE is a joint mission of NASA (USA) and DLR (Germany)')
    ack.append('GRACE-FO is a joint mission of NASA (USA) and GFZ (Germany)')
    attributes['ROOT']['acknowledgement'] = ', '.join(ack)
    keywords = []
    keywords.append('GRACE')
    keywords.append('GRACE-FO')
    keywords.append('Spherical Harmonic Model')
    keywords.append('Gravitational Field')
    keywords.append('Geopotential')
    keywords.append('Time Variable Gravity')
    keywords.append('Mass Transport')
    keywords.append('Satellite Geodesy')
    attributes['ROOT']['keywords'] = ', '.join(keywords)
    vocabulary = 'NASA Global Change Master Directory (GCMD) Science Keywords'
    attributes['ROOT']['keywords_vocabulary'] = vocabulary

    # read load love numbers
    LOVE = gravtk.load_love_numbers(
        EXPANSION,
        LOVE_NUMBERS=LOVE_NUMBERS,
        REFERENCE='CF',
        FORMAT='class',
    )
    # add attributes for earth model and love numbers
    attributes['ROOT']['earth_model'] = LOVE.model
    attributes['ROOT']['earth_love_numbers'] = LOVE.citation
    attributes['ROOT']['reference_frame'] = LOVE.reference
    # set gravitational load love number to a specific value
    if LOVE_K1:
        LOVE.kl[1] = np.copy(LOVE_K1)
    attributes['ROOT']['love_number_k1'] = LOVE.kl[1]
    # maximum spherical harmonic order
    if not MMAX:
        MMAX = np.copy(LMAX)
    order_str = f'M{MMAX:d}' if MMAX and (MMAX != LMAX) else ''
    # add attributes for LMAX and MMAX
    attributes['ROOT']['max_degree'] = LMAX
    attributes['ROOT']['max_order'] = MMAX

    # Factor for converting to Mass SH
    factors = gravtk.units(lmax=LMAX).harmonic(*LOVE)
    dfactor = factors.cmwe
    # add attributes for earth parameters
    attributes['ROOT']['dfactor'] = dfactor[1]
    attributes['ROOT']['earth_radius'] = f'{factors.rad_e:0.3f} cm'
    attributes['ROOT']['earth_density'] = f'{factors.rho_e:0.3f} g/cm^3'
    attributes['ROOT']['earth_gravity_constant'] = f'{factors.GM:0.3f} cm^3/s^2'

    # read land-sea mask
    landsea = gravtk.spatial().from_netCDF4(
        LANDMASK, date=False, varname='LSMASK'
    )
    attributes['ROOT']['land_mask'] = pathlib.Path(LANDMASK).name
    # get spatial paramters from land-sea mask
    dlon, dlat = landsea.spacing
    nlat, nlon = landsea.shape
    dphi = np.radians(dlon)
    dth = np.radians(dlat)
    phi = np.radians(np.squeeze(landsea.lon))
    th = np.radians(90.0 - np.squeeze(landsea.lat))
    # land function (land and island levels) and ocean function
    land_function = np.zeros((nlon, nlat), dtype=np.float64)
    indx, indy = np.nonzero((landsea.data.T >= 1) & (landsea.data.T <= 3))
    land_function[indx, indy] = 1.0
    ocean_function = 1.0 - land_function

    # Legendre polynomials up to the expansion
    PLM, dPLM = gravtk.math.plm_holmes(EXPANSION, np.cos(th))

    # Gaussian Smoothing (Jekeli, 1981)
    if RAD != 0:
        wt = 2.0 * np.pi * gravtk.math.gauss_weights(RAD, LMAX)
        gw_str = f'_r{RAD:0.0f}km'
        attributes['ROOT']['smoothing_radius'] = f'{RAD:0.0f} km'
    else:
        # else = 1
        wt = np.ones((LMAX + 1))
        gw_str = ''

    # solution attributes
    attributes['ROOT']['solver'] = SOLVER
    if FINGERPRINT:
        attributes['ROOT']['eustatic_sea_level'] = 'self_attraction_and_loading'
        attributes['ROOT']['expansion'] = EXPANSION
        attributes['ROOT']['slf_iterations'] = SLF_ITERATIONS
        attributes['ROOT']['slf_tolerance'] = SLF_TOLERANCE
        slf_str = '_SLF'
    else:
        attributes['ROOT']['eustatic_sea_level'] = 'uniform_redistribution'
        slf_str = ''

    # column array indices
    l, m, cs = gravtk.harmonics.stacked_indices(LMAX, mmax=MMAX, lmin=1)
    n_harm = len(l)
    # factor converting each harmonic to smoothed mass
    fit_factor = dfactor[l] * wt[l]

    # 4-pi normalization
    norm = 1.0 / (4.0 * np.pi)
    # normalized integration factors (solid angle)
    int_fact = norm * np.sin(th) * dphi * dth
    # cos(m*phi) and sin(m*phi) using Euler's formula
    mm = np.arange(0, MMAX + 1)
    m_phi = np.exp(1j * np.einsum('m,p->mp', mm, phi))
    # degree one functions (C10, C11, S11)
    P10 = PLM[1, 0, :]
    P11 = PLM[1, 1, :]
    P1 = np.zeros((3, nlon, nlat))
    P1[0] = np.einsum('h,p->ph', P10, m_phi[0, :].real)
    P1[1] = np.einsum('h,p->ph', P11, m_phi[1, :].real)
    P1[2] = np.einsum('h,p->ph', P11, m_phi[1, :].imag)
    # truncate legendre polynomials to degree and order
    plm = np.einsum(
        'lmh...,h...->lmh...', PLM[: LMAX + 1, : MMAX + 1, :], int_fact
    )

    # I-Parameter matrix (see equations 12 and 13 of Swenson et al., 2008)
    # accounts for the fact that the GRACE data only includes
    # spherical harmonic degrees greater than or equal to 2
    IMAT = np.einsum('h,iph,ph,jph->ji', int_fact, P1, ocean_function, P1)

    # G matrix: ocean mass degree one from degrees 2 and greater
    W = np.einsum('dph,ph->dph', P1, ocean_function)
    Wm = np.einsum('dph,mp->dmh', W, m_phi)
    Wlm = np.einsum('lmh,dmh->dlm', plm, Wm)
    G = fit_factor * np.where(cs == 0, Wlm.real[:, l, m], Wlm.imag[:, l, m])
    G[:, l == 1] = 0.0

    # C matrix: eustatic degree one from the land mass
    C = np.zeros((3, n_harm))
    if FINGERPRINT:
        for k in range(n_harm):
            # unit mass map for harmonic k
            trig = m_phi[m[k], :].real if (cs[k] == 0) else m_phi[m[k], :].imag
            lmass = fit_factor[k] * np.einsum('h,p->ph', PLM[l[k], m[k]], trig)
            # 1) calculate total land mass
            land_Ylms = gravtk.gen_stokes(
                lmass * land_function,
                landsea.lon,
                landsea.lat,
                UNITS=1,
                LMIN=0,
                LMAX=EXPANSION,
                PLM=PLM,
                LOVE=LOVE,
            )
            # 2) calculate sea level fingerprints of land mass
            sea_level = gravtk.sea_level_equation(
                land_Ylms.clm,
                land_Ylms.slm,
                landsea.lon,
                landsea.lat,
                land_function,
                LMAX=EXPANSION,
                LOVE=LOVE,
                BODY_TIDE_LOVE=0,
                FLUID_LOVE=0,
                ITERATIONS=SLF_ITERATIONS,
                TOLERANCE=SLF_TOLERANCE,
                POLAR=True,
                PLM=PLM,
                FILL_VALUE=0,
            )
            # 3) convert sea level fingerprints into spherical harmonics
            slf_Ylms = gravtk.gen_stokes(
                sea_level,
                landsea.lon,
                landsea.lat,
                UNITS=1,
                LMIN=0,
                LMAX=1,
                PLM=PLM[:2, :2, :],
                LOVE=LOVE,
            )
            # 4) convert the slf degree 1 harmonics to mass with dfactor
            C[0, k] = slf_Ylms.clm[1, 0] * dfactor[1]
            C[1, k] = slf_Ylms.clm[1, 1] * dfactor[1]
            C[2, k] = slf_Ylms.slm[1, 1] * dfactor[1]
    else:
        # spherical harmonics of the ocean function to degree 1
        ocean_Ylms = gravtk.gen_stokes(
            ocean_function,
            landsea.lon,
            landsea.lat,
            UNITS=1,
            LMIN=0,
            LMAX=1,
            LOVE=LOVE,
            PLM=PLM[:2, :2, :],
        )
        # total ocean mass
        ocean_total = dfactor[0] * ocean_Ylms.clm[0, 0]
        # total land mass
        d = np.tensordot(m_phi, land_function, axes=(1, 0))
        land_Ylms = np.einsum('lmh,mh->lm', plm, d)
        land_total = fit_factor * np.where(
            cs == 0, land_Ylms.real[l, m], land_Ylms.imag[l, m]
        )
        # ratio between the total land mass and the total mass of
        # 1 cm of ocean height (negative as positive land = sea level drop)
        eustatic_ratio = -land_total / ocean_total
        # scale degree one coefficients of ocean function with ratio
        # and convert the eustatic degree 1 harmonics to mass with dfactor
        C[0, :] = ocean_Ylms.clm[1, 0] * dfactor[1] * eustatic_ratio
        C[1, :] = ocean_Ylms.clm[1, 1] * dfactor[1] * eustatic_ratio
        C[2, :] = ocean_Ylms.slm[1, 1] * dfactor[1] * eustatic_ratio

    # degree one solutions for each harmonic converted back to
    # fully-normalized geodesy units
    land = gravtk.math.solve(IMAT, C, SOLVER=SOLVER).T / dfactor[1]
    ocean = gravtk.math.solve(IMAT, G, SOLVER=SOLVER).T / dfactor[1]

    # variable attributes
    # attributes for degree and order
    attributes['l'] = {}
    attributes['m'] = {}
    attributes['cs'] = {}
    attributes['l']['long_name'] = 'spherical_harmonic_degree'
    attributes['l']['units'] = 'Wavenumber'
    attributes['m']['long_name'] = 'spherical_harmonic_order'
    attributes['m']['units'] = 'Wavenumber'
    attributes['cs']['long_name'] = 'cosine/sine harmonics'
    attributes['cs']['flag_meanings'] = '0: cosine, 1: sine'
    attributes['cs']['flag_values'] = [0, 1]
    # attributes for the kernels
    attributes['land'] = {}
    attributes['ocean'] = {}
    attributes['kernel'] = {}
    attributes['land']['units'] = 'fully_normalized'
    attributes['land']['long_name'] = (
        'degree_one_sensitivity_kernel_land_component'
    )
    attributes['ocean']['units'] = 'fully_normalized'
    attributes['ocean']['long_name'] = (
        'degree_one_sensitivity_kernel_ocean_component'
    )
    attributes['kernel']['units'] = 'fully_normalized'
    attributes['kernel']['long_name'] = 'degree_one_sensitivity_kernel'
    attributes['kernel']['description'] = (
        'change in geocenter coefficient for a unit change in each harmonic'
    )
    # attributes for I-parameter matrix
    attributes['IMAT'] = {}
    attributes['IMAT']['long_name'] = 'I-parameter_matrix'
    # attributes for geocenter
    geo = 1 + np.arange(3)
    attributes['geocenter'] = {}
    attributes['geocenter']['units'] = '1'
    attributes['geocenter']['long_name'] = 'Geocenter'
    attributes['geocenter']['flag_meanings'] = '1: C10, 2: C11, 3: S11'
    attributes['geocenter']['flag_values'] = [1, 2, 3]
    attributes['geocenter']['valid_min'] = 1
    attributes['geocenter']['valid_max'] = 3

    # dictionary describing the output netCDF4 structure
    struct = dict(
        dimensions={'lm': n_harm, 'row': 3, 'col': 3},
        variables={
            'l': ('lm',),
            'm': ('lm',),
            'cs': ('lm',),
            'geocenter': ('col',),
            'land': ('lm', 'col'),
            'ocean': ('lm', 'col'),
            'kernel': ('lm', 'col'),
            'IMAT': ('row', 'col'),
        },
    )

    # output variables for netCDF4 file
    output = dict(
        l=l,
        m=m,
        cs=cs,
        geocenter=geo,
        land=land,
        ocean=ocean,
        kernel=land - ocean,
        IMAT=IMAT,
    )

    # save to file with all descriptor flags
    args = ('KERNEL', LMAX, order_str, gw_str, slf_str, 'nc')
    FILE = DIRECTORY.joinpath('{0}_L{1:d}{2}{3}{4}.{5}'.format(*args))
    gravtk.geocenter.to_netCDF4(
        FILE,
        output,
        attributes,
        struct,
    )
    # change the permissions mode
    FILE.chmod(mode=MODE)
    # return the list of output files
    output_files.append(FILE)
    return output_files


# PURPOSE: effective kernel for single or iterated solutions
def land_kernel(kernel: dict, ITERATIVE: bool = False):
    """
    Sensitivity kernel for single or converged iterative solutions

    For the iterative solution, the land-side degree one terms are replaced
    by the geocenter solution itself:

        D = K2 Y + B D  ->  D = (I - B)^-1 K2 Y

    where B is the land-side kernel for degree one and K2 is the kernel for
    degrees 2 and greater. Constant offsets from removing the temporal mean
    within each iteration cancel once the final solution is demeaned

    Parameters
    ----------
    kernel: dict
        Kernel parameters from ``read_kernel``
    ITERATIVE: bool, default False
        Return the kernel for a converged iterative solution

    Returns
    -------
    K: np.ndarray
        (n_harm, 3) sensitivity kernel
    """
    K = np.copy(kernel['kernel'])
    if not ITERATIVE:
        return K
    B = land_feedback(kernel)
    # zero out degree 1 coefficients
    l = kernel['l']
    K[l == 1, :] = 0.0
    # calculate sensitivity kernel
    return np.linalg.solve(np.eye(3) - B, K.T).T


# PURPOSE: land-side degree one feedback of the sensitivity kernel
def land_feedback(kernel: dict):
    """
    Land-side kernel for the degree one harmonics, mapping the input degree
    one coefficients onto the degree one solution (D = B D_in)

    Parameters
    ----------
    kernel: dict
        Kernel parameters from ``read_kernel``

    Returns
    -------
    B: np.ndarray
        (3, 3) land-side degree one kernel
    """
    l, m, cs = kernel['l'], kernel['m'], kernel['cs']
    # indices of C10, C11 and S11 within the column array
    (C10,) = np.flatnonzero((l == 1) & (m == 0) & (cs == 0))
    (C11,) = np.flatnonzero((l == 1) & (m == 1) & (cs == 0))
    (S11,) = np.flatnonzero((l == 1) & (m == 1) & (cs == 1))
    # output land-side degree one kernel
    B = np.zeros((3, 3))
    B[:, 0] = kernel['kernel'][C10, :]
    B[:, 1] = kernel['kernel'][C11, :]
    B[:, 2] = kernel['kernel'][S11, :]
    return B


# PURPOSE: sensitivity of degree one to ocean model degree one
def ocean_kernel(kernel: dict, ITERATIVE: bool = False):
    """
    Sensitivity of the degree one solution to the degree one coefficients
    of an ocean bottom pressure model (OBP - GAD), which enter the
    eustatic term of the inversion directly

        D = I^-1 OBP  (single)
        D = (I - B)^-1 I^-1 OBP  (converged iterative)

    Parameters
    ----------
    kernel: dict
        Kernel parameters from ``read_kernel``
    ITERATIVE: bool, default False
        Return the kernel for a converged iterative solution

    Returns
    -------
    S: np.ndarray
        (3, 3) sensitivity matrix mapping (C10, C11, S11) of the ocean model
        onto (C10, C11, S11) of the degree one solution
    """
    S = np.linalg.inv(kernel['IMAT'])
    if not ITERATIVE:
        return S
    B = land_feedback(kernel)
    return np.linalg.solve(np.eye(3) - B, S)


# PURPOSE: calculate degree one by convolving harmonics with the kernel
def convolve_degree_one(Ylms, kernel: dict, ITERATIVE: bool = False):
    """
    Calculates degree one coefficients by convolving spherical harmonics
    with the degree one sensitivity kernel

    Parameters
    ----------
    Ylms: gravity_toolkit.harmonics
        Spherical harmonics prepared as for the degree one inversion
        (GIA, atmospheric jump and auxiliary fields removed). For the single
        solution, the degree 1 terms are the initial land-side geocenter
        (e.g. seasonal land water model minus removed degree 1 fields)
    kernel: dict
        Kernel parameters from ``read_kernel``
    ITERATIVE: bool, default False
        Calculate the converged iterative solution

    Returns
    -------
    DEG1: gravity_toolkit.geocenter
        degree one coefficients (fully-normalized), before restoring the
        removed degree 1 fields and before removing the temporal mean
    """
    LMAX = int(np.max(kernel['l']))
    MMAX = int(np.max(kernel['m']))
    K = land_kernel(kernel, ITERATIVE=ITERATIVE)
    y = Ylms.stack(lmin=1, lmax=LMAX, mmax=MMAX)
    D = np.einsum('kd,k...->d...', K, y)
    # build dictionary of geocenter coefficients
    d = dict(C10=D[0], C11=D[1], S11=D[2])
    if getattr(Ylms, 'time', None) is not None:
        d['time'] = np.copy(Ylms.time)
    if getattr(Ylms, 'month', None) is not None:
        d['month'] = np.copy(Ylms.month)
    # convert into geocenter object and return
    return gravtk.geocenter().from_dict(d)


# PURPOSE: read degree one sensitivity kernel from file
def read_kernel(FILENAME):
    """
    Reads the degree one sensitivity kernel from a netCDF4 file

    Parameters
    ----------
    FILENAME: str or pathlib.Path
        netCDF4 filename

    Returns
    -------
    kernel: dict
        degree one sensitivity kernel and file attributes
    """
    # output data and attributes
    kernel, attributes = dict(), dict()
    # netCDF4 dimensions and variables to extract
    _dimensions = ('l', 'm', 'cs')
    _variables = ('kernel', 'land', 'ocean', 'IMAT')
    # read netCDF4 file
    with netCDF4.Dataset(FILENAME, mode='r') as fileID:
        # get netCDF4 dimensions
        for key in _dimensions:
            kernel[key] = np.array(fileID.variables[key][:], dtype='i8')
        # get netCDF4 variables and variable attributes
        for key in _variables:
            kernel[key] = np.array(fileID.variables[key][:])
            attributes[key] = {}
            for att in fileID.variables[key].ncattrs():
                attributes[key][att] = fileID.variables[key].getncattr(att)
        # get root level attributes
        attributes['ROOT'] = {}
        for att in fileID.ncattrs():
            attributes['ROOT'][att] = fileID.getncattr(att)
    # degree one conversion factor and love number
    kernel['dfactor'] = attributes['ROOT'].get('dfactor')
    kernel['kl'] = attributes['ROOT'].get('love_number_k1')
    # output attributes
    kernel['attributes'] = attributes
    return kernel


# PURPOSE: create argument parser
def arguments():
    parser = argparse.ArgumentParser(
        description="""Calculates the sensitivity of geocenter calculations
            for each degree and order
            """,
        fromfile_prefix_chars='@',
    )
    parser.convert_arg_line_to_args = gravtk.utilities.convert_arg_line_to_args
    # command line parameters
    # working data directory
    parser.add_argument(
        '--directory',
        '-D',
        type=pathlib.Path,
        default=gravtk.utilities.get_cache_path(ensure_exists=False),
        help='Working data directory',
    )
    # maximum spherical harmonic degree and order
    parser.add_argument(
        '--lmax',
        '-l',
        type=int,
        default=60,
        help='Maximum spherical harmonic degree',
    )
    parser.add_argument(
        '--mmax',
        '-m',
        type=int,
        default=None,
        help='Maximum spherical harmonic order',
    )
    # different treatments of the load Love numbers
    # 0: Han and Wahr (1995) values from PREM
    # 1: Gegout (2005) values from PREM
    # 2: Wang et al. (2012) values from PREM
    # 3: Wang et al. (2012) values from PREM with hard sediment
    # 4: Wang et al. (2012) values from PREM with soft sediment
    parser.add_argument(
        '--love',
        '-n',
        type=int,
        default=0,
        choices=[0, 1, 2, 3, 4],
        help='Treatment of the Load Love numbers',
    )
    parser.add_argument(
        '--kl',
        '-k',
        type=float,
        default=0.021,
        help='Degree 1 gravitational Load Love number',
    )
    # Gaussian smoothing radius (km)
    parser.add_argument(
        '--radius',
        '-R',
        type=float,
        default=0,
        help='Gaussian smoothing radius (km)',
    )
    # least squares solver
    choices = ('inv', 'lstsq', 'gelsd', 'gelsy', 'gelss')
    parser.add_argument(
        '--solver',
        '-s',
        type=str,
        default='lstsq',
        choices=choices,
        help='Least squares solver for degree one solutions',
    )
    # run with sea level fingerprints
    parser.add_argument(
        '--fingerprint',
        default=False,
        action='store_true',
        help='Redistribute land-water flux using sea level fingerprints',
    )
    parser.add_argument(
        '--expansion',
        '-e',
        type=int,
        default=240,
        help='Spherical harmonic expansion for sea level fingerprints',
    )
    # maximum iterations and convergence tolerance for sea level equation
    parser.add_argument(
        '--slf-iterations',
        type=int,
        default=3,
        help='Maximum number of iterations for the sea level equation',
    )
    parser.add_argument(
        '--slf-tolerance',
        type=float,
        default=1e-4,
        help='Convergence tolerance for the sea level equation',
    )
    # land-sea mask for calculating ocean mass and land water flux
    land_mask_file = gravtk.utilities.get_data_path(
        ['data', 'land_fcn_300km.nc']
    )
    parser.add_argument(
        '--mask',
        type=pathlib.Path,
        default=land_mask_file,
        help='Land-sea mask for calculating ocean mass and land water flux',
    )
    # Output log file for each job in forms
    # validrun_2002-04-01T00:00:00_PID-00000.log
    # failedrun_2002-04-01T00:00:00_PID-00000.log
    parser.add_argument(
        '--log',
        default=False,
        action='store_true',
        help='Output log file for each job',
    )
    # print information about processing run
    parser.add_argument(
        '--verbose',
        '-V',
        action='count',
        default=0,
        help='Verbose output of processing run',
    )
    # permissions mode of the local directories and files (number in octal)
    parser.add_argument(
        '--mode',
        '-M',
        type=lambda x: int(x, base=8),
        default=0o775,
        help='Permissions mode of output files',
    )
    # return the parser
    return parser


# This is the main part of the program that calls the individual functions
def main():
    # Read the system arguments listed after the program
    parser = arguments()
    args, _ = parser.parse_known_args()

    # create logger
    loglevels = [logging.CRITICAL, logging.INFO, logging.DEBUG]
    logger = gravtk.utilities.build_logger(
        __name__, level=loglevels[args.verbose]
    )

    # try to run the analysis with listed parameters
    try:
        info(args)
        # run kernel_degree_one algorithm with parameters
        output_files = kernel_degree_one(
            args.directory,
            args.lmax,
            args.radius,
            MMAX=args.mmax,
            LOVE_NUMBERS=args.love,
            LOVE_K1=args.kl,
            SOLVER=args.solver,
            FINGERPRINT=args.fingerprint,
            EXPANSION=args.expansion,
            SLF_ITERATIONS=args.slf_iterations,
            SLF_TOLERANCE=args.slf_tolerance,
            LANDMASK=args.mask,
            MODE=args.mode,
        )
    except Exception as exc:
        # if there has been an error exception
        # print the type, value, and stack trace of the
        # current exception being handled
        logger.critical(f'process id {os.getpid():d} failed')
        logger.error(traceback.format_exc())
        if args.log:  # write failed job completion log file
            logfile = gravtk.utilities.create_log_file(
                'failedrun',
                filename=pathlib.Path(sys.argv[0]).name,
                arguments=vars(args),
            )
            logger.info(logfile)
    else:
        if args.log:  # write successful job completion log file
            logfile = gravtk.utilities.create_log_file(
                'validrun',
                filename=pathlib.Path(sys.argv[0]).name,
                arguments=vars(args),
                output=output_files,
            )
            logger.info(logfile)


# run main program
if __name__ == '__main__':
    main()
