#!/usr/bin/env python
"""
convolve_degree_one.py
Written by Tyler Sutterley (12/2026)

Calculates geocenter time series by convolving GRACE/GRACE-FO spherical
    harmonics with the degree one sensitivity kernel from kernel_degree_one.py

The degree one inversion of Swenson et al. (2008) and Sutterley and
    Velicogna (2019) is linear in the input spherical harmonics:

    D = I^-1 (C(Y) - G(Y))

Both C and G are linear functionals of the harmonics Y, so the solution
    can be written as a single (n_harm x 3) sensitivity kernel K:

    D[d] = sum_k K[k,d] Y[k]

Input harmonics are prepared as in calc_degree_one.py:
    GIA, atmospheric jump and auxiliary fields removed, filtered if
    specified, with degree 1 set to the initial land-side geocenter.
    The degree 1 terms of the removed fields are restored afterwards,
    and the temporal mean is removed.

COMMAND LINE OPTIONS:
    --help: list the command line options
    -D X, --directory X: Working data directory
    -c X, --center X: GRACE/GRACE-FO processing center
    -r X, --release X: GRACE/GRACE-FO data release
    -S X, --start X: starting GRACE/GRACE-FO month
    -E X, --end X: ending GRACE/GRACE-FO month
    -N X, --missing X: Missing GRACE/GRACE-FO months
    -l X, --lmax X: maximum spherical harmonic degree
    -m X, --mmax X: maximum spherical harmonic order
    -R X, --radius X: Gaussian smoothing radius (km)
    -d, --destripe: use decorrelation filter (destriping filter)
    -n X, --love X: Treatment of the Love numbers
    -k X, --kl X: Degree 1 Gravitational Load Love number
    --atm-correction: Apply atmospheric jump correction coefficients
    --pole-tide: Correct for pole tide drift
    --slr-c20 X: Replace C20 coefficients with SLR values
    --slr-21 X: Replace C21 and S21 coefficients with SLR values
    --slr-22 X: Replace C22 and S22 coefficients with SLR values
    --slr-c30 X: Replace C30 coefficients with SLR values
    --slr-c40 X: Replace C40 coefficients with SLR values
    --slr-c50 X: Replace C50 coefficients with SLR values
    -G X, --gia X: GIA model type to read
    --gia-file X: GIA file to read
    -F X, --format X: Input/output data format for harmonics files
    --mean-file X: GRACE/GRACE-FO mean file to remove
    --mean-format X: Input data format for mean file
    --fingerprint: Redistribute land-water flux using sea level fingerprints
    --iterative: Use kernel for converged iterative degree one solutions
    --copy: Copy output files for distribution and archival
    --log: Output log file for each job
    -V, --verbose: Verbose output of processing run
    -M X, --mode X: Permissions mode of the files created

REFERENCES:
    T C Sutterley, and I Velicogna, "Improved estimates of geocenter
        variability from time-variable gravity and ocean model outputs",
        Remote Sensing, 11(18), 2108, (2019).
        https://doi.org/10.3390/rs11182108

UPDATE HISTORY:
    Written 12/2026
"""

from __future__ import annotations

import sys
import os
import time
import shutil
import logging
import pathlib
import argparse
import traceback
import numpy as np
import gravity_toolkit as gravtk
from gravity_toolkit.scripts.kernel_degree_one import (
    convolve_degree_one,
    read_kernel,
)

# attempt imports
netCDF4 = gravtk.utilities.import_dependency('netCDF4')


def info(args):
    logger = logging.getLogger(__name__)
    logger.info(pathlib.Path(sys.argv[0]).name)
    logger.info(args)
    logger.info(f'module name: {__name__}')
    if hasattr(os, 'getppid'):
        logger.info(f'parent process: {os.getppid():d}')
    logger.info(f'process id: {os.getpid():d}')


def convolve_degree_one_ts(
    base_dir,
    PROC,
    DREL,
    LMAX,
    RAD,
    START=None,
    END=None,
    MISSING=None,
    MMAX=None,
    DESTRIPE=False,
    LOVE_NUMBERS=0,
    LOVE_K1=None,
    GIA=None,
    GIA_FILE=None,
    ATM=False,
    POLE_TIDE=False,
    SLR_C20=None,
    SLR_21=None,
    SLR_22=None,
    SLR_C30=None,
    SLR_C40=None,
    SLR_C50=None,
    DATAFORM=None,
    MEAN_FILE=None,
    MEANFORM=None,
    FINGERPRINT=False,
    ITERATIVE=False,
    COPY=False,
    MODE=0o775,
):
    logger = logging.getLogger(__name__)
    base_dir = pathlib.Path(base_dir).expanduser().absolute()
    DIRECTORY = base_dir.joinpath('geocenter')
    DIRECTORY.mkdir(mode=MODE, parents=True, exist_ok=True)
    output_files = []

    DSET = 'GSM'
    DEG1 = 0
    # read GRACE/GRACE-FO GSM harmonics
    grace_Ylms = gravtk.grace_input_months(
        base_dir, PROC, DREL, DSET, LMAX,
        START, END, MISSING, SLR_C20, DEG1,
        MMAX=MMAX,
        SLR_21=SLR_21, SLR_22=SLR_22,
        SLR_C30=SLR_C30, SLR_C40=SLR_C40, SLR_C50=SLR_C50,
        POLE_TIDE=POLE_TIDE, ATM=False, MODEL_DEG1=False,
    )
    GSM_Ylms = gravtk.harmonics().from_dict(grace_Ylms)
    GSM_Ylms.directory = pathlib.Path(grace_Ylms['directory']).expanduser().absolute()

    # read GAC (atmosphere + ocean) for restoring dealiasing
    gac_Ylms = gravtk.grace_input_months(
        base_dir, PROC, DREL, 'GAC', LMAX,
        START, END, MISSING, 'N', DEG1,
        POLE_TIDE=False, ATM=False,
    )
    GAC_Ylms = gravtk.harmonics().from_dict(gac_Ylms)

    # remove mean or use mean file
    if MEAN_FILE:
        mean_Ylms = gravtk.harmonics().from_file(MEAN_FILE, format=MEANFORM, date=False)
        GSM_Ylms.subtract(mean_Ylms)
    else:
        GSM_Ylms.mean(apply=True)
    GAC_Ylms.mean(apply=True)
    GAC = gravtk.geocenter.from_harmonics(GAC_Ylms)

    # destripe if requested
    if DESTRIPE:
        ds_str = '_FL'
        GSM_Ylms = GSM_Ylms.destripe()
    else:
        ds_str = ''

    tdec = np.copy(GSM_Ylms.time)
    months = np.copy(GSM_Ylms.month)
    n_files = len(GSM_Ylms)

    # read love numbers
    EXPANSION = 320 if FINGERPRINT else LMAX
    LOVE = gravtk.load_love_numbers(
        EXPANSION, LOVE_NUMBERS=LOVE_NUMBERS, REFERENCE='CF', FORMAT='class'
    )
    if LOVE_K1:
        LOVE.kl[1] = np.copy(LOVE_K1)
    if not MMAX:
        MMAX = np.copy(LMAX)
    gw_str = f'_r{RAD:0.0f}km' if RAD != 0 else ''
    slf_str = '_SLF' if FINGERPRINT else ''
    iter_str = '_iter' if ITERATIVE else ''

    # output flag for low-degree harmonic replacements
    C21_str = f'_w{SLR_21}_21' if SLR_21 in ('CSR', 'GFZ', 'GSFC') else ''
    C22_str = f'_w{SLR_22}_22' if SLR_22 in ('CSR', 'GSFC') else ''
    C30_str = '' if SLR_C30 in ('GSFC',) else (
        f'_w{SLR_C30}_C30' if SLR_C30 in ('CSR', 'GFZ', 'LARES') else '')
    C40_str = f'_w{SLR_C40}_C40' if SLR_C40 in ('CSR', 'GSFC', 'LARES') else ''
    C50_str = f'_w{SLR_C50}_C50' if SLR_C50 in ('CSR', 'GSFC', 'LARES') else ''
    slr_str = ''.join([C21_str, C22_str, C30_str, C40_str, C50_str])

    # ocean model string (always MPIOM/OMCT for RL06/RL07)
    model_str = 'MPIOM' if DREL in ('RL06', 'RL07') else 'OMCT'

    # read GIA model
    GIA_Ylms_rate = gravtk.gia(lmax=LMAX).from_GIA(GIA_FILE, GIA=GIA, mmax=MMAX)
    gia_str = f'_{GIA_Ylms_rate.title}' if GIA else ''
    GIA_Ylms = GIA_Ylms_rate.drift(tdec, epoch=2003.3)
    GIA_Ylms.month[:] = np.copy(months)
    gia = gravtk.geocenter.from_harmonics(GIA_Ylms)

    # read atmospheric jump corrections
    ATM_Ylms = GSM_Ylms.zeros_like()
    ATM_Ylms.time[:] = np.copy(tdec)
    ATM_Ylms.month[:] = np.copy(months)
    if ATM:
        atm_corr = gravtk.read_ecmwf_corrections(base_dir, LMAX, months)
        ATM_Ylms.clm[:] = np.copy(atm_corr['clm'])
        ATM_Ylms.slm[:] = np.copy(atm_corr['slm'])
        ATM_Ylms.mean(apply=True)
    ATM_Ylms = ATM_Ylms.truncate(lmax=LMAX, mmax=MMAX)
    atm = gravtk.geocenter.from_harmonics(ATM_Ylms)

    # set degree 1 to seasonal geocenter as initial land-side estimate
    seasonal = gravtk.geocenter.land_seasonal(tdec)
    GSM_Ylms.clm[1, 0, :] = seasonal.C10[:]
    GSM_Ylms.clm[1, 1, :] = seasonal.C11[:]
    GSM_Ylms.slm[1, 1, :] = seasonal.S11[:]

    # subtract GIA and ATM from harmonics (working copy)
    input_Ylms = GSM_Ylms.copy()
    input_Ylms.subtract(GIA_Ylms)
    input_Ylms.subtract(ATM_Ylms)

    # read sensitivity kernel
    args = ('KERNEL', LMAX, '' if MMAX == LMAX else f'M{MMAX:d}', gw_str, slf_str, 'nc')
    KERNEL_FILE = DIRECTORY.joinpath('{0}_L{1:d}{2}{3}{4}.{5}'.format(*args))
    kernel = read_kernel(KERNEL_FILE)
    logger.info(str(KERNEL_FILE))

    # convolve harmonics with the sensitivity kernel
    DEG1 = convolve_degree_one(input_Ylms, kernel, ITERATIVE=ITERATIVE)
    DEG1.time = np.copy(tdec)
    DEG1.month = np.copy(months)

    # restore GIA and ATM degree 1 contributions
    DEG1.C10 += gia.C10 + atm.C10
    DEG1.C11 += gia.C11 + atm.C11
    DEG1.S11 += gia.S11 + atm.S11

    # remove temporal mean
    DEG1.mean(apply=True)

    # version with atmospheric and oceanic dealiasing restored
    aod = DEG1.copy()
    aod.add(GAC)

    # write output files
    file_format = '{0}_{1}_{2}{3}{4}{5}{6}{7}{8}.{9}'
    output_format = '{0:11.4f}{1:14.6e}{2:14.6e}{3:14.6e} {4:03d}\n'
    suffix = dict(ascii='txt', netCDF4='nc', HDF5='H5')

    for AOD in ['', '_wAOD']:
        a1 = (PROC, DREL, model_str, slf_str, iter_str, slr_str,
              gia_str, AOD, ds_str, 'txt')
        FILE1 = DIRECTORY.joinpath(file_format.format(*a1))
        with FILE1.open(mode='w', encoding='utf8') as fid1:
            _print_header(fid1)
            _print_harmonic(fid1, LOVE.kl[1])
            _print_global(fid1, PROC, DREL, model_str, SLR_C20, SLR_21, months)
            _print_variables(fid1, 'single precision', 'fully normalized')
            for t, mon in enumerate(months):
                gc = aod if AOD else DEG1
                fid1.write(output_format.format(
                    tdec[t], gc.C10[t], gc.C11[t], gc.S11[t], mon))
        FILE1.chmod(mode=MODE)
        output_files.append(FILE1)
        logger.info(str(FILE1))

        if COPY:
            a2 = (PROC, DREL, model_str, slf_str, iter_str, '', '', AOD, '', 'txt')
            FILE2 = DIRECTORY.joinpath(file_format.format(*a2))
            if not FILE2.exists():
                os.symlink(FILE1, FILE2)
            output_files.append(FILE2)
            today = time.strftime('_%Y-%m-%d', time.localtime())
            a3 = (PROC, DREL, model_str, slf_str, iter_str, '', '', AOD, today, 'txt')
            FILE3 = DIRECTORY.joinpath(file_format.format(*a3))
            shutil.copyfile(FILE1, FILE3)
            shutil.copystat(FILE1, FILE3)
            output_files.append(FILE3)

    # netCDF4 output
    a4 = (PROC, DREL, model_str, slf_str, iter_str, slr_str, gia_str, '', ds_str, 'nc')
    FILE4 = DIRECTORY.joinpath(file_format.format(*a4))
    with netCDF4.Dataset(FILE4, mode='w') as fileID:
        fileID.createDimension('time', n_files)
        attrs = {
            'time': {'units': 'years', 'long_name': 'Date_in_Decimal_Years'},
            'month': {'long_name': 'GRACE_month', 'units': 'months since 2001-12-01'},
            'C10': {'units': 'fully_normalized',
                    'long_name': 'cosine_spherical_harmonic_of_degree_1,_order_0'},
            'C11': {'units': 'fully_normalized',
                    'long_name': 'cosine_spherical_harmonic_of_degree_1,_order_1'},
            'S11': {'units': 'fully_normalized',
                    'long_name': 'sine_spherical_harmonic_of_degree_1,_order_1'},
        }
        nc = {}
        nc['time'] = fileID.createVariable('time', tdec.dtype, ('time',))
        nc['month'] = fileID.createVariable('month', months.dtype, ('time',))
        nc['C10'] = fileID.createVariable('C10', 'f8', ('time',))
        nc['C11'] = fileID.createVariable('C11', 'f8', ('time',))
        nc['S11'] = fileID.createVariable('S11', 'f8', ('time',))
        nc['time'][:] = tdec
        nc['month'][:] = months
        nc['C10'][:] = DEG1.C10
        nc['C11'][:] = DEG1.C11
        nc['S11'][:] = DEG1.S11
        for key, att in attrs.items():
            for att_name, att_val in att.items():
                nc[key].setncattr(att_name, att_val)
        fileID.title = 'GRACE/GRACE-FO Geocenter from kernel convolution'
        fileID.source = f'{PROC} {DREL} convolved with {KERNEL_FILE.name}'
        fileID.date_created = time.strftime('%Y-%m-%d', time.localtime())
    FILE4.chmod(mode=MODE)
    output_files.append(FILE4)
    logger.info(str(FILE4))

    return output_files


def _print_header(fid):
    fid.write('{0}:\n'.format('header'))
    fid.write('  {0}:\n'.format('dimensions'))
    fid.write('    {0:22}: {1:d}\n'.format('degree', 1))
    fid.write('    {0:22}: {1:d}\n'.format('order', 1))
    fid.write('\n')


def _print_harmonic(fid, kl):
    fid.write('  {0}:\n'.format('non-standard_attributes'))
    fid.write('    {0:22}:\n'.format('love_number'))
    fid.write('      {0:20}: {1}\n'.format(
        'long_name', 'Gravitational Load Love Number of Degree 1 (k1)'))
    fid.write('      {0:20}: {1:0.3f}\n'.format('value', kl))
    fid.write('    {0:22}: {1}\n'.format('formatting_string', '(f11.4,3e14.6,i4)'))
    fid.write('\n')


def _print_global(fid, PROC, DREL, MODEL, SLR, S21, month):
    fid.write('  {0}:\n'.format('global_attributes'))
    MISSION = 'GRACE/GRACE-FO'
    fid.write('    {0:22}: {1}\n'.format(
        'title', f'{MISSION} Geocenter Coefficients {PROC} {DREL} (kernel)'))
    fid.write('    {0:22}: {1}\n'.format('processing_level', 3))
    creators = 'Tyler C. Sutterley and Isabella Velicogna'
    fid.write('    {0:22}: {1}\n'.format('creator_name', creators))
    fid.write('    {0:22}: {1}\n'.format('creator_email', 'tsutterl@uw.edu and isabella@uci.edu'))
    calendar_year, calendar_month = gravtk.time.grace_to_calendar(month)
    fid.write('    {0:22}: {1:4.0f}-{2:02.0f}\n'.format(
        'time_coverage_start', calendar_year[0], calendar_month[0]))
    fid.write('    {0:22}: {1:4.0f}-{2:02.0f}\n'.format(
        'time_coverage_end', calendar_year[-1], calendar_month[-1]))
    fid.write('    {0:22}: {1}\n'.format(
        'date_created', time.strftime('%Y-%m-%d', time.localtime())))
    fid.write('\n')


def _print_variables(fid, data_precision, data_units):
    fid.write('  {0}:\n'.format('variables'))
    for var, col in [('mid-epoch_time', '1st'), ('C10', '2nd'),
                     ('C11', '3rd'), ('S11', '4th'), ('month', '5th')]:
        fid.write('    {0:22}:\n'.format(var))
        fid.write('      {0:20}: {1}\n'.format('comment', f'{col} column'))
    fid.write('\n\n# End of YAML header\n')


def arguments():
    parser = argparse.ArgumentParser(
        description='Calculates geocenter time series via kernel convolution',
        fromfile_prefix_chars='@',
    )
    parser.convert_arg_line_to_args = gravtk.utilities.convert_arg_line_to_args
    parser.add_argument('--directory', '-D', type=pathlib.Path,
        default=gravtk.utilities.get_cache_path(ensure_exists=False),
        help='Working data directory')
    parser.add_argument('--center', '-c', metavar='PROC', type=str, required=True,
        help='GRACE/GRACE-FO Processing Center')
    parser.add_argument('--release', '-r', metavar='DREL', type=str, default='RL06',
        help='GRACE/GRACE-FO Data Release')
    parser.add_argument('--lmax', '-l', type=int, default=60,
        help='Maximum spherical harmonic degree')
    parser.add_argument('--mmax', '-m', type=int, default=None,
        help='Maximum spherical harmonic order')
    parser.add_argument('--start', '-S', type=int, default=4,
        help='Starting GRACE/GRACE-FO month')
    parser.add_argument('--end', '-E', type=int, default=232,
        help='Ending GRACE/GRACE-FO month')
    MISSING = [6, 7, 18, 109, 114, 125, 130, 135, 140, 141, 146, 151, 156,
               162, 166, 167, 172, 177, 178, 182, 187, 188, 189, 190, 191,
               192, 193, 194, 195, 196, 197, 200, 201]
    parser.add_argument('--missing', '-N', metavar='MISSING', type=int,
        nargs='+', default=MISSING, help='Missing GRACE/GRACE-FO months')
    parser.add_argument('--love', '-n', type=int, default=0, choices=[0, 1, 2, 3, 4],
        help='Treatment of the Load Love numbers')
    parser.add_argument('--kl', '-k', type=float, default=0.021,
        help='Degree 1 gravitational Load Love number')
    parser.add_argument('--radius', '-R', type=float, default=0,
        help='Gaussian smoothing radius (km)')
    parser.add_argument('--destripe', '-d', default=False, action='store_true',
        help='Use decorrelation (destriping) filter')
    parser.add_argument('--atm-correction', default=False, action='store_true',
        help='Apply atmospheric jump correction coefficients')
    parser.add_argument('--pole-tide', default=False, action='store_true',
        help='Correct for pole tide drift')
    parser.add_argument('--slr-c20', type=str, default=None,
        choices=['CSR', 'GFZ', 'GSFC'], help='Replace C20 with SLR values')
    parser.add_argument('--slr-21', type=str, default=None,
        choices=['CSR', 'GFZ', 'GSFC'], help='Replace C21/S21 with SLR values')
    parser.add_argument('--slr-22', type=str, default=None,
        choices=['CSR', 'GSFC'], help='Replace C22/S22 with SLR values')
    parser.add_argument('--slr-c30', type=str, default=None,
        choices=['CSR', 'GFZ', 'GSFC', 'LARES'], help='Replace C30 with SLR values')
    parser.add_argument('--slr-c40', type=str, default=None,
        choices=['CSR', 'GSFC', 'LARES'], help='Replace C40 with SLR values')
    parser.add_argument('--slr-c50', type=str, default=None,
        choices=['CSR', 'GSFC', 'LARES'], help='Replace C50 with SLR values')
    parser.add_argument('--gia', '-G', type=str, default=None,
        help='GIA model type')
    parser.add_argument('--gia-file', type=pathlib.Path, default=None,
        help='GIA model file')
    parser.add_argument('--format', '-F', type=str, default='netCDF4',
        choices=['ascii', 'netCDF4', 'HDF5'], help='Input/output data format')
    parser.add_argument('--mean-file', type=pathlib.Path,
        help='GRACE/GRACE-FO mean file to remove')
    parser.add_argument('--mean-format', type=str, default='netCDF4',
        choices=['ascii', 'netCDF4', 'HDF5', 'gfc'],
        help='Input data format for mean file')
    parser.add_argument('--fingerprint', default=False, action='store_true',
        help='Redistribute land-water flux using sea level fingerprints')
    parser.add_argument('--iterative', default=False, action='store_true',
        help='Use kernel for converged iterative degree one solutions')
    parser.add_argument('--copy', default=False, action='store_true',
        help='Copy output files for distribution and archival')
    parser.add_argument('--log', default=False, action='store_true',
        help='Output log file for each job')
    parser.add_argument('--verbose', '-V', action='count', default=0,
        help='Verbose output of processing run')
    parser.add_argument('--mode', '-M', type=lambda x: int(x, base=8),
        default=0o775, help='Permissions mode of output files')
    return parser


def main():
    parser = arguments()
    args, _ = parser.parse_known_args()

    loglevels = [logging.CRITICAL, logging.INFO, logging.DEBUG]
    logger = gravtk.utilities.build_logger(__name__, level=loglevels[args.verbose])

    try:
        info(args)
        output_files = convolve_degree_one_ts(
            args.directory,
            args.center,
            args.release,
            args.lmax,
            args.radius,
            START=args.start,
            END=args.end,
            MISSING=args.missing,
            MMAX=args.mmax,
            DESTRIPE=args.destripe,
            LOVE_NUMBERS=args.love,
            LOVE_K1=args.kl,
            GIA=args.gia,
            GIA_FILE=args.gia_file,
            ATM=args.atm_correction,
            POLE_TIDE=args.pole_tide,
            SLR_C20=args.slr_c20,
            SLR_21=args.slr_21,
            SLR_22=args.slr_22,
            SLR_C30=args.slr_c30,
            SLR_C40=args.slr_c40,
            SLR_C50=args.slr_c50,
            DATAFORM=args.format,
            MEAN_FILE=args.mean_file,
            MEANFORM=args.mean_format,
            FINGERPRINT=args.fingerprint,
            ITERATIVE=args.iterative,
            COPY=args.copy,
            MODE=args.mode,
        )
    except Exception as exc:
        logger.critical(f'process id {os.getpid():d} failed')
        logger.error(traceback.format_exc())
        if args.log:
            logfile = gravtk.utilities.create_log_file(
                'failedrun',
                filename=pathlib.Path(sys.argv[0]).name,
                arguments=vars(args),
            )
            logger.info(logfile)
    else:
        if args.log:
            logfile = gravtk.utilities.create_log_file(
                'validrun',
                filename=pathlib.Path(sys.argv[0]).name,
                arguments=vars(args),
                output=output_files,
            )
            logger.info(logfile)


if __name__ == '__main__':
    main()
