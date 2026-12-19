#!/usr/bin/env python
"""
test_kernel_degree_one.py (12/2026)
Verify that convolving harmonics with the degree one sensitivity kernel
reproduces the map-based inversion of calc_degree_one.py and
monte_carlo_degree_one.py
"""

import pytest
import numpy as np
import gravity_toolkit as gravtk
from gravity_toolkit.scripts import kernel_degree_one as kdo
from gravity_toolkit.scripts import kernel_degree_one_error as kde

LMAX = 12
LANDMASK = gravtk.utilities.get_data_path(['data', 'land_fcn_300km.nc'])


# PURPOSE: map-based degree one inversion transcribed from the time loop
# of calc_degree_one.py (uniform eustatic redistribution)
class DirectInversion:
    def __init__(self, LMAX, RAD=0, LOVE_K1=0.021, SOLVER='lstsq'):
        self.LMAX = LMAX
        self.SOLVER = SOLVER
        LOVE = gravtk.load_love_numbers(
            LMAX, LOVE_NUMBERS=0, REFERENCE='CF', FORMAT='class'
        )
        LOVE.kl[1] = LOVE_K1
        self.LOVE = LOVE
        self.dfactor = gravtk.units(lmax=LMAX).harmonic(*LOVE).cmwe
        landsea = gravtk.spatial().from_netCDF4(
            LANDMASK, date=False, varname='LSMASK'
        )
        self.landsea = landsea
        dlon, dlat = landsea.spacing
        nlat, nlon = landsea.shape
        phi = np.radians(np.squeeze(landsea.lon))
        th = np.radians(90.0 - np.squeeze(landsea.lat))
        land = np.zeros((nlon, nlat))
        indx, indy = np.nonzero((landsea.data.T >= 1) & (landsea.data.T <= 3))
        land[indx, indy] = 1.0
        self.land, self.ocean = land, 1.0 - land
        self.PLM, _ = gravtk.math.plm_holmes(LMAX, np.cos(th))
        self.ocean_Ylms = gravtk.gen_stokes(
            self.ocean, landsea.lon, landsea.lat, UNITS=1, LMIN=0, LMAX=1,
            LOVE=LOVE, PLM=self.PLM[:2, :2, :],
        )
        if RAD != 0:
            wt = 2.0 * np.pi * gravtk.math.gauss_weights(RAD, LMAX)
        else:
            wt = np.ones((LMAX + 1))
        self.plmout = np.einsum('l,l,lmh->lmh', self.dfactor, wt, self.PLM)
        self.int_fact = np.sin(th) * np.radians(dlon) * np.radians(dlat)
        self.norm = 1.0 / (4.0 * np.pi)
        m = np.arange(LMAX + 1)
        self.m_phi = np.exp(1j * np.einsum('m,p->mp', m, phi))
        P10, P11 = self.PLM[1, 0, :], self.PLM[1, 1, :]
        self.P1 = [
            np.einsum('h,p->ph', P10, self.m_phi[0].real),
            np.einsum('h,p->ph', P11, self.m_phi[1].real),
            np.einsum('h,p->ph', P11, self.m_phi[1].imag),
        ]
        self.IMAT = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                self.IMAT[j, i] = self._ocean_integral(self.P1[i], self.P1[j])

    def _ocean_integral(self, A, B):
        return self.norm * np.einsum(
            'h,ph,ph,ph->', self.int_fact, A, self.ocean, B
        )

    def _mass(self, Ylms, lmin):
        sl = slice(lmin, self.LMAX + 1)
        pconv = np.einsum('lmh,lm->mh', self.plmout[sl], Ylms.ilm[sl, :])
        return np.einsum('mp,mh->ph', self.m_phi, pconv).real

    def solve(self, Ylms, OBP=None):
        """single month: returns DMAT/dfactor[1] (fully-normalized)

        OBP: degree one of an ocean model (C10, C11, S11), fully-normalized,
        added to the eustatic term as in calc_degree_one.py (OBP - GAD)
        """
        rmass = self._mass(Ylms, 2)
        GMAT = np.array([self._ocean_integral(P, rmass) for P in self.P1])
        lmass = self._mass(Ylms, 1)
        land_Ylms = gravtk.gen_stokes(
            lmass * self.land, self.landsea.lon, self.landsea.lat, UNITS=1,
            LMIN=0, LMAX=1, PLM=self.PLM[:2, :2, :], LOVE=self.LOVE,
        )
        ratio = -land_Ylms.clm[0, 0] / self.ocean_Ylms.clm[0, 0]
        scale = ratio * self.dfactor[1]
        CMAT = scale * np.array([
            self.ocean_Ylms.clm[1, 0],
            self.ocean_Ylms.clm[1, 1],
            self.ocean_Ylms.slm[1, 1],
        ])
        if OBP is not None:
            CMAT += self.dfactor[1] * np.asarray(OBP)
        DMAT = np.linalg.lstsq(self.IMAT, CMAT - GMAT, rcond=-1)[0]
        return DMAT / self.dfactor[1]


@pytest.fixture(scope='module')
def direct():
    return DirectInversion(LMAX)


@pytest.fixture(scope='module')
def kernel_file(tmp_path_factory):
    base_dir = tmp_path_factory.mktemp('kernel')
    output_files = kdo.kernel_degree_one(
        base_dir, LMAX, 0, LOVE_K1=0.021, LANDMASK=LANDMASK
    )
    return output_files[0]


@pytest.fixture(scope='module')
def kernel(kernel_file):
    return kdo.read_kernel(kernel_file)


def random_harmonics(rng, nt, scale=1e-10):
    Ylms = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
    tril = np.tril(np.ones((LMAX + 1, LMAX + 1)))[:, :, None]
    shape = (LMAX + 1, LMAX + 1, nt)
    Ylms.clm = tril * scale * rng.standard_normal(shape)
    Ylms.slm = tril * scale * rng.standard_normal(shape)
    Ylms.clm[0, :, :] = 0.0
    Ylms.slm[:, 0, :] = 0.0
    Ylms.time = 2003.0 + np.arange(nt) / 12.0
    Ylms.month = np.arange(nt) + 13
    return Ylms


def test_indices(kernel):
    l, m, cs = kernel['l'], kernel['m'], kernel['cs']
    # ordering of [C10, C11, C20, ..., S11, S21, ...]
    lk, mk, ck = [], [], []
    for c in (0, 1):
        for ll in range(1, LMAX + 1):
            for mm in range(c, ll + 1):
                lk.append(ll), mk.append(mm), ck.append(c)
    assert np.all(l == lk) and np.all(m == mk) and np.all(cs == ck)
    # degree one has no ocean-side (G-matrix) sensitivity
    assert np.all(kernel['ocean'][l == 1] == 0.0)


def test_single_solution(direct, kernel):
    rng = np.random.default_rng(42)
    nt = 4
    Ylms = random_harmonics(rng, nt)
    DEG1 = kdo.convolve_degree_one(Ylms, kernel)
    for t in range(nt):
        D = direct.solve(Ylms.index(t))
        np.testing.assert_allclose(
            [DEG1.C10[t], DEG1.C11[t], DEG1.S11[t]], D, rtol=1e-8, atol=1e-22
        )


def test_unit_harmonic(direct, kernel):
    # a single harmonic recovers the corresponding kernel row
    for (l, m, c) in [(2, 0, 0), (3, 1, 1), (1, 1, 1), (LMAX, LMAX, 0)]:
        Ylms = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
        Ylms.clm = np.zeros((LMAX + 1, LMAX + 1))
        Ylms.slm = np.zeros((LMAX + 1, LMAX + 1))
        getattr(Ylms, ('clm', 'slm')[c])[l, m] = 1e-10
        k = np.flatnonzero(
            (kernel['l'] == l) & (kernel['m'] == m) & (kernel['cs'] == c)
        ).item()
        np.testing.assert_allclose(
            1e-10 * kernel['kernel'][k], direct.solve(Ylms),
            rtol=1e-8, atol=1e-22,
        )


def test_iterative_solution(direct, kernel):
    # iterate as in calc_degree_one.py until converged
    rng = np.random.default_rng(7)
    nt = 6
    Ylms = random_harmonics(rng, nt)
    D = np.zeros((3, nt))
    D_prev = np.zeros_like(D)
    for n_iter in range(30):
        for t in range(nt):
            Y = Ylms.index(t)
            if n_iter > 0:
                Y.clm[1, 0], Y.clm[1, 1], Y.slm[1, 1] = D_prev[:, t]
            D[:, t] = direct.solve(Y)
        D_prev = D - D.mean(axis=1, keepdims=True)
    DEG1 = kdo.convolve_degree_one(Ylms, kernel, ITERATIVE=True)
    K = np.array([DEG1.C10, DEG1.C11, DEG1.S11])
    np.testing.assert_allclose(
        K - K.mean(axis=1, keepdims=True), D_prev, rtol=1e-6, atol=1e-20
    )


def test_propagation_monte_carlo(direct, kernel):
    # Monte Carlo with uniform perturbations as in monte_carlo_degree_one.py
    rng = np.random.default_rng(2026)
    delta = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
    delta.clm = np.tril(np.full((LMAX + 1, LMAX + 1), 1e-11))
    delta.slm = np.tril(np.full((LMAX + 1, LMAX + 1), 1e-11))
    delta.slm[:, 0] = 0.0
    delta.clm[1:2, :] = 0.0
    delta.slm[1:2, :] = 0.0
    nt, RUNS = 3, 2000
    runs = np.zeros((3, nt, RUNS))
    for r in range(RUNS):
        Ylms = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
        Ylms.clm = (1.0 - 2.0 * rng.random((LMAX + 1, LMAX + 1, nt))) * \
            delta.clm[:, :, None]
        Ylms.slm = (1.0 - 2.0 * rng.random((LMAX + 1, LMAX + 1, nt))) * \
            delta.slm[:, :, None]
        # kernel-independent map-based inversion for each month
        for t in range(nt):
            runs[:, t, r] = direct.solve(Ylms.index(t, date=False))
        runs[:, :, r] -= runs[:, :, r].mean(axis=1, keepdims=True)
    mc = np.sqrt(np.mean(runs**2, axis=2)).mean(axis=1)
    ERROR = kde.propagate_degree_one(
        delta, kernel, DISTRIBUTION='uniform', N=nt
    )
    expected = np.array([ERROR.C10, ERROR.C11, ERROR.S11])
    # sampling error of an RMS from 2000*3 draws is ~1%
    np.testing.assert_allclose(mc, expected, rtol=0.05)


def test_kernel_file(direct, kernel, kernel_file, tmp_path):
    # file name and attributes written by kernel_degree_one
    assert kernel_file.name == f'KERNEL_L{LMAX:d}.nc'
    assert np.isclose(kernel['kl'], 0.021)
    assert np.isclose(kernel['dfactor'], direct.dfactor[1])
    np.testing.assert_allclose(kernel['IMAT'], direct.IMAT, rtol=1e-12)
    n_harm = (LMAX + 1) * (LMAX + 2) // 2 - 1 + LMAX * (LMAX + 1) // 2
    for key in ('kernel', 'land', 'ocean'):
        assert kernel[key].shape == (n_harm, 3)
    np.testing.assert_allclose(
        kernel['kernel'], kernel['land'] - kernel['ocean'], rtol=1e-12
    )
    # a second file with the same parameters reads identically
    FILE, = kdo.kernel_degree_one(
        tmp_path, LMAX, 0, LOVE_K1=0.021, LANDMASK=LANDMASK
    )
    test = kdo.read_kernel(FILE)
    for key in ('l', 'm', 'cs', 'kernel', 'land', 'ocean', 'IMAT'):
        np.testing.assert_array_equal(test[key], kernel[key])
    # kernel read from file gives the same propagated uncertainties
    delta = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
    delta.clm = np.tril(np.full((LMAX + 1, LMAX + 1), 1e-11))
    delta.slm = np.tril(np.full((LMAX + 1, LMAX + 1), 1e-11))
    for ITERATIVE in (False, True):
        a = kde.propagate_degree_one(delta, kernel, ITERATIVE=ITERATIVE)
        b = kde.propagate_degree_one(delta, test, ITERATIVE=ITERATIVE)
        np.testing.assert_allclose(
            [a.C10, a.C11, a.S11], [b.C10, b.C11, b.S11], rtol=1e-12
        )


def test_ocean_kernel(direct, kernel):
    # ocean model degree one enters the eustatic term of the inversion
    rng = np.random.default_rng(11)
    nt = 6
    Ylms = random_harmonics(rng, nt)
    OBP = 1e-10 * rng.standard_normal((3, nt))
    # single solution: kernel for GRACE plus ocean model sensitivity
    S = kdo.ocean_kernel(kernel)
    DEG1 = kdo.convolve_degree_one(Ylms, kernel)
    expected = np.array([DEG1.C10, DEG1.C11, DEG1.S11]) + S @ OBP
    for t in range(nt):
        np.testing.assert_allclose(
            direct.solve(Ylms.index(t), OBP=OBP[:, t]), expected[:, t],
            rtol=1e-8, atol=1e-22,
        )
    # iterate as in calc_degree_one.py until converged
    D = np.zeros((3, nt))
    D_prev = np.zeros_like(D)
    for n_iter in range(30):
        for t in range(nt):
            Y = Ylms.index(t)
            if n_iter > 0:
                Y.clm[1, 0], Y.clm[1, 1], Y.slm[1, 1] = D_prev[:, t]
            D[:, t] = direct.solve(Y, OBP=OBP[:, t])
        D_prev = D - D.mean(axis=1, keepdims=True)
    S = kdo.ocean_kernel(kernel, ITERATIVE=True)
    DEG1 = kdo.convolve_degree_one(Ylms, kernel, ITERATIVE=True)
    expected = np.array([DEG1.C10, DEG1.C11, DEG1.S11]) + S @ OBP
    np.testing.assert_allclose(
        expected - expected.mean(axis=1, keepdims=True), D_prev,
        rtol=1e-6, atol=1e-20,
    )


def test_ocean_propagation_monte_carlo(direct, kernel):
    # Monte Carlo with uniform perturbations of the ocean model degree one
    rng = np.random.default_rng(2027)
    delta = gravtk.harmonics(lmax=1, mmax=1)
    delta.clm = np.array([[0.0, 0.0], [2e-11, 1e-11]])
    delta.slm = np.array([[0.0, 0.0], [0.0, 3e-11]])
    e1 = np.array([delta.clm[1, 0], delta.clm[1, 1], delta.slm[1, 1]])
    zero = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
    zero.clm = np.zeros((LMAX + 1, LMAX + 1))
    zero.slm = np.zeros((LMAX + 1, LMAX + 1))
    RUNS = 20000
    OBP = (1.0 - 2.0 * rng.random((3, RUNS))) * e1[:, None]
    # the inversion is linear: solve each unit vector then combine
    unit = np.array([direct.solve(zero, OBP=u) for u in np.eye(3)]).T
    runs = unit @ OBP
    mc = np.sqrt(np.mean(runs**2, axis=1))
    # ocean model uncertainties as geocenter coefficients
    ocean = gravtk.geocenter.from_harmonics(delta)
    ERROR = kde.propagate_ocean_degree_one(
        ocean, kernel, DISTRIBUTION='uniform'
    )
    expected = np.array([ERROR.C10, ERROR.C11, ERROR.S11])
    # sampling error of an RMS from 20000 draws is ~0.5%
    np.testing.assert_allclose(mc, expected, rtol=0.03)
    # ocean model uncertainties are not propagated through the GRACE kernel
    GRACE = kde.propagate_degree_one(delta_full(delta), kernel)
    test = np.array([GRACE.C10, GRACE.C11, GRACE.S11])
    assert not np.allclose(test, expected, rtol=0.5, atol=0.0)


def delta_full(delta):
    # expand degree one uncertainties to LMAX
    Ylms = gravtk.harmonics(lmax=LMAX, mmax=LMAX)
    Ylms.clm = np.zeros((LMAX + 1, LMAX + 1))
    Ylms.slm = np.zeros((LMAX + 1, LMAX + 1))
    Ylms.clm[:2, :2] = delta.clm
    Ylms.slm[:2, :2] = delta.slm
    return Ylms
