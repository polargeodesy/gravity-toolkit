"""Tests for satellite laser ranging replacement coefficients."""

import numpy as np
import pytest

import gravity_toolkit as gravtk


@pytest.mark.parametrize('replacement', [False, True])
def test_c20_monthly_solutions(tmp_path, replacement):
    """Select the single solution or the flagged one for overlapping months."""
    path = tmp_path / 'TN-07_C20_SLR.txt'
    lines = ['PRODUCT: C20']
    if replacement:
        lines.append('52365.0 2002.25 -4.80e-4 0.0 9.0')
    lines.append(
        '52366.0 2002.25 -4.84e-4 0.0 1.5' + (' *' if replacement else '')
    )
    lines.append('52395.0 2002.33 -4.85e-4 0.0 2.0')
    path.write_text('\n'.join(lines))

    result = gravtk.SLR.C20(path)

    np.testing.assert_array_equal(result['month'], [4, 5])
    np.testing.assert_allclose(result['time'], 2002 + np.array([91, 120]) / 365)
    np.testing.assert_allclose(result['data'], [-4.84e-4, -4.85e-4])
    np.testing.assert_allclose(result['error'], [1.5e-10, 2.0e-10])
