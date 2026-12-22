"""Tests of the field-response kernels (efshear.kernels)."""

from math import fsum, isclose, tanh

import pytest

from efshear.kernels import H, KB, controls, corr, pair_integral, polar_change, term

PAIRS = [(1, 1, .04, .04), (1, 1.06, .04, .07), (1, 1, 1, 1), (1, 1.4, 1.5, .3), (1, 1, 2, 2)]


@pytest.mark.parametrize("args", PAIRS)
def test_pair_integral_quadrature(args):
    w, v, G, L = args
    n = 60000
    step = 500/n
    approx = step/3 * fsum((1 if k in (0, n) else 4 if k % 2 else 2) *
                           corr(k*step, w, G)*corr(k*step, v, L) for k in range(n+1))
    assert isclose(approx, pair_integral(*args), rel_tol=1e-8)


@pytest.mark.parametrize("args", [a for a in PAIRS if a[0] == a[1] and a[2] == a[3]])
def test_equal_mode_identity(args):
    w, _, G, _ = args
    assert isclose(2*pair_integral(*args), 1/(2*G)+2*G/(w*w))


def _slope(a, b, c):
    x = H*5e12/(KB*300)
    r = 4*(.2/5)**2
    return 2*c + ((2-x/tanh(x/2))/2-2-r/(1+r))*a + (r-1)/(r+1)*b


@pytest.mark.parametrize("abc", [(.04, .2, 0), (.04, .2, .2), (-.02, -.03, 0)])
def test_analytic_slope(abc):
    dz = 1e-5
    numeric = (polar_change(dz, *abc)-polar_change(-dz, *abc))/(2*dz)
    assert abs(_slope(*abc)-numeric) < 1e-9


@pytest.mark.parametrize("stress", [True, False])
@pytest.mark.parametrize("K", [0, 25, -25])
def test_additive_decomposition(stress, K):
    y, contributions = controls((5, .2, K), (5.1, .24, 30), 300, stress)
    assert abs(fsum(contributions)-(y[7]-y[0])) <= 1e-12*max(y)
    assert y[0] == term(5, .2, K, 300, stress)
    assert y[7] == term(5.1, .24, 30, 300, stress)


@pytest.mark.parametrize("c, slope, ratio", [(0, -0.27982, 0.77072), (.2, 0.12018, 1.10984)])
def test_counterexample(c, slope, ratio):
    """Theory section 4: same frequency and width, opposite sign of the field response."""
    assert round(_slope(.04, .2, c), 5) == slope
    assert round(polar_change(1, .04, .2, c), 5) == ratio
