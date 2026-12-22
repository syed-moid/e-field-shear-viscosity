"""Mode kernels for the field response of the Akhiezer shear viscosity.

Units: cyclic frequencies ``f`` and half widths ``half`` in THz, ``K`` = derivative of the ordinary cyclic frequency
squared per unit engineering shear h = 2s in THz^2, temperature in K. The angular HWHM is Gamma = 2 pi 1e12 half.

``term`` evaluates one mode of eta_a = (1/V_c) sum_m w_q W_m gamma_ma^2 tau_m without the q weight and inverse volume,
with gamma = -K/(2 f^2) and either the occupation time tau = 1/(2 Gamma) or the stress-correlator time
tau_sigma = 1/(2 Gamma) + 2 Gamma/omega^2. ``pair_integral`` is the exact integral of two normalised classical
coordinate correlations (angular units), used for the split-pair test; ``corr`` is the normalised correlation of one
damped oscillator. ``controls`` gives the eight combinations of zero-field and biased (f, half, K) and the
order-averaged additive attribution of the change. ``evaluate_matched`` sums pre-matched mode tables.

``pair_quantum`` is the quantum Gaussian pair integral (angular units, SI): for two independent mass-normalised
oscillators with Ohmic friction rates g_i = 2 Gamma_i and susceptibilities chi_i(nu) = 1/(omega_i^2 - nu^2 - i g_i nu),
a force -k Q_1 Q_2 has, by the fluctuation-dissipation theorem with unsymmetrised spectra and Wick factorisation, the
Green-Kubo coefficient eta_12 = (k^2 k_B T / V) J with

    J = (2/pi) int_0^inf dnu chi_1''(nu) chi_2''(nu) / nu^2 [x/(2 sinh(x/2))]^2,   x = hbar nu/(k_B T),

the thermal weight inside the integral. The classical limit (hbar -> 0) is pair_integral/(omega_1^2 omega_2^2).
``pair_two_sided`` evaluates the same J from the two-sided product S_1(nu) S_2(-nu) of the unsymmetrised spectra
(an independent route, used in tests), and ``diag_quantum`` the Gaussian coefficient of one mode with a diagonal
derivative (force -(L/2) Q^2, Wick: <dQ^2(t) dQ^2(0)> = 2 C(t)^2).

Ported from the author's working script ``field_shear_checks.py`` (21 December 2026); formulae and constants
unchanged.
"""

import csv
from itertools import permutations
from math import cos, exp, expm1, fsum, isclose, isfinite, pi, sin, sqrt

import numpy as np
from scipy.constants import Boltzmann as _KB_SI
from scipy.constants import hbar as _HBAR
from scipy.integrate import quad

__all__ = [
    "KB",
    "H",
    "weight",
    "term",
    "pair_integral",
    "pair_quantum",
    "pair_two_sided",
    "diag_quantum",
    "corr",
    "polar_change",
    "controls",
    "evaluate_matched",
]

KB, H = 1.380649e-23, 6.62607015e-34


def weight(f, T):
    """Thermal energy weight W = (hbar omega)^2 n(n+1)/(k_B T) in J per mode. f is cyclic THz."""
    x = H * 1e12 * f / (KB * T)
    return KB * T * (x / (-expm1(-x)))**2 * exp(-x)


def term(f, half, K, T, stress=True):
    """Mode numerator in J s, without q weight or inverse volume.

    f: cyclic frequency (THz); half: cyclic HWHM (THz); K: d(f^2)/dh (THz^2); T: temperature (K).
    stress=True uses the stress-correlator time, stress=False the occupation time.
    """
    gamma = -K / (2*f*f)
    tau = 1/(4*pi*half*1e12)
    return weight(f, T)*gamma**2*tau*(1+4*(half/f)**2 if stress else 1)


def pair_integral(w, v, G, L):
    """Exact integral of two normalized coordinate correlations, angular units.

    w, v: angular frequencies; G, L: angular half widths of the two oscillators.
    """
    a,b,g,h = w*w,v*v,2*G,2*L
    return (g*h*(g+h)+a*g+b*h)/((a-b)**2+(g+h)*(g*b+h*a))


def _thermal(nu, T, classical):
    """[x/(2 sinh(x/2))]^2 with x = hbar nu/(k_B T); 1 in the classical limit."""
    if classical:
        return np.ones_like(nu)
    x = _HBAR * np.abs(nu) / (_KB_SI * T)
    with np.errstate(over="ignore", invalid="ignore"):
        r = np.where(x < 1e-6, 1.0 - x * x / 24.0, x / (2.0 * np.sinh(np.minimum(x, 1400.0) / 2.0)))
    return np.where(x > 1400.0, 0.0, r) ** 2


def pair_quantum(w1, w2, g1, g2, T, classical=False, order=16):
    """Quantum Gaussian pair integral J = (2/pi) int_0^inf chi1'' chi2''/nu^2 [x/(2 sinh(x/2))]^2 dnu, in s^5.

    w1, w2: angular frequencies (rad/s); g1, g2: friction rates g = 2 Gamma (1/s, Gamma the angular HWHM);
    T: temperature (K). Arrays broadcast. eta_12 = k^2 k_B T J / V for a pair counted once. ``classical=True`` drops
    the thermal factor (equals pair_integral(w1, w2, g1/2, g2/2)/(w1^2 w2^2)).

    Composite Gauss-Legendre of ``order`` nodes on intervals that refine geometrically (ratio 2) towards both
    resonances, from a quarter half width up to four times the larger frequency, plus the tail nu > top mapped by
    nu = top/t (the integrand falls as nu^-8 there).
    """
    w1, w2, g1, g2 = np.broadcast_arrays(*(np.atleast_1d(np.asarray(a, float)) for a in (w1, w2, g1, g2)))
    shape = w1.shape
    w1, w2, g1, g2 = (a.ravel() for a in (w1, w2, g1, g2))
    if np.any(w1 <= 0) or np.any(w2 <= 0) or np.any(g1 <= 0) or np.any(g2 <= 0) or not T > 0:
        raise ValueError("Need positive frequencies, friction rates and temperature")
    h1, h2 = g1 / 2, g2 / 2
    levels = int(np.ceil(np.log2(4 * max(w1.max(), w2.max()) / min(h1.min(), h2.min())))) + 1
    steps = 2.0 ** np.arange(-2, levels + 1)
    offsets = np.concatenate([[0.0], steps, -steps])
    pts = np.concatenate([w1[:, None] + h1[:, None] * offsets, w2[:, None] + h2[:, None] * offsets,
                          np.zeros((len(w1), 1))], axis=1)
    pts = np.sort(np.clip(pts, 0.0, None), axis=1)
    x, wt = np.polynomial.legendre.leggauss(order)

    def integrand(nu):
        a, b = w1[:, None, None], w2[:, None, None]
        c, d = g1[:, None, None], g2[:, None, None]
        D1 = (a * a - nu * nu) ** 2 + (c * nu) ** 2
        D2 = (b * b - nu * nu) ** 2 + (d * nu) ** 2
        return c * d / (D1 * D2) * _thermal(nu, T, classical)

    lo, hi = pts[:, :-1, None], pts[:, 1:, None]
    nu = 0.5 * (hi - lo) * (x + 1.0) + lo
    body = np.sum(0.5 * (hi - lo)[..., 0] * np.sum(wt * integrand(nu), axis=-1), axis=1)
    top = pts[:, -1][:, None, None]
    t = 0.5 * (x + 1.0)
    tail = np.sum(0.5 * wt * (integrand(top / t) * top / t**2)[:, 0, :], axis=-1)
    return (2.0 / np.pi * (body + tail)).reshape(shape)


def pair_two_sided(w1, w2, g1, g2, T, classical=False):
    """The same J from the two-sided product of unsymmetrised spectra (scalar inputs; scipy quad; for tests):

    J = 1/(2 (k_B T)^2) (1/2 pi) int_{-inf}^{inf} S_1(nu) S_2(-nu) dnu,  S_i(nu) = 2 hbar chi_i''(nu)/(1 - exp(-x)),

    with the classical spectra S_i = 2 k_B T chi_i''/nu when ``classical``. Returns (J, max |odd part| / max |even|)
    of the two-sided integrand sampled on a grid (evenness check before folding)."""
    kt = _KB_SI * T

    def chi2(nu, w, g):
        return g * nu / ((w * w - nu * nu) ** 2 + (g * nu) ** 2)

    def spec(nu, w, g):
        if classical:
            return 2 * kt * g / ((w * w - nu * nu) ** 2 + (g * nu) ** 2)
        x = _HBAR * nu / kt
        if abs(x) < 1e-12:
            return 2 * kt * g / w**4
        with np.errstate(over="ignore"):
            return 2 * _HBAR * chi2(nu, w, g) / -np.expm1(-x)

    def f(nu):
        return spec(nu, w1, g1) * spec(-nu, w2, g2)

    top = 60 * max(w1, w2)
    pts = sorted({w1, w2})
    val = 0.0
    for a, b in ((-top, -pts[-1]), (-pts[-1], -pts[0]), (-pts[0], 0.0), (0.0, pts[0]), (pts[0], pts[-1]),
                 (pts[-1], top)):
        if b > a:
            val += quad(f, a, b, epsabs=0, epsrel=1e-13, limit=500)[0]
    grid = np.linspace(0.01, 3, 61) * max(w1, w2)
    even = np.array([f(n) for n in grid]); odd = np.array([f(-n) for n in grid])
    asym = float(np.max(np.abs(even - odd)) / np.max(np.abs(even)))
    return val / (2 * np.pi) / (2 * kt * kt), asym


def diag_quantum(w, g, T, classical=False):
    """Gaussian coefficient of one mode with diagonal derivative L, per L^2 k_B T / V: force -(L/2) Q^2 and Wick
    <dQ^2(t) dQ^2(0)> = 2 C(t)^2 give eta = L^2 k_B T J_diag / V with J_diag = J(w, w, g, g)/2, evaluated here by
    the two-sided route. Two modes with L = +k and -k therefore equal one pair with identical spectra."""
    return 0.5 * pair_two_sided(w, w, g, g, T, classical)[0]


def corr(t,w,G):
    """Normalised coordinate correlation f(t) of a damped oscillator, angular frequency w and half width G."""
    if w == G:
        return exp(-G*t)*(1+G*t)
    if w > G:
        u = sqrt(w*w-G*G)
        return exp(-G*t)*(cos(u*t)+G/u*sin(u*t))
    u = sqrt(G*G-w*w)
    return ((1+G/u)*exp((-G+u)*t)+(1-G/u)*exp((-G-u)*t))/2


def polar_change(z, a, b, c):
    """Dimensionless illustration. z is squared reduced field.
    f^2/f0^2=1+a*z, half/half0=1+b*z, K/K0=1+c*z."""
    return term(5*sqrt(1+a*z),.2*(1+b*z),25*(1+c*z),300)/term(5,.2,25,300)


def controls(base, field, T, stress):
    """Eight states of (f,half,K) and order-averaged differences in J s."""
    def value(mask):
        return term(*(field[i] if mask & (1<<i) else base[i] for i in range(3)),T,stress)
    y = [value(i) for i in range(8)]
    contributions = [0.0]*3
    for order in permutations(range(3)):
        k = 0
        for i in order:
            contributions[i] += (y[k | (1<<i)]-y[k])/6
            k |= 1<<i
    assert abs(fsum(contributions)-(y[7]-y[0])) <= 1e-12*max(y)
    return y,contributions


def evaluate_matched(path):
    """Evaluate a pre-matched mode table and print both kernel prescriptions.

    One temperature, one fixed-volume shear channel, one row per matched (q,s) at each bias. Use the same full q grid
    and normalized q weights at every bias. Columns: field_kV_cm,T_K,V_A3,q_id,branch,wq,f_THz,hwhm_THz,K_THz2.
    K_THz2 = derivative of ordinary frequency squared per engineering shear. Omit the three rigid translations.
    Split or ambiguous multiplets must be checked separately before use. No automatic branch matching or field
    fitting.
    """
    groups,meta,weights = {},set(),{}
    with open(path,newline='',encoding='utf-8-sig') as src:
        for row in csv.DictReader(src):
            E,T,V,p,f,G,K = (float(row[k]) for k in
                ('field_kV_cm','T_K','V_A3','wq','f_THz','hwhm_THz','K_THz2'))
            if not all(map(isfinite,(E,T,V,p,f,G,K))) or min(T,V,p,f,G)<=0:
                raise ValueError('Invalid field, mode, weight, width, volume or temperature')
            q,s = row['q_id'].strip(),row['branch'].strip()
            modes = groups.setdefault(E,{})
            if not q or not s or (q,s) in modes or weights.setdefault(q,p)!=p:
                raise ValueError('Missing or duplicate mode label or changed q weight')
            modes[q,s] = (f,G,K)
            meta.add((T,V))
    if len(meta)!=1 or 0 not in groups or len(groups)<2 or not isclose(fsum(weights.values()),1):
        raise ValueError('Require a single T,V, normalized grid, zero and biased states')
    T,V = meta.pop()
    base = groups[0]
    if any(m.keys()!=base.keys() for m in groups.values()):
        raise ValueError('Unmatched mode sets')
    print('Angular HWHM / angular frequency max',max(G/f for m in groups.values() for f,G,K in m.values()))
    print('Conditional on complete, symmetry-checked and matched modes. All eta values in Pa s.')
    for stress in (False,True):
        print('stress-correlator kernel' if stress else 'Occupation RTA')
        print('E  eta0  etaE  R  R_frozen_K  R_width_only  delta_f  delta_width  delta_K')
        for E,modes in sorted(groups.items()):
            cols = [[] for _ in range(7)]
            for k,b in base.items():
                y,d = controls(b,modes[k],T,stress)
                for col,v in zip(cols,[y[0],y[7],y[3],y[2],*d]):
                    col.append(v*weights[k[0]]/(V*1e-30))
            ref,eta,frozen,width,*diff = map(fsum,cols)
            if not ref>0:
                raise ValueError('Zero reference viscosity')
            print(E,*('%.10g'%x for x in (ref,eta,eta/ref,frozen/ref,width/ref,*diff)))
