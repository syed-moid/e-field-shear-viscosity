"""Mode kernels for the field response of the Akhiezer shear viscosity.

Units: cyclic frequencies ``f`` and half widths ``half`` in THz, ``K`` = derivative of the ordinary cyclic frequency
squared per unit engineering shear h = 2s in THz^2, temperature in K. The angular HWHM is Gamma = 2 pi 1e12 half.

``term`` evaluates one mode of eta_a = (1/V_c) sum_m w_q W_m gamma_ma^2 tau_m without the q weight and inverse volume,
with gamma = -K/(2 f^2) and either the occupation time tau = 1/(2 Gamma) or the stress-correlator time
tau_sigma = 1/(2 Gamma) + 2 Gamma/omega^2. ``pair_integral`` is the exact integral of two normalised classical
coordinate correlations (angular units), used for the split-pair test; ``corr`` is the normalised correlation of one
damped oscillator. ``controls`` gives the eight combinations of zero-field and biased (f, half, K) and the
order-averaged additive attribution of the change. ``evaluate_matched`` sums pre-matched mode tables.

Ported from the author's working script ``field_shear_checks.py`` (21 December 2026); formulae and constants
unchanged.
"""

import csv
from itertools import permutations
from math import cos, exp, expm1, fsum, isclose, isfinite, pi, sin, sqrt

__all__ = [
    "KB",
    "H",
    "weight",
    "term",
    "pair_integral",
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
