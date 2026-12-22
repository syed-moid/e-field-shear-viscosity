"""Numerical checks of the field-response kernels, or evaluation of a matched mode table.

Without arguments: verify the stress-pair integral by quadrature, the equal-mode identity, the analytic weak-field
slope by numerical differentiation and the additive attribution of a change, and print the illustration slopes.
With --matched PATH: evaluate a pre-matched mode table (columns in efshear.kernels.evaluate_matched).
"""

import argparse
from math import fsum, isclose, tanh

from efshear.kernels import H, KB, controls, corr, evaluate_matched, pair_integral, polar_change


def check():
    for args in [(1,1,.04,.04),(1,1.06,.04,.07),(1,1,1,1),
                 (1,1.4,1.5,.3),(1,1,2,2)]:
        w,v,G,L = args
        n = 60000
        step = 500/n
        approx = step/3 * fsum((1 if k in (0,n) else 4 if k%2 else 2)*
                     corr(k*step,w,G)*corr(k*step,v,L) for k in range(n+1))
        exact = pair_integral(*args)
        assert isclose(approx,exact,rel_tol=1e-8), (args,approx,exact)
        if w==v and G==L:
            assert isclose(2*exact,1/(2*G)+2*G/(w*w))
    for a,b,c in [(.04,.2,0),(.04,.2,.2),(-.02,-.03,0)]:
        x = H*5e12/(KB*300)
        r = 4*(.2/5)**2
        deriv = 2*c + ((2-x/tanh(x/2))/2-2-r/(1+r))*a + (r-1)/(r+1)*b
        dz = 1e-5
        numeric = (polar_change(dz,a,b,c)-polar_change(-dz,a,b,c))/(2*dz)
        assert abs(deriv-numeric)<1e-9
        print('Illustration (a,b,c)',(a,b,c),'slope %.7f, R(1) %.7f'%(deriv,polar_change(1,a,b,c)))
    for stress in [True,False]:
        for K in (0,25,-25):
            controls((5,.2,K),(5.1,.24,30),300,stress)
    print('Pair integral, slope and attribution checks passed.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matched')
    options=parser.parse_args()
    if options.matched:
        evaluate_matched(options.matched)
    else:
        check()
