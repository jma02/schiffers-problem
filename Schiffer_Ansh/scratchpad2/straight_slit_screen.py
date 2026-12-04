"""Exploratory resolvent inertia for an antipodal straight slit in a unit disk."""
import numpy as np
from flint import arb, ctx
from numpy.polynomial.legendre import leggauss


def screen(rmax, k=7.536, n_quad=48, n_angular=35):
    r0 = 0.015
    nodes, weights = leggauss(n_quad)
    r = r0 + (rmax-r0)*(1+nodes)/2
    weights *= (rmax-r0)/2
    roots = np.sqrt(weights)
    k_arb = arb(str(k))
    mats = [np.zeros((n_quad, n_quad)) for _ in range(2)]
    for n in range(n_angular+1):
        j = [((k_arb*float(z)).bessel_j(n)) for z in r]
        y = [((k_arb*float(z)).bessel_y(n)) for z in r]
        ratio = k_arb.bessel_y(n)/k_arb.bessel_j(n)
        rshape = [ratio*jj-yy for jj, yy in zip(j, y)]
        coef = (1 if n==0 else 2)*np.pi/2
        a = np.triu(np.outer([float(v) for v in j],
                              [float(z) for z in rshape]))
        a = a + a.T - np.diag(np.diag(a))
        mats[n%2] += coef * a * np.outer(roots, roots)
    for parity, mat in enumerate(mats):
        eig, vec = np.linalg.eigh(mat)
        print('radius', rmax, 'parity', parity,
              'lowest', np.round(eig[:3], 6))


if __name__ == '__main__':
    ctx.prec=128
    for reach in [.40, .50, .60, .68, .75, .85, .95]:
        screen(reach)
