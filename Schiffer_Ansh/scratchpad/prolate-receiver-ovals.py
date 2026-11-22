"""Single-incidence receiver experiment. Run with Python and NumPy.

The aperture coordinate is transverse direction cosine divided by a. Build
the principal even angular PSWF by a Legendre Galerkin solve and compare
the exact plane-wave sum on two eccentric sound-soft walls at k=16.
"""
import importlib.util
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss, legval

HERE = Path(__file__).resolve().parent


def module(name, filename):
    spec = importlib.util.spec_from_file_location(name, HERE / filename)
    item = importlib.util.module_from_spec(spec)
    sys.modules[name] = item
    spec.loader.exec_module(item)
    return item


ovals = module("receiver_ovals", "gaussian-beam-nested-ovals.py")


def principal(c, degree=28):
    n = np.arange(0, degree + 1, 2)
    beta = lambda j: j / np.sqrt(np.maximum(1, 4*j*j-1))
    diag = n*(n+1) + c*c*(beta(n)**2 + beta(n+1)**2)
    off = c*c*beta(n[:-1]+1)*beta(n[:-1]+2)
    mat = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    vals, vecs = np.linalg.eigh(mat)
    coeff = vecs[:, 0] * np.sign(vecs[0, 0])
    leg = np.zeros(degree+1)
    leg[n] = coeff * np.sqrt(n+.5)
    return vals[0], coeff, leg


def receivers(a, c, count=96):
    t, quad = leggauss(count)
    _, _, leg = principal(c)
    density = legval(t, leg)
    weights = quad*density
    assert min(weights) > 0
    sinc = (c/np.pi)*np.sinc(c*(t[:, None]-t[None, :])/np.pi)
    concentration = weights @ sinc @ weights / (quad @ density**2)
    return np.sqrt(1-(a*t)**2)+1j*a*t, weights/weights.sum(), concentration


def main():
    outer, inner = ovals.geometry(16)
    focus = outer.f(np.exp(2.12j))
    walls = [ovals.Wall(v, 256) for v in (outer, inner)]
    constant = 2*(2*np.pi*.84/.49)*np.sqrt(.25+4*16**2*.8**2)
    print(" a     c     halfwidth   waist energy    |outer|   coherence   |inner|   inner ceiling")
    rows = []
    for a in (.32, .42, .52, .62, .70, .78, .86):
        for c in (2., 3., 4., 5., 6., 7., 8., 10.):
            omega, weights, concentration = receivers(a, c)
            reading, total, _, _, _ = walls[0].statistics(focus, omega, weights, inner.center)
            inner_reading, _, _, _, peak = walls[1].statistics(focus, omega, weights, inner.center)
            ceiling = constant*peak
            row = (a, c, c/(16*a), concentration, abs(reading), abs(reading)/total, abs(inner_reading), ceiling)
            rows.append(row)
    for a in sorted(set(row[0] for row in rows)):
        row = max((row for row in rows if row[0] == a), key=lambda x: x[4]-x[-1])
        print(" ".join(f"{v:11.6g}" for v in row))
    print("Best gap for c<=6 and a<=.7")
    print(max((r for r in rows if r[0] <= .70 and r[1] <= 6), key=lambda r: r[4]-r[-1]))

    print("Steered receivers at the same wall focus")
    for a, c, theta in ((.48,12,0),(.48,12,.1),(.48,12,.2),(.70,2,0)):
        omega, weights, lam = receivers(a, c)
        omega *= np.exp(1j*theta)
        out, tv, _, _, _ = walls[0].statistics(focus, omega, weights, inner.center)
        inside, _, _, _, peak = walls[1].statistics(focus, omega, weights, inner.center)
        print(f"a={a:.2f} c={c} angle={theta:.1f} concentration={lam:.12f} "
              f"outer={abs(out):.9f} coherence={abs(out)/tv:.8f} "
              f"inner={abs(inside):.9f} sampled_ceiling={constant*peak:.9f}")


if __name__ == "__main__":
    main()
