"""Checks for reversal of decaying inputs. The rank examples are algebraic
models, not claimed obstacle pairs.
"""
from cmath import exp
from math import pi, sin


def layer_test():
    # At k=1 the unit sphere-layer density on radius a gives
    # a exp(i max(a,r)) sin(min(a,r))/r. Use an annulus of width pi.
    def layer(a, r):
        return a*exp(1j*max(a, r))*sin(min(a, r))/r

    error = 0.0
    for a in (0.3, 0.74, 1.1, 1.7, 2.9, 4.1, 5.0):
        b = a+pi
        # Real shell field sin(r-a)/r with outer conormal -1/b and
        # outgoing scattering density -1/a on the inner boundary.
        rho = -1/a
        for j in range(1, 160):
            r = b*j/80
            w = rho*layer(a, r)
            q = w.conjugate()-w
            desired = 2j*sin(a)*sin(r)/r
            error = max(error, abs(q-desired))
            if r < b:
                L = -layer(b, r)/b
                error = max(error, abs(L-L.conjugate()-q))
            if r > a:
                p = exp(1j*a)*sin(r)/r
                total = p+w
                new_incident = p.conjugate()+q
                error = max(error, abs(new_incident+w-total.conjugate()))
        flux = 4*pi*a*a*rho**2*layer(a, a).imag
        error = max(error, abs(flux-4*pi*sin(a)**2))
    assert error < 1e-12
    print("Spherical layer, reversal and flux, maximum error", error)


def rank(columns):
    # These columns have Gaussian integer entries and unit pivots.
    if not columns:
        return 0
    a = [list(row) for row in zip(*columns)]
    i = 0
    for j in range(len(columns)):
        k = next((l for l in range(i, len(a)) if a[l][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        pivot = a[i][j]
        assert pivot in (1, -1, 1j, -1j)
        for l in range(i+1, len(a)):
            c = a[l][j]/pivot
            a[l] = [x-c*y for x, y in zip(a[l], a[i])]
        i += 1
    return i


def rank_test():
    e = [[int(i == j) for i in range(8)] for j in range(8)]
    zero = [0]*8
    for Q, expected in [(e[4:], (0, 0)), (e[2:6], (2, 2)),
                        (e[2:4]+[zero, zero], (2, 0)),
                        (e[1:5], (3, 3)), (e[3:7], (1, 1))]:
        P = [[x+1j*y for x, y in zip(a, b)] for a, b in zip(e[:4], Q)]
        s = rank(P)+rank(Q)-rank(P+Q)
        # For these coordinate examples the preimage has a coordinate basis.
        preimage = [j for j in range(4) if rank(Q+[P[j]]) == rank(Q)]
        assert len(preimage) == s
        t = rank([Q[j] for j in preimage])
        assert (s, t) == expected
    print("Five pairs of interior ranks checked, including (2,0) and (2,2)")


if __name__ == "__main__":
    layer_test()
    rank_test()
