"""Numerical checks for a-thin-layer-with-one-opening.md.
Uses mpmath for Hankel functions. The proof uses no sampled inequalities.
"""

from math import log
import mpmath as mp


def parity(c, alpha):
    def g(m):
        a = abs(m)
        return (-2j/(mp.pi*c) * 1j**a * mp.exp(-1j*m*alpha)
                / mp.hankel1(a, c))

    for f in ({20: 1, -20: 1, 1: 1j}, {-20: 2j, -1: 1, 1: 3}):
        s = max(map(abs, f))
        # Trigonometric polynomial times g minus its conjugate.
        def coefficient(j):
            return sum(mp.conj(b)*g(j+t)-b*mp.conj(g(t-j))
                       for t, b in f.items())

        for m in (150, 151):
            exact = coefficient(m+s)/g(m)
            leading = mp.conj(f.get(-s, 0))-(-1)**m*f.get(s, 0)
            assert abs(exact-leading) < mp.mpf("1e-8")
        assert (abs(coefficient(150+s)/g(150)) +
                abs(coefficient(151+s)/g(151))) > 1


def iteration():
    for P in (1, 3, 8, 64, 200):
        m, delta = 13., 1.e-4
        steps = 700
        cost = sum(delta+(m*2.**j)**(-1/P) for j in range(steps))
        upper = steps*delta+m**(-1/P)/(1-2**(-1/P))
        assert cost <= upper*(1+1.e-12)
    for r in (1., 1.01, 1.9, 2.):
        values = []
        for j in (10, 50, 200):
            eps = 2.**(-j)
            width = eps**r
            values.append(eps*(1+abs(log(width))+eps/width))
        if r < 2:
            assert values[2] < values[1] < values[0]
        else:
            assert min(values) >= 1
        print("power", r, "scaled cost", *("%.5g" % x for x in values))


if __name__ == "__main__":
    mp.mp.dps = 50
    iteration()
    for c in (27, 40, 76):
        parity(c, mp.mpf("0.37"))
    print("Disk derivative parity checks passed.")
