"""Interval and geometry checks for crossing a periodic layer.

python-flint, with the certified box from check_center_value.py.
"""
from check_center_value import a, b, arb, H, slope
from cmath import exp
from itertools import product
from math import pi


def check_intervals():
    lam = a/b
    p = b*b/a

    def v(j):
        seed = H(j, a)
        return -(seed.conjugate()*H(j, p)).imag / abs(seed) / slope(j, a)

    r = {j: v(j) for j in [1, 20]}
    d = {j: slope(abs(j), b)/slope(abs(j), a)*lam**(-j)
         for j in [1, -1, 20, -20]}
    print("r", r, "d", d)
    assert all(r[j] > 0 for j in r)
    for i, j in product([1, -1], [20, -20]):
        ratio = (r[1]*(d[j]-lam) - r[20]*(d[i]-lam))/(d[j]-d[i])
        coeff = ratio*(d[j]-d[i])**2
        print("mixed", i, j, ratio, coeff)
        assert ratio > 0
        if j == 20:
            assert coeff > 60000
    cost = (r[1]+r[20])*abs((d[-1]-d[1])*(d[-20]-d[20]))
    assert cost < 150
    print("constant cross term factor at most", cost)


def orbit_check():
    count = 0
    for n in [2, 3, 4, 7, 31, 101]:
        theta = .03+pi/n
        for t in [-5., -1., -.01, 0., .01, 1., 5.]:
            z = exp(1j*theta)
            for j in range(-12, 13):
                alpha = (pi/2)*j/12
                w = exp((t+1j*alpha)/n+.03j)
                avg = sum(z/(z-w*exp(2j*pi*l/n)) for l in range(n))/n
                exact = 1/(1+exp(t+1j*alpha))
                assert abs(exact-avg) < 1e-11
                assert -1e-11 <= avg.real <= 1+1e-11
                assert abs(avg) < 1+1e-11
                count += 1
    print(count, "angular orbit sums checked")


def coordinates():
    A, B = (1+2j, -3+1j), (2-1j, 4+3j)
    for lam, u, v, t in product([.6, .76], [2., 1j, -2+1j],
                                [.2, .5j, 1.-1j], [0., .1, 8.]):
        dI = lam**2 + t*(u+lam*v)
        dv = -lam**2 - t*lam*v
        for a0, b0 in zip(A, B):
            rhs = a0*dI+(a0-b0/lam)*dv
            assert abs(rhs - lam*b0 - t*(a0*u+b0*v)) < 1e-12
    print("Switch derivative signs checked")


if __name__ == "__main__":
    check_intervals()
    orbit_check()
    coordinates()
