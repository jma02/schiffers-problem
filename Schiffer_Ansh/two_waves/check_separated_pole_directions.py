"""Checks for directions-from-separated-poles.md. Requires mpmath."""
from fractions import Fraction as F
from mpmath import mp

mp.dps = 40


def check_rotation():
    # K(T,u) = 1 + (T-u)T and real o. Then W(v,s) = a(s)+v/s^2.
    o = 9
    target = 1
    theta = mp.pi / 12
    direction = mp.exp(1j * theta)
    # Include rates beyond the target on the same real ray.
    errs = []
    for zeta in (mp.mpc(3), mp.mpc(2, 1), mp.mpc(2, -1), mp.mpc(-2, 1)):
        arg = mp.arg((target - zeta) / direction) + theta
        phi = -(arg + theta) / 2
        rot = mp.exp(1j * phi)
        assert abs(phi) < 3 * mp.pi / 4
        assert mp.re((target - zeta) * rot) > 0
        assert mp.re(direction * rot) > 0
        for j in (0, 8):
            s = target + j * direction
            a = 1/s + o/s**2 + 2/s**3
            beta = s-zeta
            exact = a/beta + 1/(s*beta)**2
            # Polynomial kernel gives a rational continuation. Integrate
            # on the rotated ray, including where the real ray diverges.
            val = mp.quad(lambda v: rot * mp.exp(-beta*rot*v)
                          * (a+rot*v/s**2), [0, 1, 10, 50, 200, 600, mp.inf])
            errs.append(abs(val - exact))
    print("Maximum absolute contour error", mp.nstr(max(errs), 6))
    assert max(errs) < mp.mpf("1e-23")


def check_separated():
    # Four double poles in a chain of labels for a=1/2, P=10.
    a = F(1, 2)
    p = 10
    orders = {F(10): 2, F(1, 10): 2, F(160): 2, F(1, 160): 2}
    critical = set()
    for j in range(-10, 11):
        for l in (j, j-1):
            h = a**(2*j)*p
            v = a**(-2*l)/p
            assert h*v in (1, a**2)
            if orders.get(h, 0)+orders.get(v, 0) == 4:
                critical.add((j, l))
    assert critical == {(-2, -2), (0, 0)}
    # No further poles from this set for |index|>10.
    assert p * a**22 < min(orders) and p * a**(-22) > max(orders)
    assert a**22 / p < min(orders) and a**(-22) / p > max(orders)


def check_ends():
    a = F(2, 3)
    b = F(7, 4)
    c = F(3, 2)
    p = F(2, 5)
    for d in range(1, 16):
        for i in (0, 1):
            h = (b/c) * a**(2*d*i)
            for m in range(-12, 13):
                # Squared rates on the horizontal and vertical axes.
                x = -p * (c/b) * a**(2*d*m)
                y = -p * (b/c) * a**(2*d*(m+2*i))
                assert h**2 * x == y
                assert y / h**2 == x
            assert -p*h == -p*(b/c)*a**(2*d*i)
            assert -p/h == -p*(c/b)*a**(-2*d*i)
        assert ((b/c)*a**(2*d)) / (b/c) == a**(2*d)


if __name__ == "__main__":
    check_separated()
    check_ends()
    check_rotation()
    print("Separated edges and exact rate identities passed.")
