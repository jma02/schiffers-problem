"""Independent checks. Requires mpmath and SymPy."""
import mpmath as mp
import sympy as sp


def hankels(x, n):
    vals = [mp.hankel1(0, x), mp.hankel1(1, x)]
    for j in range(1, n):
        vals.append(2*j*vals[-1]/x - vals[-2])
    return vals


def disk_signal(a, t, n):
    # k=1, d=1, z0=2, T=-it, w=a^2/T, reached through the first quadrant.
    # Sum the outgoing Fourier-Hankel modes for the scattered field.
    w = 1j*a*a/t
    radius = mp.sqrt(2*w)
    eta = 2/radius
    wall = hankels(a, n)
    obs = hankels(radius, n)
    result = mp.mpc(0)
    for m in range(n+1):
        angular = (eta**m+eta**(-m)) if m else 1
        result -= mp.j**m*mp.besselj(m, a)*obs[m]*angular/wall[m]
    return t*(-mp.exp(-t/2)*result-1)


def check_disk():
    mp.mp.dps = 50
    for a in (mp.mpf("0.7"), mp.mpf("1.25")):
        # 2 beta a^2/T = -a^2/t. The predicted limit is -a^2.
        previous = mp.inf
        for t in (60, 120, 240, 480):
            value = disk_signal(a, t, t+90)
            more = disk_signal(a, t, t+140)
            assert abs(more-value) < mp.mpf("1e-21")
            err = abs(more+a*a)
            assert err < previous
            previous = err
            print("radius", a, "t", t, "coefficient", mp.nstr(more, 9))
        assert previous < mp.mpf("0.04")*a*a


def check_schwarzian():
    # Local coordinates X(T)=p+r/T, Y(T)=q+s/(T-u).
    x, r, s, p, q, u, c, d = sp.symbols("x r s p q u c d", nonzero=True)
    f = q + s*x/(r+(c-u)*x+d*x**2)
    f1, f2, f3 = [sp.diff(f, x, i).subs(x, 0) for i in (1, 2, 3)]
    schwarz = f3/f1 - sp.Rational(3, 2)*(f2/f1)**2
    assert sp.simplify(schwarz+6*d/r) == 0
    print("Schwarzian at the mark: -6 D/r")


if __name__ == "__main__":
    check_schwarzian()
    check_disk()
