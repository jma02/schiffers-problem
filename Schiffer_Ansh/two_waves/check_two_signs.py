"""Checks for One more eigenvalue from the positive and negative parts.

Uses mpmath for the radial roots and high-precision translation tests.
These finite checks do not prove the compactness or Borsuk-Ulam steps.
"""
import mpmath as mp

mp.mp.dps = 70


def sign_projection():
    # Two disjoint values at each position with the same weighted barycenter.
    # Separate normalizations are important when one side is much larger.
    x = list(range(-4, 5))
    phi = [[mp.mpf(1) for t in x], [mp.mpf(t) for t in x],
           [mp.mpf(t*t) for t in x], [mp.mpf(t**3) for t in x]]
    for scale in [mp.mpf('1e-30'), mp.mpf(1), mp.mpf('1e30')]:
        # Second moments are both 4, with different supports.
        u = [mp.mpf(1) if abs(t) == 2 else
             -scale*(3 if t == 0 else 0.5 if abs(t) == 4 else 0) for t in x]
        f, g = ([max(mp.mpf(0), s*a) for a in u] for s in [1, -1])
        f, g = [mp.matrix(a)/mp.norm(a) for a in (f, g)]
        assert mp.fdot(f, g) == 0
        h = f - g*(mp.fdot(f, phi[0])/mp.fdot(g, phi[0]))
        assert mp.norm(h) > 1
        for eigenvector in phi:
            assert abs(mp.fdot(h, eigenvector)) < mp.mpf('1e-60')
    print("Two separately normalized signs cancel four test projections")


def translate(tau, t):
    a = mp.cos(tau*t)
    b = mp.sin(tau*t)/tau if tau else t
    return mp.matrix([[a, b], [-tau**2*b, a]])


def translations():
    checked = 0
    for tau in map(mp.mpf, ['0','1e-25','1e-9','0.1','0.7','1']):
        for t in map(mp.mpf, ['-30','-1','0','1','100','1e20']):
            T = translate(tau, t)
            assert mp.norm(translate(tau, -t)*T - mp.eye(2)) < mp.mpf('1e-60')
            assert mp.norm(T) <= 2+abs(t)
            for v in [mp.matrix([1, 0]), mp.matrix([0, 1]),
                      mp.matrix([1+2j, -1j]), mp.matrix([t, -1])]:
                assert mp.norm(T*v)*(2+abs(t)) >= mp.norm(v)
                # The two directions are in the first two coordinates.
                # Moving along the third leaves both the local wave and its derivative fixed.
                for z in [-13, 0, mp.mpf('1e20')]:
                    y = mp.matrix([7, t, z])
                    val = mp.exp(1j*mp.sqrt(1-tau**2)*y[0])*translate(tau, y[1])*v
                    assert mp.norm(val-mp.exp(1j*mp.sqrt(1-tau**2)*7)*(T*v)) < mp.mpf('1e-41')
                    checked += 1
    tau = mp.mpf('1e-20')
    T = translate(tau, mp.pi/(2*tau))
    assert mp.almosteq(mp.norm(T*mp.matrix([1, 0])), tau)
    print(checked, "translations passed, including almost complete remote cancellation")


def ball():
    roots = [mp.besseljzero(mp.mpf(l)+mp.mpf('0.5'), 1) for l in range(3)]
    assert mp.almosteq(roots[0], mp.pi)
    assert mp.mpf('4.49340') < roots[1] < mp.mpf('4.49341')
    assert mp.mpf('5.76345') < roots[2] < mp.mpf('5.76346')
    assert roots[2] < mp.besseljzero(mp.mpf('0.5'), 2)
    print("First three angular thresholds:", *[mp.nstr(v, 15) for v in roots])


if __name__ == "__main__":
    sign_projection()
    translations()
    ball()
