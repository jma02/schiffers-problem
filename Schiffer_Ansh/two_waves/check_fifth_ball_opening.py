"""Finite checks for one opening at the fifth ball level. Requires mpmath."""
import itertools
import mpmath as mp

mp.mp.dps = 60


def ball():
    for n in range(3, 11):
        low = mp.mpf(n)/2-1
        orders = [mp.besseljzero(low+j, 1) for j in range(3)]
        radial2 = mp.besseljzero(low, 2)
        assert orders[0] < orders[1] < radial2 and orders[1] < orders[2]
        fifth = orders[2] if n == 3 else orders[1]
        if n == 3:
            assert mp.mpf('5.7634591968') < fifth < mp.mpf('5.7634591969')
            assert fifth < radial2
        spectrum = [orders[0]] + n*[orders[1]] + [radial2] + 4*[orders[2]]
        assert sorted(spectrum)[4] == fifth
    counts = set()
    for eig in itertools.product(range(-4, 5), repeat=3):
        if sum(eig) or not any(eig):
            continue
        signs = [sum(s*t > 0 for t in eig) for s in (-1, 1)]
        assert sorted(signs) in ([1, 1], [1, 2])
        counts.add(sum(2 if v == 1 else 1 for v in signs))
    assert counts == {3, 4}
    print("Ball levels in dimensions 3-10 and traceless signatures passed")


def waves():
    k = mp.besseljzero(mp.mpf('2.5'), 1)
    for tau in map(mp.mpf, ['1e-30', '0.007', '0.681', '0.999999999', '1']):
        c = mp.sqrt(1-tau*tau)
        for s, t in itertools.product([-2, 0, 3], repeat=2):
            left = mp.exp(1j*k*(c*s-tau*t))
            right = mp.exp(1j*k*(c*s+tau*t))
            avg = mp.exp(1j*k*c*s)*mp.cos(k*tau*t)
            div = mp.exp(1j*k*c*s)*mp.sin(k*tau*t)/tau
            assert abs(avg-(left+right)/2) < mp.mpf('1e-50')
            assert abs(div-(right-left)/(2j*tau)) < mp.mpf('1e-25')
            if tau < mp.mpf('1e-20'):
                assert abs(div-mp.exp(1j*k*s)*k*t) < mp.mpf('1e-50')
    for z in [mp.mpc(0), mp.mpc(1, 2), mp.mpc('1e40', '-1e35')]:
        g = 1/mp.sqrt(1+abs(z)**2+abs(2j*z)**2)
        assert mp.almosteq(g*g+abs(g*z)**2+abs(g*2j*z)**2, 1)
    print("Incident frames including coincidence limits and opposition passed")


def opposite():
    # No free imaginary multiple of an outgoing spherical mode over a radial interval.
    for n in range(3, 8):
        for l in range(12):
            nu = mp.mpf(n)/2-1+l
            x = mp.mpf('8.1')
            J = lambda t: mp.besselj(nu, t)
            Y = lambda t: mp.bessely(nu, t)
            assert mp.almosteq(J(x)*mp.diff(Y, x)-Y(x)*mp.diff(J, x), 2/(mp.pi*x))
    print("Outgoing radial independence passed")


if __name__ == '__main__':
    ball()
    waves()
    opposite()
