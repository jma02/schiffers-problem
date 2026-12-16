"""Finite numerical checks for four-rows-in-one-ball.md. Requires mpmath.

The chosen sample radii test (9) only. The proof takes radii beyond a
preparation disk and does not require these particular numerical values.
"""
import mpmath as mp

mp.mp.dps = 60
a = mp.mpf("19.9098813094657940")
radii = list(map(mp.mpf, (40, 42, 44, 46)))
P = mp.mpf(55)
orders = [1, -1, 20, -20]
J, Y, H = mp.besselj, mp.bessely, mp.hankel1


def reduced(n, r):
    # Dominant finite sum in -pi*Y_n(r) / ((n-1)!*(2/r)**n).
    term = total = mp.mpf(1)
    for k in range(1, 55):
        term *= (r*r/4)/(k*(n-k))
        total += term
    assert abs(term) < mp.mpf("1e-54")
    return total


def four_columns():
    Z = mp.matrix(4, 4)
    for i, j in enumerate(orders):
        m = abs(j)
        c, s = Y(m, a), -J(m, a)
        for t, r in enumerate(radii):
            Z[i, t] = (P/r)**j*(c*J(m, r)+s*Y(m, r))/mp.hypot(c, s)
    print("limiting determinant", mp.nstr(mp.det(Z), 10))
    assert abs(mp.det(Z)) > mp.mpf("1e-9")
    errors = []
    for ell in [2400, 9600, 38400]:
        A = mp.matrix(4, 4)
        for i, j in enumerate(orders):
            n = ell+j
            for t, r in enumerate(radii):
                ratio = reduced(n, r)/reduced(n, P)
                if ell == 2400 and t == 0:
                    h = H if j > 0 else mp.hankel2
                    direct = (r/P)**n*h(n, r)/h(n, P)
                    assert abs(ratio-direct) < mp.mpf("1e-53")
                A[i, t] = Z[i, t]*ratio
        errors.append(mp.mnorm(A**-1-Z**-1, 1)/mp.mnorm(Z**-1, 1))
    print("relative inverse errors", [mp.nstr(t, 7) for t in errors])
    assert all(y < x/3 for x, y in zip(errors, errors[1:]))


def monopoles():
    for m in map(mp.mpf, ("0.8", "0.25", "0.08", "0.01")):
        log0 = mp.log(2)-mp.euler-2*mp.pi/m
        logt = mp.findroot(lambda s: Y(0, mp.exp(s))/J(0, mp.exp(s))+4/m, log0)
        t = mp.exp(logt)
        assert abs(logt-log0) < t*t + mp.mpf("1e-55")
        exact = -J(0, t)/H(0, t)
        assert abs(exact+1j*m/(4+1j*m)) < mp.mpf("1e-54")
        assert abs(exact+1j*m/4) > m*m/17
    print("disk monopoles and size of the uncorrected error checked")


def rows():
    for N in (97, 128, 255):
        weight = lambda j: min(j % N, (-j) % N)
        for u in range(N):
            for v in range(N):
                assert weight(u+v) <= weight(u)+weight(v)
        for j in orders:
            for ell in range(-(N//4), N//4+1):
                assert weight(ell+j) == abs(ell+j)
        for s in radii:
            for t in radii:
                if s == t:
                    continue
                q = min(s, t)/max(s, t)
                for u in range(N):
                    # Closed sum of q**abs(u+a*N) over all a.
                    folded = (q**u+q**(N-u))/(1-q**N)
                    assert (s/t)**weight(u)*folded <= 2/(1-q**N)+mp.mpf("1e-50")
    scaled = []
    for u in [80, 160, 320, 640]:
        for s, t in [(radii[0], radii[-1]), (radii[-1], radii[0])]:
            coeff = J(u, min(s, t))*H(u, max(s, t))
            if s > t:
                scaled.append(abs(coeff)*(s/t)**u*mp.pi*u)
            else:
                assert abs(coeff)*(s/t)**u*mp.pi*u < 1
    print("inward weighted products (limit 1)", [mp.nstr(x, 7) for x in scaled])
    assert all(1 < y < x for x, y in zip(scaled, scaled[1:]))
    assert scaled[-1] < mp.mpf("1.25")
    print("cyclic norms, folding and inter-row decay checked")


if __name__ == "__main__":
    four_columns()
    monopoles()
    rows()
