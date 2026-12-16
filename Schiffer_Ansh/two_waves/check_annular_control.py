"""Finite checks for positive-annular-control.md. Requires mpmath.

The quadrature below is a four-point model of the positive bump integral.
It is not used to choose a cutoff or to certify the asymptotics in the proof.
"""
import mpmath as mp

mp.mp.dps = 55
a = mp.mpf("19.9098813094657940")
b = mp.mpf("26.1975756078954376")
c = mp.mpf(42)
rows = (1, -1, 20, -20)
nodes = [1+mp.mpf(i)/5 for i in range(1, 5)]
J, Y = mp.besselj, mp.bessely
co = {i: (Y(i, a), -J(i, a)) for i in (1, 20)}


def Z(j, r):
    m = abs(j)
    return co[m][0]*J(m, r) + co[m][1]*Y(m, r)


def reduced(n, r):
    # First 48 terms of the dominant finite Neumann sum for n >= 2000.
    term = total = mp.mpf(1)
    for k in range(1, 48):
        term *= (r*r/4)/(k*(n-k))
        total += term
    assert abs(term) < mp.mpf("1e-50")
    return total


def check_signs():
    for j in (1, 20):
        cm, sm = co[j]
        assert abs(Z(j, b)) < mp.mpf("1e-15")
        v = (cm+1j*sm)*J(j, c)-1j*sm*mp.hankel1(j, c)
        assert abs(v-Z(j, c)) < mp.mpf("1e-50")
        for ell in (31, 47):
            # The conjugated negative sideband becomes the positive order ell-j.
            assert mp.conj(mp.hankel1(ell-j, c)) == mp.hankel2(ell-j, c)
    n = 2400
    ref = mp.hankel1(n, c)/(mp.factorial(n-1)*(2/c)**n*(-1j/mp.pi))
    assert abs(ref-reduced(n, c)) < mp.mpf("1e-50")


def matrix_test():
    rows0 = []
    for j in rows:
        f = lambda r: (c/r)**j * Z(j, r)
        rows0.append([mp.diff(f, c, m)/mp.factorial(m) for m in range(4)])
    P = mp.matrix(rows0)
    moment = mp.matrix(4, 4)
    for i in range(4):
        for m in range(4):
            moment[i, m] = c*sum(mp.exp(-u/c)*u**(2+i+m) for u in nodes)/4
    assert mp.det(moment) > 0 and mp.det(P) != 0
    print("Taylor determinant", mp.nstr(mp.det(P), 10))
    errors, costs = [], []
    for ell in (3000, 12000, 48000):
        M = mp.matrix(4, 4)
        for i, j in enumerate(rows):
            n = ell+j
            for u in nodes:
                t = u/ell
                r = c+t
                H = (c/r)**n*reduced(n, r)/reduced(n, c)
                for m in range(4):
                    M[i, m] += r*t**2*(1-t)**2*H*Z(j, r)*u**m/(4*ell)
        # Leading determinant is order ell^(-3-4-5-6).
        scaled = mp.det(M)*ell**18/(mp.det(P)*mp.det(moment))
        cost = mp.norm(M**-1, mp.inf)/ell**6
        errors.append(abs(scaled-1))
        costs.append(cost)
        print(ell, "det ratio", mp.nstr(scaled, 10), "inverse/ell^6", mp.nstr(cost, 10))
    assert errors[-1] < errors[1] < errors[0] and errors[-1] < mp.mpf(".05")
    assert max(costs) < 2*min(costs)


def weights():
    for n in (1, 5, 17, 100):
        t = mp.mpf(1)/n
        assert mp.almosteq(t*t/n**2 + mp.mpf(n)**-4, 2*t**4)
        assert mp.almosteq(mp.gamma(6)/n**6 * n**6, 120)
    print("order six compensation ok")


if __name__ == "__main__":
    check_signs()
    matrix_test()
    weights()
