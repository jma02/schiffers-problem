"""Finite checks for discrete-ring-obstruction.md. Requires mpmath.

Numerical illustrations only. All large-order and positivity arguments in
the note are analytic. In the trace test we isolate the logarithmic part.
"""
import cmath
import math
import mpmath as mp

mp.mp.dps = 58
a = mp.mpf("19.9098813094657940")
b = mp.mpf("26.1975756078954376")
r = mp.mpf(44)
z, lam = r/b, a/b
J, Y = mp.besselj, mp.bessely
orders = (1, -1, 20, -20)


def columns():
    limit = mp.matrix(4, 3)
    for i, j in enumerate(orders):
        n = abs(j)
        c, s = Y(n, a), -J(n, a)
        Z = lambda t: (c*J(n, t)+s*Y(n, t))/mp.hypot(c, s)
        assert abs(Z(b)) < mp.mpf("1e-14")
        A, B = a*mp.diff(Z, a), b*mp.diff(Z, b)
        assert (A/B > 0) == (n == 1)
        limit[i, 0] = B
        limit[i, 1] = -(lam**j)*A
        limit[i, 2] = -(z**(-j))*Z(r)/(4*mp.pi)
    scale = [mp.norm(limit[:, t]) for t in range(3)]
    normal = limit * mp.diag([1/s for s in scale])
    det = mp.det(normal.T*normal)
    print("normalized three-column Gram determinant", mp.nstr(det, 9))
    assert det > mp.mpf("1e-7")
    errors = []
    for ell in (500, 2000, 8000):
        mat = mp.matrix(limit)
        for i, j in enumerate(orders):
            n = ell+j
            H = mp.hankel1 if j > 0 else mp.hankel2
            D = lam**(-ell)*H(n, b)/H(n, a)
            g = -(1j if j > 0 else -1j)/4*ell*z**ell*J(n, b)*H(n, r)
            mat[i, 1] *= D/lam**j
            mat[i, 2] *= (1-D*lam**ell*J(n, a)/J(n, b))*g/(-z**(-j)/(4*mp.pi))
        mat *= mp.diag([1/s for s in scale])
        errors.append(mp.mnorm(mat-normal, 1))
        assert mp.re(mp.det(mat.H*mat)) > det/4
    print("column errors", [mp.nstr(v, 8) for v in errors])
    assert all(y < x/2 for x, y in zip(errors, errors[1:]))


def grid(N):
    t = [2*math.pi*i/N for i in range(N)]
    x = [s+0.29*math.sin(s)+0.06*math.sin(3*s) for s in t]
    m = [(1+0.37*math.sin(4*s))/N for s in t]
    return x, m


def moments():
    for N in (31, 72, 127, 256):
        x, m = grid(N)
        J0 = 5*N
        M = [sum(w*cmath.exp(-1j*l*t) for w, t in zip(m, x)) for l in range(J0+1)]
        value = abs(M[0])**2+2*sum((1-l/(J0+1))*abs(M[l])**2 for l in range(1, J0+1))
        assert value >= (J0+1)*sum(w*w for w in m)-1e-10
        high = sum(abs(v)**2 for v in M[N//3:])
        assert high > 1
        print("nonuniform row", N, "Fejer sum", round(value, 6), "high energy", round(high, 6))


def trace():
    # Off-diagonal kernel -log(2*sin(dist/2))/(2*pi), Fourier sum
    # including the diagonal, and incident data with a nonconstant phase.
    errors = []
    for N in (48, 96, 192, 384):
        x, m = grid(N)
        d = [w*cmath.exp(3j*t) for t, w in zip(x, m)]
        K = N//2
        rel = [l for l in range(3-K, 4+K) if l != 0]
        coeff = {l: sum(w*cmath.exp(-1j*l*t) for w, t in zip(d, x))/(4*math.pi*abs(l))
                 for l in rel}
        costs = []
        for i, t in enumerate(x):
            exact = -sum(w*math.log(2*abs(math.sin((s-t)/2))) for k, (s, w)
                         in enumerate(zip(x, d)) if k != i)/(2*math.pi)
            partial = sum(coeff[l]*cmath.exp(1j*l*t) for l in rel)
            costs.append(abs(exact-partial))
        errors.append(max(costs))
        assert errors[-1] < math.log(N)/K
    print("row trace errors", [round(e, 8) for e in errors])
    assert all(y < x for x, y in zip(errors, errors[1:]))


if __name__ == "__main__":
    columns()
    moments()
    trace()
