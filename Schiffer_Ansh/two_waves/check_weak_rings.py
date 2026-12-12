"""Numerical spot checks for weak-arrays-on-incomplete-rings.md.

Run with Python 3 and mpmath. No numerical estimates enter the proof.
"""
import mpmath as mp

mp.mp.dps = 70
J, Y = mp.besselj, mp.bessely


def cross(j, a, b):
    return J(j, a)*Y(j, b) - Y(j, a)*J(j, b)


a, b = mp.findroot(lambda a, b: (cross(1, a, b), cross(20, a, b)), (20, 26.3))
print("radii", mp.nstr(a, 12), mp.nstr(b, 12))
assert 2*mp.pi < b-a < 7
for j in (1, 20):
    qa, qb = (mp.diff(lambda r: cross(j, a, r), r) for r in (a, b))
    assert mp.sign(qa/qb) == (1 if j == 1 else -1)
    for factor in ("1.001", "1.4", "2.1"):
        R = b*b/a * mp.mpf(factor)
        p, s = (b/R)**j, (a/b)**j
        for v, func in [(mp.mpf(1), mp.sinh), (1j, mp.cosh)]:
            x = v*(qa/qb)*func(j*mp.log(a*R/b**2))/func(j*mp.log(R/b))
            w = (qb*x - qa*s*v)/p
            assert abs(qb*x - qa*v/s - w.conjugate()/p) < mp.mpf("1e-36")
print("Both real and imaginary eliminations agree with the original equations.")

# Integrate the infinite-series kernels in (7) using 0F1.
r = mp.mpf(8)
B = r*r/4
eta = mp.mpf("0.15")
for N in (80, 160, 320):
    for sign in (-1, 1):
        def integrand(t):
            arg = B*(mp.exp(sign*t)-1)
            return sign*B*mp.exp((sign-N)*t)*mp.hyp0f1(2, arg)
        approx = 1 + mp.quad(integrand, [0, eta])
        if sign == 1:
            exact = -mp.pi*(r/2)**N * Y(N, r)/mp.factorial(N-1)
        else:
            exact = mp.factorial(N)*(2/r)**N * J(N, r)
        err = abs(exact-approx)
        print("N", N, "y" if sign == 1 else "g", "error", mp.nstr(err, 6))
        assert err < 10*mp.exp(-N*eta)
