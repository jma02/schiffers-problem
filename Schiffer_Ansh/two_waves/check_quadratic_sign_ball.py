"""Rigorous sign tests on the 3D unit sphere. Requires python-flint."""
from flint import arb, acb, ctx

ctx.prec = 256


def root_test(x):
    return (3-x*x)*x.sin()-3*x*x.cos()


a = arb("5.76345919689454979140646665395273507")
b = arb("5.76345919689454979140646665395273508")
assert root_test(a) > 0 and root_test(b) < 0
k = a.union(b)
I = acb(0, 1)
z = [-I, -1-I/k]
for m in range(1, 40):
    z.append((2*m+1)*z[m]/k-z[m-1])
assert abs(z[40]) > 10**28 and abs(z[40]) > 10*abs(z[39])
# Subsequent |z| ratios exceed 10. Each tail of degree > 40
# is dominated by a geometric series with first term as below.
assert 2*arb(83)*41**2/10**29 < arb("1e-20")
err = arb(0, "1e-20")
tail = acb(err, err)


def values(t):
    p, dp = [arb(1), t], [arb(0), arb(1)]
    for m in range(1, 40):
        p.append(((2*m+1)*t*p[m]-m*p[m-1])/(m+1))
        dp.append(((2*m+1)*(p[m]+t*dp[m])-m*dp[m-1])/(m+1))
    c = [(2*m+1)*I**m / z[m] for m in range(41)]
    even = sum(c[m]*p[m] for m in range(0, 41, 2))
    deriv = sum(c[m]*dp[m] for m in range(41))
    return even+tail, deriv+tail


def check(first, second, lo, hi):
    det = (first.conjugate()*second).imag
    assert lo < det < hi, det
    print(det)


e0, g0 = values(arb(0))
e1, g1 = values(arb(1)/2)
ea, _ = values(1/arb(3).sqrt())
_, g2 = values(arb(1)/10)
check(ea, e0, -7, -6)
check(ea, e1, 6, 7)
check(g0, g2, 372, 373)
check(g0, g1, -201, -200)
