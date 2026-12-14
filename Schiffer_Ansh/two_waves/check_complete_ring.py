"""Interval check of the exceptional-radius calculation. Requires python-flint."""
from flint import acb
from check_center_value import a, b, H, slope, arb

lam = a/b
orders = (1, -1, 20)
y = {m: slope(abs(m), a)*lam**m/slope(abs(m), b) for m in orders}
A = (y[-1]-y[20])/(y[-1]-y[1])
assert A > 1 and (A-1)/A > lam**2


def Z(j, r):
    mid = r.mid()
    return -(H(j, a).conjugate()*H(j, mid)).imag / abs(H(j, a)) + arb(0, r.rad())


# For 35 <= x <= 36 the radial ODE gives
# (Z**2 + Z'**2)' <= (j/35)**2 (Z**2 + Z'**2).
# This proves |Z'| < 1 on the whole bracket and justifies
# the enclosure by the radius in Z above.
for j in (1, 20):
    energy = Z(j, arb(35))**2 + slope(j, arb(35))**2
    assert energy*((arb(j)/35)**2).exp() < 1


def lead(r):
    w = {m: (b/r)**m*Z(abs(m), r)/slope(abs(m), b) for m in orders}
    return w[20]-A*w[1]-(1-A)*w[-1]


def correction(r):
    return Z(1, r)/slope(1, b)*(-19*A*b/r + 21*(A-1)*r/b)


def exact_error(r, ell):
    Y, W = {}, {}
    for m in orders:
        j, s = abs(m), ell+m
        def hankel(x):
            val = H(s, x)
            return val if m > 0 else val.conjugate()
        ratio = hankel(b)/hankel(a)
        regular = b.bessel_j(s)-ratio*a.bessel_j(s)
        Y[m] = ratio*lam**(-ell)*slope(j, a)/slope(j, b)
        W[m] = (acb(0, 1 if m > 0 else -1)*arb.pi()*ell*(r/b)**ell
                * regular*hankel(r)*Z(j, r)/slope(j, b))
    weight = (Y[-1]-Y[20])/(Y[-1]-Y[1])
    return W[20]-weight*W[1]-(1-weight)*W[-1]


lo, hi = arb(35), arb(36)
assert lo > b*b/a and lead(lo) > 0 > lead(hi)
for _ in range(26):
    mid = (lo+hi)/2
    if lead(mid) > 0:
        lo = mid
    elif lead(mid) < 0:
        hi = mid
    else:
        break
root = lo.union(hi)
print("Root bracket", root, "coefficient", correction(root))
assert correction(root) < 0 and lead(lo) > 0 > lead(hi)
for ell, tol in [(512, ".58"), (1024, ".27"), (2048, ".14")]:
    ratio = ell*exact_error(root, ell)/correction(root)
    assert abs(ratio - 1) < arb(tol)
    print("order", ell, "ratio of exact error to first-order term", ratio)
