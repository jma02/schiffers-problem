"""Check the four independent columns in the quadratic obstruction.

Run with Python and python-flint. Importing check_center_value first
certifies the crossing box and the two radial indices.
"""

from flint import arb_mat, acb, acb_mat
from check_center_value import a, b, slope, H

rows = []
for j in (1, -1, 20, -20):
    ratio = a*slope(abs(j), a)/(b*slope(abs(j), b))
    t = ratio*(a/b)**j
    rows.append([1, t, j, j*t])
det = arb_mat(rows).det()
print("Normalized determinant", det)
assert 16927 < det < 16928

# Probe the quadratic trace expression at a single relative order.
# No assumptions about the realizability of these graph amplitudes.

lam = a/b


# Use the stable forward Hankel recurrence. Direct high-order Y calls
# can return indeterminate intervals even at positive real arguments.
def table(r):
    values = {63: H(63, r), 64: H(64, r)}
    for n in range(64, 2*8192 + 21):
        values[n+1] = (2*n/r)*values[n] - values[n-1]
    return values


ha, hb = table(a), table(b)


def hankel(j, n, r):
    z = (ha if r is a else hb)[n]
    return z if j > 0 else z.conjugate()


def transport(j, ell):
    n = ell + j
    return lam**(-ell)*hankel(j, n, b)/hankel(j, n, a)


def radial(j, n, r, x, y):
    q = n - r*hankel(j, n+1, r)/hankel(j, n, r)
    reg = n - r*r.bessel_j(n+1)/r.bessel_j(n)
    return reg*x + q*y


def quadratic(ell, h, t):
    columns, residual = [], []
    for j in (1, -1, 20, -20):
        n = ell + j
        A = b*slope(abs(j), b)
        inner = a*slope(abs(j), a)
        C = inner*lam**j
        D, D2 = transport(j, ell), transport(j, 2*ell)
        columns.append([A, D2*inner, j*A, j*C])
        w = lam**ell*a.bessel_j(n)/b.bessel_j(n)
        x = (-A*h + D*inner*t)/(1 - D*w)
        ya = -w*x - inner*t
        yb = -x - A*h
        assert (yb - D*ya).contains(0)
        residual.append([D2*t*radial(j, n, a, w*x, ya)
                         - h*radial(j, n, b, x, yb)])
    coords = acb_mat(columns).solve(acb_mat(residual))
    return max(abs(coords[2, 0] - h*h), abs(coords[3, 0] - (t*t - 2*h*t)))


for ell in (128, 256, 512, 1024, 2048, 4096, 8192):
    err = max(quadratic(ell, h, t) for h, t in
              [(1, 0), (0, 1), (1, 1), (acb(1, 1), acb(0, -1))])
    print("Relative order", ell, "maximum quadratic error", err)
    assert ell*err < 90
