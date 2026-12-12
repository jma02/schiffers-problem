"""Certify the circular crossing and the two order-zero multipliers.
Requires python-flint. The proof uses real and complex balls throughout.
"""

from flint import arb, acb, ctx

ctx.prec = 256
eps = arb("1e-20")
x = arb("19.909881309465794021964404171612")
y = arb("26.197575607895437587958112828082")
a = x + arb("0 +/- 1e-20")
b = y + arb("0 +/- 1e-20")


def H(m, r):
    return acb(r.bessel_j(m), r.bessel_y(m))


def dH(m, r):
    return (m/r)*H(m, r) - H(m+1, r)


def gap(m, u, v):
    return (H(m, u).conjugate()*H(m, v)).imag


def jacobian(u, v):
    return [[(dH(m, u).conjugate()*H(m, v)).imag,
             (H(m, u).conjugate()*dH(m, v)).imag] for m in (1, 20)]


def inverse(rows):
    (a11, a12), (a21, a22) = rows
    det = a11*a22 - a12*a21
    assert abs(det) > 0
    return [[a22/det, -a12/det], [-a21/det, a11/det]]


def apply_row(row, vec):
    return sum(x*y for x, y in zip(row, vec))


# On the box the fixed-point map z -> z - B gap(z) contracts in the
# infinity norm. The center shift is less than half the box radius.
B = inverse(jacobian(x, y))
J = jacobian(a, b)
for i, row in enumerate(B):
    assert abs(apply_row(row, [gap(m, x, y) for m in (1, 20)])) < eps/2
    assert sum(abs(int(i == j) - apply_row(row, col))
               for j, col in enumerate(zip(*J))) < arb("0.1")

# Identify the radial levels by min-max on the transformed interval.
def bounds(m, l):
    kinetic = (arb.pi()*l/(b-a))**2
    return (kinetic + (m*m-arb(1)/4)/b**2,
            kinetic + (m*m-arb(1)/4)/a**2)


assert bounds(1, 1)[1] < 1 < bounds(1, 3)[0]
assert bounds(20, 2)[0] > 1
print("Confirmed orders (1,2) and (20,1) at", a, b)


def slope(m, r):
    return -(H(m, a).conjugate()*dH(m, r)).imag / abs(H(m, a))


def delta(m):
    return H(m, b).real/H(m, b) - H(m, a).real/H(m, a)


def row(m):
    return [slope(1, a)/H(m, a), -slope(1, b)/H(m, b)]


rows = [row(19), [z.conjugate() for z in row(21)]]
inv = inverse(rows)
weight = [-slope(20, a)/H(0, a), slope(20, b)/H(0, b)]
for m, col, lo in zip((19, 21), zip(*inv), (214, 309)):
    c = abs(apply_row(weight, col)*delta(m))*m**2
    print("Order", m, "scaled modulus", c)
    assert lo < c < lo+1
print("Radial multiplier", abs(delta(0)))
assert 0 < abs(delta(0)) < arb("0.01")
