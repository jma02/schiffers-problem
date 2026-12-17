"""Outward-rounded tests for the linear pressure lemma. Requires python-flint."""
from flint import arb, acb, ctx
from math import comb

ctx.prec = 384


def first_zero(mu):
    # No zero up to mu. Successive zeros are at least pi apart.
    left = mu
    assert left.bessel_j(mu) > 0
    for _ in range(100):
        right = left+1
        f = right.bessel_j(mu)
        if f < 0:
            break
        assert f > 0
        left = right
    else:
        raise AssertionError("no bracket")
    for _ in range(155):
        mid = (left+right)/2
        f = mid.bessel_j(mu)
        if f < 0:
            right = mid
        else:
            assert f > 0
            left = mid
    return left.union(right)


def moments(n, order):
    mu = arb(n)/2
    k = first_zero(mu)

    def hankel(l):
        return acb(k.bessel_j(l), k.bessel_y(l))

    coeff = [(-1)**j*hankel(mu)/hankel(mu+2*j)
             for j in range(order+1)]

    # Multiplication by t in the basis P_l = C_l(t)/C_l(1).
    def mul_t(row):
        out = [arb(0)]*(len(row)+1)
        for l, v in enumerate(row):
            out[l+1] += v*(l+n-2)/(2*l+n-2)
            if l:
                out[l-1] += v*l/(2*l+n-2)
        return out

    row = [arb(0), arb(1)]
    weight = arb(1)
    vals = []
    for j in range(order+1):
        # Integral for (1-r^2)^j, normalized by the integral at j=0.
        vals.append(weight*sum(row[2*h+1]*coeff[h] for h in range(j+1)))
        weight *= arb(n-2+2*j)/(n-1+2*j)
        tmp = mul_t(mul_t(row))
        row = [(row[l] if l < len(row) else 0)-v for l, v in enumerate(tmp)]
    return [sum((-1)**j*comb(i, j)*vals[j] for j in range(i+1))
            for i in range(order+1)]


def affine(z, m1):
    # Express normalized real projection of z as a + b times the mean.
    assert m1.imag < 0
    b = z.imag/m1.imag
    return z.real-b*m1.real, b


M = moments(4, 4)
q = [15, -56, 50]
z = sum(x*y*M[i+j] for i, x in enumerate(q) for j, y in enumerate(q))
a, b = affine(z, M[1])
print("n=4 square at means 0 and 1:", a, a+b)
assert a < -5 and a+b < -1

for n in range(5, 200):
    M = moments(n, 2)
    a, b = affine(M[2], M[1])
    if b < 0:
        assert a < -arb(1)/100
    else:
        assert b > 0 and a+b*b/4 < -arb(1)/100
print("n=5 through 199: variance strictly below -1/100")
