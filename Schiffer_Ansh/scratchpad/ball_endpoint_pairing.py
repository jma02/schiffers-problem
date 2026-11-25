"""Exact rational certificate for the harmonic dual norm of a dipole flux."""

from fractions import Fraction as F
from math import factorial


def add(a, b, scale=1):
    size = max(len(a), len(b))
    a = a + [F(0)] * (size - len(a))
    for n, coeff in enumerate(b):
        a[n] += scale * coeff
    return a


def times(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            c[i + j] += ai * bj
    return c


def derivative(a):
    return [i * ai for i, ai in enumerate(a) if i] or [F(0)]


def taylor(x, parity, degree=50):
    return [(-1)**(n // 2) * x**n / factorial(n)
            if n % 2 == parity else F(0) for n in range(degree + 1)]


def weighted_mean(poly, trig):
    product = times(poly, trig)
    return sum(product[n] / (n + 1) for n in range(0, len(product), 2))


def maximum_quadratic(a, b, c):
    values = [c, a+b+c]
    if a < 0:
        vertex = -b/(2*a)
        if 0 < vertex < 1:
            values.append((a*vertex+b)*vertex+c)
    return max(values)


def interval_product(a, b):
    values = [s*t for s in a for t in b]
    return min(values), max(values)


def ball_flux_bound():
    # All integrals here use the probability measure on the unit sphere.
    lower, upper = F(4493,1000), F(453,100)
    basis = [[F(1)], [F(0), F(1)]]
    for l in range(1, 6):
        shifted = [F(0)] + [F(2*l+1, l+1)*a for a in basis[l]]
        basis.append(add(shifted, basis[l-1], -F(l, l+1)))
    caps = list(map(F, ["1.02", "0.985", "1.24", "0.85",
                        "0.38", "0.13", "0.06"]))
    lower_decay = list(map(F, ["1", "1.04", "1.16"]))
    for idx in range(32):
        x = (lower + idx*(upper-lower)/32, lower+(idx+1)*(upper-lower)/32)
        mid = sum(x)/2
        half_width = (x[1]-x[0])/2
        for l, p in enumerate(basis):
            # j_l = i^{-l} integral exp(ixt) P_l(t) dt/2.
            sign = (-1)**(l//2)
            j_mid = sign * weighted_mean(p, taylor(mid, l%2))
            jp_mid = sign * (-1 if l%2==0 else 1) * weighted_mean(
                [F(0)]+p, taylor(mid, (l+1)%2))
            error = F(5)**51/factorial(51)  # |P_l|<=1
            j_err = error+half_width/2        # |j_l'|<=1/2
            jp_err = error+half_width/3       # |j_l''|<=1/3
            j = (j_mid-j_err, j_mid+j_err)
            jp = (jp_mid-jp_err, jp_mid+jp_err)
            terms = [F(1)]
            for m in range(l):
                terms.append(terms[-1] * F((2*m+1)*(l*(l+1)-m*(m+1)),
                                            2*(m+1)))
            h_lo = sum(v/x[1]**(2*m) for m,v in enumerate(terms))
            h_hi = sum(v/x[0]**(2*m) for m,v in enumerate(terms))
            a_lo = 1 + sum(m*v/x[1]**(2*m) for m,v in enumerate(terms))/h_hi
            a_hi = 1 + sum(m*v/x[0]**(2*m) for m,v in enumerate(terms))/h_lo
            lam_j = interval_product((-a_hi,-a_lo),j)
            x_jp = interval_product(x,jp)
            re = max(abs(lam_j[i]+x_jp[i]) for i in (0,1))
            im = x[1]/h_lo*max(map(abs,j))
            assert re**2+im**2 < caps[l]**2
            if l < 3:
                assert a_lo >= lower_decay[l]
    # For l>=7 use |j_l| <= x^l/(2l+1)!! and |Lambda_l|<=l+1+x.
    l=7
    double_factorial = 1
    for j in range(l+1):
        double_factorial *= 2*j+1
    tail = (2*l+1+upper+upper**2/(2*l+3))*upper**l/double_factorial
    assert tail < F(42,100)
    # Both large-order majorants decrease since x<=4.53 and l>=7.
    multiplier = F(87,100)
    bound = multiplier + sum((caps[l]-multiplier)**2*(2*l+1)/
                             (4*lower_decay[l]) for l in range(3))
    assert max(caps[3:]) < multiplier
    assert 4*F(22,7)*bound < 13
    print(f"boundary flux upper bound {float(4*F(22,7)*bound):.6f}")


def radial_current():
    # v=j1(z)/z, d=j1'(z), z=alpha*r, with Lipschitz constants 1/8,1/4.
    alpha_lo, alpha_hi = F("4.49340"), F("4.49342")
    remainder = F(5)**30/factorial(30)
    def bessel_values(z):
        terms = [(-1)**j*z**(2*j)/factorial(2*j) for j in range(15)]
        return (sum(t/((2*j+1)*(2*j+3)) for j,t in enumerate(terms)),
                sum(t/(2*j+3) for j,t in enumerate(terms)))
    assert bessel_values(alpha_lo)[0] > remainder
    assert bessel_values(alpha_hi)[0] < -remainder
    count = 4096
    largest = F(0)
    for i in range(count):
        lo, hi = F(i,count), F(i+1,count)
        zlo, zhi = alpha_lo*lo, alpha_hi*hi
        v, d = bessel_values((zlo+zhi)/2)
        v_error, d_error = (zhi-zlo)/16+remainder, (zhi-zlo)/8+remainder
        numerator = (hi**2*(abs(d-v)+v_error+d_error)**2
                     +alpha_hi**2*hi**4*(abs(v)+v_error)**2)
        denominator = (max(F(0),abs(d)-d_error)**2
                       +(1+8*lo**2)*max(F(0),abs(v)-v_error)**2)
        assert numerator <= F(11,10)*denominator
        largest = max(largest,numerator/denominator)
    print(f"current radial upper ratio {float(largest):.9f}")


def check():
    basis = [[F(1)], [F(0), F(1)]]
    for l in range(1, 5):
        shifted = [F(0)] + [F(2*l+1, l+1)*a for a in basis[l]]
        basis.append(add(shifted, basis[l-1], -F(l, l+1)))
    b0 = F(44934, 10000)
    blo, bhi = F(4493, 1000), F(4494, 1000)
    error = F(5)**51/factorial(51)
    # Numerator of j1 is sin(x)-x cos(x), strictly decreasing on (pi,2pi).
    for x, sign in [(blo, 1), (bhi, -1)]:
        value = sum(taylor(x, 1)) - x*sum(taylor(x, 0))
        assert sign*value > (1+x)*error
    for l, p in enumerate(basis):
        trig = taylor(b0, l % 2)
        a = weighted_mean(times(p, [F(1,2), F(0), F(1,2)]), trig)
        b = weighted_mean(times(p, [F(1,2), F(0), -F(3,2)]), trig)
        u = [F(0), F(1), F(0), -F(1)]
        v = [F(1), F(0), -F(2), F(0), F(1)]
        c = weighted_mean(times(derivative(p), u), trig)
        d = weighted_mean(times(derivative(derivative(p)), v), trig)
        e = 2*c*c/(l*(l+1)) if l else F(0)
        f = d*d/(8*(l-1)*l*(l+1)*(l+2)) if l >= 2 else F(0)
        square = maximum_quadratic(b*b-e+f, 2*a*b+e-2*f, a*a+f)
        print(f"degree {l}: central value {float(square)**0.5:.9f}")
        if l:
            assert square < (F(21,100)-max(bhi-b0,b0-blo)-error)**2
    assert F(8,15*13) < F(21,100)**2  # all degrees l>=6
    assert F(21,100)**2 < 1/(1+bhi**2)
    assert 1/(1+blo**2) < F(218,1000)**2


if __name__ == "__main__":
    check()
    ball_flux_bound()
    radial_current()
