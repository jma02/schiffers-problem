"""Independent checks for real-fields-through-disk-arrays.md. Standard library."""
from cmath import exp, pi
from math import gcd, sqrt


def crossing(m, p, c, extra):
    w = exp(-2j*pi*p/m)
    z = (1+0.7j)*1e8
    x, y, dx, dy = [], [], [], []
    for j in range(m):
        a = w**j
        h = 1+c*(1-a)*z
        g = 1+(c-c.conjugate()*a)*z
        if j == extra:  # enforce exact resonance before numerical evaluation
            assert abs(c-c.conjugate()*a) < 1e-12
            g = 1
        x.append(a*z/h)
        y.append(a*z/g)
        dx.append(a/h**2)
        dy.append(a/g**2)

    # Assemble the new row by summing signed contributions edge by edge.
    # The common factor -kappa is divided out.
    row = [0j]*(2*m)
    for j in range(m):
        for sign, l in ((1, j), (-1, (j+1) % m)):
            row[j] += sign*dx[j]*y[l]
            row[m+l] += sign*dy[l]*x[j]
    direct = sum(row[:m])-sum(row[m:])
    formula = sum(dx[j]*(y[j]-y[(j+1) % m])-dy[j]*(x[j]-x[j-1])
                  for j in range(m))
    assert abs(direct-formula) < 1e-10*max(1, abs(formula))
    b0 = 1/(c-c.conjugate())
    b1 = w/(c-c.conjugate()*w)
    expected = (1 if extra is None else 2)*(b0-b1)
    assert abs(formula/expected-1) < 1e-5, (m, p, extra, formula, expected)


def inversion_pair(a, r, b, s):
    direction = (b-a)/abs(b-a)
    l = abs(b-a)
    assert l > r+s
    # Swapped points on the axis obey x*y=r^2 and (x-l)*(y-l)=s^2.
    t = (l*l+r*r-s*s)/l
    h = sqrt(t*t-4*r*r)
    u, v = (a+direction*(t+sign*h)/2 for sign in (-1, 1))
    assert abs(u-a) < r and abs(v-b) < s

    def invert(z, center, radius):
        return center+radius**2/(z-center).conjugate()

    for center, rad in ((a, r), (b, s)):
        assert abs(invert(u, center, rad)-v) < 1e-10
        assert abs(invert(v, center, rad)-u) < 1e-10
    point = a+0.6j*r
    for _ in range(300):
        point = invert(invert(point, b, s), a, r)
    assert abs(point-u) < 1e-10


if __name__ == "__main__":
    count = 0
    for m in range(2, 23):
        for p in range(1, m):
            if gcd(m, p) != 1:
                continue
            crossing(m, p, 1+0.43j, None)
            count += 1
            for extra in range(2, m):
                crossing(m, p, 1.3*exp(-1j*pi*p*extra/m), extra)
                count += 1
    inversion_pair(-2+3j, 0.8, 1+2j, 1.7)
    inversion_pair(0, 1, 2.01j, 1)
    inversion_pair(2-7j, 0.3, 11+3j, 4.2)
    print(count, "crossing tests and three disk pairs passed")
