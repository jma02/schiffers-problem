"""Exact finite algebra for two-disks-against-arbitrary-competitors.md.

Use rational limiting-point distances. If L=a^2/(gap+L) and the
opposite distance is h, the squared radii are L(gap+L) and h(gap+h).
No scattering conclusion is inferred from the number of cases.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def chain(gap, left, right, first, n):
    length = gap+left+right
    centers = [Q(0), length]
    r2 = [left*(gap+left), right*(gap+right)]
    xs, vs = [None], [None]
    for i in range(1, n+1):
        index = (first+i-1) % 2
        c, r = centers[index], r2[index]
        if i == 1:
            x, v = c, r
        else:
            x = c+r/(xs[-1]-c)
            v = -r*vs[-1]/(xs[-1]-c)**2
            assert abs(v) < abs(vs[-1])
        xs.append(x)
        vs.append(v)
    return xs, vs


def cross(x, v, i, y, w, j):
    return v[i]*y[j]-w[j]*x[i]


def comparison(x, v, j, y, w, k):
    # Equation (18) computed without using the limiting points.
    assert v[1] == w[1]
    delta = y[1]-x[1]
    value = v[1]*delta + cross(x, v, j, y, w, k)
    value += sum(cross(x, v, i, x, v, i+1) for i in range(1, j))
    value -= sum(cross(y, w, i, y, w, i+1) for i in range(1, k))
    # Independent transport using the two endpoint contributions from
    # (17), changing horizontal and vertical anchors at each step.
    def propagate(u, r, h, initial):
        anchors = [Q(17), Q(-13)]
        f = initial-r[1]*anchors[1]
        for i in range(1, h):
            f -= r[i]*(u[i+1]-anchors[i % 2])
            f += r[i+1]*(u[i]-anchors[(i+1) % 2])
        return f+r[h]*anchors[h % 2]

    a = propagate(x, v, j, Q(0))-v[j]*y[k]
    b = propagate(y, w, k, v[1]*delta)-w[k]*x[j]
    assert b-a == value
    return value


def geometries():
    n = 12
    same = different = 0
    for gap, left, right in product(map(Q, ('1/29', '1', '11', '8/3')), repeat=3):
        x, v = chain(gap, left, right, 0, n)
        y, w = chain(gap, left, right, 1, n)
        m = left+gap/2
        s = [None] + [abs(x[i]-m)-gap/2 for i in range(1, n+1)]
        for i in range(1, n+1):
            assert s[i] > 0 and (i == 1 or s[i] < s[i-1])
            assert v[i] == (-1)**(i+1)*s[i]*(gap+s[i])
        for j, k in product(range(1, n+1), repeat=2):
            if (j+k) % 2 == 0:
                continue
            if j < k:
                area = -comparison(x, v, j, x, v, k)
                cubes = (s[j]-s[k])**3-sum((s[i]-s[i+1])**3 for i in range(j, k))
                assert 3*area == cubes
                assert (area == 0) if k == j+1 else (area > 0)
                same += 1
            if left == right:
                area = comparison(x, v, j, y, w, k)
                positive = 2*m*v[1]
                for h in (j, k):
                    for i in range(1, h):
                        u, t = s[i], s[i+1]
                        positive += (u-t)*(gap**2/2+gap*(u+t)/2+u*t)
                positive -= abs(v[j])*(gap/2+s[k])+abs(v[k])*(gap/2+s[j])
                assert area == positive > 0
                different += 1
    print(same, "same-start comparisons and", different, "equal-radius opposite starts passed")


def coefficients():
    # In (17) the leading derivative is -p(y-b), X' = -v/T^2.
    # The exponential moments are 1/A and n!/A^(n+1).
    for p, a, v, shift in product(map(Q, ('1/9', '1', '3', '2/7')), repeat=4):
        b = -p/a
        kernel = -p*shift
        correction = kernel*(-v)/a
        assert correction == -b*v*shift
        for n in range(1, 10):
            multiplier = ((-p*shift)**n / (factorial(n)*factorial(n-1))
                          * factorial(n-1)/a**n)
            assert multiplier == (b*shift)**n/factorial(n)
        incident = b*v
        first_trace = incident - p*v/a
        assert first_trace == 2*b*v
    print("Integral signs, first reflection and convolution coefficients passed")


if __name__ == "__main__":
    coefficients()
    geometries()
