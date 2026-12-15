"""Exact finite checks for the common zero patch and six-solution arguments.

The determinant check works in a prime field containing i. A first
variation is obtained by differentiating one column at a time, without
the moving-frame inverse formulas of the proof.
"""
from itertools import permutations, product

P = 10009
I = next(i for i in range(P) if i*i % P == P-1)
rows = list(product((1, -1), repeat=2))
perms = [(p, (-1)**sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)))
         for p in permutations(range(4))]


def det(cols):
    a, b, c, d = cols
    return sum(sign*a[i]*b[j]*c[k]*d[l] for (i, j, k, l), sign in perms) % P


def det_pair(cols):
    base, variation = zip(*cols)
    return (det(base), sum(det(base[:j]+(variation[j],)+base[j+1:])
                           for j in range(4)) % P)


def directional_test(alpha, beta, amplitudes, axis):
    def jet(a, b):
        base = [(pow(I*s, a, P)*pow(I*t, b, P)) % P for s, t in rows]
        change = [(w*pow(I*s*alpha, a, P)*pow(I*s*beta, b, P)) % P
                  for w, (s, t) in zip(amplitudes, rows)]
        return base, change

    x, y = (1, 0) if axis == 0 else (0, 1)
    # At epsilon zero the two null tangents are (1,0) and (0,1).
    # Correct each by epsilon times its positive perpendicular.
    f = [(0, 0), (1, 0), (0, 1), (1, 1)]
    cols = [jet(*v) for v in f]
    delta = det_pair(cols)[0]
    inv = pow(delta, -1, P)
    second = jet(2*x, 2*y)
    Q = cols[:3]+[second]
    assert det_pair(Q)[0] == 0
    q1 = det_pair(Q)[1]
    # First derivative of Q for a unit angular change of tangent.
    turn = (2*delta*(x-y)) % P
    tilt = -q1*pow(turn, -1, P) % P
    assert (q1+tilt*turn) % P == 0
    # The coordinate of the second derivative along the positive normal.
    b = det_pair([cols[0], second, cols[2], cols[3]])[1]
    c = det_pair([cols[0], cols[1], second, cols[3]])[1]
    curvature = (-x*c+y*b)*inv % P
    # Spatial derivative of det[F,Fx,Fy,Fvv], tangent fixed. At the
    # incident frame this determinant is constant as a function of x,y
    # for any fixed tangent. Thus changing the tangent by O(epsilon)
    # costs no further term in the first spatial variation.
    orders = f[:3]+[(2*x, 2*y)]
    dq = 0
    for j, (a, b) in enumerate(orders):
        pair = det_pair(Q[:j]+[jet(a+x, b+y)]+Q[j+1:])
        dq += pair[1]
    actual = (dq + curvature*turn)*inv % P
    expected = 0
    for w, (s, t) in zip(amplitudes, rows):
        if axis == 0:
            factor = (1-alpha**2)*I*s*(alpha-3)
        else:
            factor = (1-beta**2)*I*(s*beta-3*t)
        expected -= w*s*t*factor*pow(4, -1, P)
    assert actual == expected % P, (alpha, beta, axis, actual, expected % P)
    return int(actual != 0)


def plane_types():
    # A finite grid on S^1 x S^1. Ratios z2/z1 or z1*z2 are fixed
    # on the two kinds of orthogonal graphs.
    m = 36
    for sign, phase in product((1, -1), range(m)):
        pts = [(x, y) for x, y in product(range(m), repeat=2)
               if (x-y-sign*(x+y)-phase) % m == 0]
        if pts:
            assert len({v[1 if sign == 1 else 0] for v in pts}) == 2
    print("Both families of orthogonal graphs checked")


def lines():
    # Rank-one maps over F_3. Distinct kernel and image force rank two
    # for the difference. Representatives of the four projective points.
    points = [(0, 1), (1, 0), (1, 1), (1, 2)]
    for a, b, c, d in product(points, repeat=4):
        for k in (1, 2):
            row = [a[i]*b[j]-k*c[i]*d[j] for i, j in product(range(2), repeat=2)]
            determinant = (row[0]*row[3]-row[1]*row[2]) % 3
            assert (determinant == 0) == (a == c or b == d)
    print("512 rank-one differences checked")


if __name__ == "__main__":
    tests = nonzero = 0
    weights = [[int(a == j) for j in range(4)] for a in range(4)]+[[5, 7, 2, 11]]
    for alpha, beta, w, axis in product(range(-4, 5), range(-4, 5), weights, (0, 1)):
        nonzero += directional_test(alpha, beta, w, axis)
        tests += 1
    print(tests, "first variations checked,", nonzero, "nonzero")
    plane_types()
    lines()
