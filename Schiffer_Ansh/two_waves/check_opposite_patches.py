"""Exact frame and curvature checks for the two opposite-wave limits."""
from itertools import permutations, product

P = 10009
perms = [(p, (-1)**sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)))
         for p in permutations(range(4))]


def det(cols):
    a, b, c, d = cols
    return sum(sign*a[i]*b[j]*c[k]*d[l] for (i, j, k, l), sign in perms) % P


def det_pair(cols):
    base, variation = zip(*cols)
    return (det(base), sum(det(base[:j]+(variation[j],)+base[j+1:])
                           for j in range(4)) % P)



def rotate(v, n):
    for _ in range(n % 4):
        v = (-v[1], v[0])
    return v


def mat(A, v):
    return (A[0]*v[0]+A[1]*v[1], A[2]*v[0]+A[3]*v[1])


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def full_rank(Ax, Ay, b0, axis):
    # Jet of the normalized vector pair
    # b(s), (I+epsilon*(X Ax+Y Ay)) b(t), s=X+Y, t=X-Y
    def jet(a, b):
        top = rotate((1, 0), a+b)
        lower = rotate(b0, a+b)
        base = top+tuple((-1)**b*q for q in lower)
        j = rotate(b0, a+b-1)
        first = (0, 0)+tuple(((-1)**b*(a*x-b*y)) % P
                             for x, y in zip(mat(Ax, j), mat(Ay, j)))
        return base, first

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
    A = (Ax, Ay)[axis]
    j = rotate(b0, 1)
    expected = 3*dot(j, mat(A, j))-dot(b0, mat(A, b0))
    assert actual == expected % P, (Ax, Ay, b0, axis, actual, expected)


def rank_one(lam, c, g, h, z):
    # Derivatives of (cos S, sin S, g, (S-lam*T)g+c*h) at S=T=0.
    # The phases below are pairs on the circle over the prime field.
    d = pow(h, -1, P)
    r = g*d % P
    f = (1, 0, g, c*h)
    fs = (0, 1, 0, g)
    ft = (0, 0, -h, (c-lam)*g)
    fst = (0, 0, 0, -h)
    fss = (-1, 0, 0, 0)
    ftt = (0, 0, -g, (2*lam-c)*h)
    v = tuple(x+2*z*y+z*z*w for x, y, w in zip(fss, fst, ftt))
    frame = [f, fs, ft, fst]
    assert det(frame) == h*h % P
    B, C, Q = [det(frame[:j]+[v]+frame[j+1:])*d*d % P for j in (1, 2, 3)]
    L = (c+(c-lam)*r*r) % P
    assert B == 0 and C == r*(z*z-1) % P
    assert Q == (-L+2*z+(L-2*lam)*z*z) % P
    derivative = (2*(c-lam)*r*(-1-r*r)*(z*z-1)*z
                  - C*(2+2*(L-2*lam)*z))
    assert (derivative+2*r*(z*z-1)*(1+(2*L-3*lam)*z)) % P == 0
    w = (2*L-3*lam) % P
    if w:
        root = -pow(w, -1, P)
        value = -L+2*root+(L-2*lam)*root**2
        assert (w*w*value-(-L*w*w-3*L+4*lam)) % P == 0
    if c == lam:
        assert (-L*w*w-3*L+4*lam-lam*(1-lam*lam)) % P == 0


if __name__ == "__main__":
    phases = []
    for i in range(1, 11):
        d = pow(1+i*i, -1, P)
        phases.append(((1-i*i)*d % P, 2*i*d % P))
    matrices = [(1, 0, 0, 1), (0, 1, -1, 0), (3, 2, 8, 9), (-2, 4, 0, 4)]
    count = 0
    for Ax, Ay, b, axis in product(matrices, matrices, phases, (0, 1)):
        full_rank(Ax, Ay, b, axis)
        count += 1
    print(count, "rank-two determinant variations")
    count = 0
    for lam, c, (g, h), z in product((-4, -2, 2, 3), range(-5, 6), phases, range(-3, 4)):
        rank_one(lam, c, g, h, z)
        count += 1
    print(count, "rank-one curvature and elimination checks")
