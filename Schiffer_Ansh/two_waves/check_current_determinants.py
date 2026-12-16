"""Checks for fifteen-current-determinants.md. Requires SymPy."""
from itertools import combinations
from math import sin, cos, pi
from sympy import (symbols, Matrix, I, expand, zeros, Rational as Q,
                   eye, diag)


def cofactors():
    f = Matrix(symbols("f0:4"))
    g = Matrix(symbols("g0:4"))
    h = Matrix(symbols("h0:4"))
    M = f.row_join(g).row_join(h)
    N = [M.row_join(eye(4)[:, j]).det() for j in range(4)]
    pairs = list(combinations(range(4), 2))
    def current(i, j):
        return Matrix([f[i]*u[j]-f[j]*u[i] for u in (g, h)])
    # Compute every row expressing a determinant using N_i f_j.
    rows = []
    for left, right in combinations(pairs, 2):
        i, j = left
        a, b = right
        det = current(i, j).row_join(current(a, b)).det()
        row = zeros(4)
        if len(set(left+right)) == 4:
            sign = (-1)**(j-1)  # left contains index 0
            row[i, i] = row[j, j] = sign
        else:
            t = next(iter(set(left).intersection(right)))
            missing = next(iter(set(range(4))-set(left+right)))
            row[missing, t] = 1 if expand(det-N[missing]*f[t]) == 0 else -1
        assert expand(det-(Matrix([N])*row*f)[0]) == 0
        rows.append(list(row))
    assert Matrix(rows+[list(eye(4))]).rank() == 16
    print("15 determinant identities, full rank modulo the scalar matrix")


def transverse():
    u, v, c, cb, d, db, p, q, a, b = symbols("u v c cb d db p q a b")
    lam, mu = symbols("lam mu")
    # Complex coordinates (u,v,bar u,bar v), complexified real bilinear form.
    B = Matrix([[I*lam, c, 0, d], [cb, I*mu, d, 0],
                [0, db, -I*lam, cb], [db, 0, c, -I*mu]])
    form = zeros(4)
    form[0, 2] = form[2, 0] = 1
    form[1, 3] = form[3, 1] = -1
    assert B.T*form+form*B == zeros(4)
    f = Matrix([u, v, 1/u, 1/v])
    g = diag(I, 0, -I, 0)*f
    h = diag(0, I, 0, -I)*f
    out = Matrix([a, b, 0, 0])
    base = [f, g, h, B*f]
    var = [out, I*p*out, I*q*out, B*out]
    def det(cols):
        return Matrix.hstack(*cols).det(method="domain-ge")
    delta = sum(det(base[:j]+[var[j]]+base[j+1:]) for j in range(4))
    norm = det([f, g, h, Matrix([u, 0, 0, 0])])
    adj = expand(-delta/norm)
    assert expand(adj.coeff(u, -2).coeff(v, 1)-a*c*(1+p-q)/2) == 0
    assert expand(adj.coeff(u, -2).coeff(v, -1)-a*d*(1+p+q)/2) == 0
    rem = adj.subs({c: 0, cb: 0, d: 0, db: 0})
    assert expand(rem.coeff(u, -1)-I*a*((p-1)*lam+q*mu)) == 0
    print("two mixed Fourier coefficients and the two rotations")


def opposite():
    t, k, a, b, g, h, u, v, s = symbols("t k a b g h u v s")
    p = Matrix([a, b])
    dp = Matrix([g, h])
    first = Matrix(symbols("first0:2"))
    x, xp = Matrix([t, 1/t]), Matrix([I*t, -I/t])
    y = Matrix([u, v])
    nil = zeros(2, 1)
    # s=1/r after removing r^(-sigma) exp(ir) from each radiation term.
    # The first correction is free. Its contribution to order s must cancel.
    rad = p+s*first
    rad_x = s*dp
    rad_r = I*rad-s*(Q(1, 2)*p+k*dp)
    cols = (x.col_join(rad), xp.col_join(rad_x),
            nil.col_join(rad_r), y.col_join(nil))
    val = expand(Matrix.hstack(*cols).det(method="domain-ge"))
    assert val.coeff(s, 0) == 0
    expected = I*(a*h-b*g)*((k-1)*t*v+(k+1)*u/t)
    assert expand(val.coeff(s, 1)-expected) == 0
    print("opposite-direction angular coefficient and cancellation of correction")


def square():
    # Four Dirichlet eigenfunctions on the square, k^2=65.
    # The two streams have equal values at x and pi-x by reflection.
    def pair(m, n, x, y):
        f, g = sin(m*x)*sin(n*y), sin(n*x)*sin(m*y)
        jx = f*n*cos(n*x)*sin(m*y)-g*m*cos(m*x)*sin(n*y)
        jy = f*m*sin(n*x)*cos(m*y)-g*n*sin(m*x)*cos(n*y)
        integ = .5*(sin((m-n)*x)/(m-n)-sin((m+n)*x)/(m+n))
        S = -integ*(m*sin(n*y)*cos(m*y)-n*sin(m*y)*cos(n*y))
        return S, -jy, jx

    def readings(x, y):
        s, sx, sy = pair(1, 8, x, y)
        t, tx, ty = pair(4, 7, x, y)
        return s, t, sx*ty-sy*tx

    vals = []
    for i in range(1, 68):
        for j in range(1, 68):
            x, y = i*pi/68, j*pi/68
            s, t, d = readings(x, y)
            a, b, e = readings(pi-x, y)
            assert max(abs(s-a), abs(t-b), abs(d+e)) < 1.e-10
            vals.append((1+s*s+t*t)*d)
    assert max(vals) > 1 and min(vals) < -1
    assert abs(sum(vals)/len(vals)) < 1.e-11
    print("square eigenfunctions, paired stream readings and weighted signed sum")


def square_rank():
    # Clear the common nonzero factors of i and 2. Evaluate Laurent
    # polynomials in exp(ix), exp(iy) modulo 1009, using nonzero arguments.
    p = 1009
    def pair(a, b):
        return (pow(a, b, p)-pow(a, -b, p), pow(a, b, p)+pow(a, -b, p))
    def row(x, y):
        table = []
        for m, n in ((1, 8), (8, 1), (4, 7), (7, 4)):
            u, ux = pair(x, m)
            v, vy = pair(y, n)
            table.append((u*v, m*ux*v, n*u*vy))
        j = [(f*gx-g*fx, f*gy-g*fy)
             for (f, fx, fy), (g, gx, gy) in combinations(table, 2)]
        return [(a*d-b*c) % p for (a, b), (c, d) in combinations(j, 2)]
    mat = Matrix([row(i, i*i+1) for i in range(2, 17)])
    mod_det = mat.det(method="domain-ge") % p
    print("square Laurent evaluation determinant modulo", p, "=", mod_det)
    assert mod_det != 0


if __name__ == "__main__":
    cofactors()
    transverse()
    opposite()
    square()
    square_rank()
