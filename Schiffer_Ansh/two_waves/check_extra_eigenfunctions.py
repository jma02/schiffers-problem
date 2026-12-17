"""Exact checks of derivative counts. The waves are algebraic examples only."""
from itertools import combinations
from sympy import Matrix, Rational, eye, diag, zeros


def check_waves(n):
    # The directions include the coordinate vectors and two-coordinate
    # Pythagorean directions. No two elements are antipodal.
    basis = [eye(n).row(i) for i in range(n)]
    directions = list(basis)
    for i, j in combinations(range(n), 2):
        directions.append((3*basis[i]+4*basis[j])/5)
    # Take the coefficients of U_a,U_b at frequency d to be d_1,-d_2.
    # Then q_a=e_2, q_b=e_1 give a derivative relation.
    waves = Matrix([[d[0], -d[1]] for d in directions])
    assert waves.rank() == 2
    base, poly, gradient = [], [], []
    for d in directions:
        assert d.dot(d) == 1
        h = d[0]*basis[1]-d[1]*basis[0]
        assert h.dot(d) == 0  # (x.h) exp(i d.x) solves Helmholtz
        row = (d[0]*d).row_join(-d[1]*d)
        base.append(row)
        poly.append(h)
        # Degree zero row of the derivatives of U_a,U_b,T.
        # Their common factors i can be removed by column scaling.
        gradient.append(row.row_join(h))
        # Degree one rows.
        for weight in h:
            gradient.append(zeros(1, 2*n).row_join(weight*d))
    joined = lambda rows: Matrix.vstack(*rows)
    assert joined(base).rank() == 2*n-1
    assert joined(poly).rank() == 2
    assert joined(gradient).rank() == 3*n-1
    print("dimension", n, "real derivative ranks before and after",
          2*joined(base).rank(), 2*joined(gradient).rank())


def check_quadratic():
    from sympy import I, symbols, Poly, expand, linear_eq_to_matrix
    # Even a nonreal linear divisor can be detected in a real Taylor
    # expansion at a point, before changing complex coordinates.
    x = symbols('x:5')
    a = x[2]+I*x[3]
    b = x[1]+2*I*x[3]
    c = x[0]-3*I*x[2]
    u = symbols('u:15')
    dot = lambda v: sum(s*t for s, t in zip(v, x))
    p = dot(u[:5])*c-dot(u[5:10])*b-a*dot(u[10:])
    # R_a Q_b - R_b Q_a = A H has precisely three free parameters.
    coeffs = Poly(expand(p), *x).coeffs()
    op, rhs = linear_eq_to_matrix(coeffs, u)
    assert op.rank() == 12 and rhs.is_zero_matrix
    y = symbols('y:5')
    s = symbols('s')
    lift = {x[j]: int(j == 0)+s*y[j] for j in range(5)}
    h = (1+x[2]+I*x[4])**3
    second = expand((a*h).subs(lift)).coeff(s, 2)
    assert expand(second-3*(y[2]+I*y[3])*(y[2]+I*y[4])) == 0
    print("Quadratic divisibility and three-parameter kernel passed")


def check_expansion(m):
    # On each direction pick a fixed tangent vector. We display its
    # scalar coefficient only. The zero-sum subspace has no single
    # entry and gives the smallest possible strict increase here.
    t = [Rational(i, 2*m) for i in range(m)]
    dx = diag(*[(1-x*x)/(1+x*x) for x in t])
    dy = diag(*[2*x/(1+x*x) for x in t])
    assert dx**2+dy**2 == eye(m)
    R = eye(m-1).col_join(-Matrix.ones(1, m-1))
    assert (dx*R).row_join(dy*R).rank() == R.rank()+1
    D = dx.inv()*dy
    for i in range(m):
        P = eye(m)
        for j in range(m):
            if i != j:
                P = P*(D-D[j, j]*eye(m))/(D[i, i]-D[j, j])
        assert P == eye(m).col(i)*eye(m).row(i)
    print("diagonal expansion and coordinate projections passed for", m)


if __name__ == "__main__":
    check_quadratic()
    for n in range(2, 7):
        check_waves(n)
    for m in range(2, 8):
        check_expansion(m)
