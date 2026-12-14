"""Exact algebra and finite geometric checks. Requires SymPy."""
from itertools import product
import sympy as s


def phases():
    T, x, y, k, a, b = s.symbols('T x y k a b', real=True)
    d = (3+4*s.I)/5
    w = a+s.I*b
    t = T+x+s.I*y
    for sign, sigma in product((-1, 1), repeat=2):
        z = sigma*d*t**2
        arg = sign*s.I*k*(s.conjugate(d)*z+d*w)/2
        assert s.expand(s.re(arg)).coeff(T) == -sign*k*sigma*y
        assert s.expand(s.im(arg)).coeff(T, 2) == sign*k*sigma/2
        assert s.simplify(s.im(s.conjugate(d)*z)-2*sigma*(T+x)*y) == 0
    # The mixed integral over a rectangle in z,w uses -k^2/4.
    z, w = s.symbols('z w')
    for sign in (-1, 1):
        u = s.exp(sign*s.I*k*(s.conjugate(d)*z+d*w)/2)
        assert s.simplify(s.diff(u, z, w)+k**2*u/4) == 0
    print("Both sectors, both incident signs and the mixed equation passed")


def disk_factor():
    # For radius R in (2r,3r), |u|<=r, |a|<R, bound the factor
    # R |u-a| / |R^2-conj(a)u| below by |Re(u-a)|/(4r).
    # Take r=1 by scaling.
    count = 0
    for R in [s.Rational(9, 4), s.Rational(5, 2), s.Rational(11, 4)]:
        for x, y, p, q in product(range(-2, 3), range(-2, 3),
                                  range(-5, 6), range(-5, 6)):
            if x*x+y*y > 4 or p*p+q*q >= 4*R**2:
                continue
            dsq = (4*R**2-p*x-q*y)**2 + (p*y-q*x)**2
            assert 256*R**2*((x-p)**2+(y-q)**2) >= (x-p)**2*dsq
            count += 1
    print("Disk factor comparisons", count)


def loop_rank():
    # Columns model independent turns about m separate components.
    # Each reflected loop may add a different constant down its column.
    for m in range(2, 10):
        diag = s.diag(*[2*j+1 for j in range(m)])
        shifts = s.Matrix(1, m, [(-1)**j*(j+2) for j in range(m)])
        L = diag + s.ones(m, 1)*shifts
        diff = s.eye(m)[:-1, :] - s.ones(m-1, 1)*s.eye(m)[-1:, :]
        assert diff*L == diff*diag and (diff*L).rank() == m-1
        assert L.rank() >= m-1
        # The loss of one column rank can occur in the matrix model.
        sharp = diag - s.ones(m, 1)*diag[:1, :]
        assert sharp.rank() == m-1
    print("Rank modulo constant windings and sharp matrix examples passed")


if __name__ == '__main__':
    phases()
    disk_factor()
    loop_rank()
