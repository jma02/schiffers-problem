"""Algebraic checks for the radial limit and the grid construction. Requires sympy."""
import sympy as s
r, alpha, u, v, m, b, area = s.symbols('r alpha u v m b area', positive=True)
for n in (3, 4, 5, 9, 18):
    # Here u is real and v is its derivative. Add two copies for a complex mode.
    boundary = alpha*((n-2)*r**(n-3)*u**2+2*r**(n-2)*u*v)
    energy = v**2*r**(n-1) + alpha*(alpha+n-2)*u**2*r**(n-3)
    assert s.expand(energy-boundary-r**(n-1)*(v-alpha*u/r)**2) == 0
    rho = (b**(2-n)+(n-2)*area/m)**s.Rational(-1,n-2)
    assert s.simplify((rho**(2-n)-b**(2-n))/(n-2)-area/m) == 0
    for j in (0, 1, 5, 50):
        # Bound the centrifugal term on r <= j by choosing l >= 2(j+1).
        for l in range(2*(j+1),2*(j+1)+20):
            assert 4*(l*(l+n-2)-j*j) >= l*(l+2*(n-2))
    for a, c in ((3,4),(5,12),(-3,4),(-5,12),(0,1)):
        length = s.sqrt(a*a+c*c)
        M = s.zeros(2,n)
        M[0,0] = 1
        M[1,0], M[1,1] = a/length, c/length
        assert M.rank() == 2 and len(M.nullspace()) == n-2
        for x, y in ((0,0),(1,0),(1,1),(s.Rational(1,3),s.Rational(-1,5))):
            target = s.Matrix([x,y])
            center = M.T*(M*M.T).inv()*target
            assert M*center == target
            assert all(center.dot(w)==0 for w in M.nullspace())
            assert s.simplify(center.dot(center)-x*x-((length*y-a*x)/c)**2) == 0
    M[1,0], M[1,1] = -1, 0
    assert M.rank() == 1
print("Square completion, high angular orders, grid energy and latitude intersections passed.")
