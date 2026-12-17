"""Check the finite algebra used in the analytic contact proof. Requires SymPy."""
from pathlib import Path
import runpy
import sympy as sp

x, eps, E, q = sp.symbols("x eps E q")
for s in (1, 2, 4):
    # D E = G E. Test both D^{-1} E and D^{-1}(a E^2).
    lam = x**s*(2+3*x)
    G = (1-x*lam.diff(x))/lam
    assert sp.cancel(x*lam.diff(x)+G*lam-1) == 0
    # Triangular inverse for n=2 on Laurent, with several pole shifts.
    for j in (0, -3, 2):
        h = sp.Rational(1, 3)
        b = 0
        target = x**j*(1-2*x+x**3)
        # Solve lam*(D+2G+h)b = lam*target by coefficient matching.
        for degree in range(j+s, j+s+9):
            residual = sp.expand(
                lam*(target-x*sp.diff(b,x)-h*b)-2*(1-x*lam.diff(x))*b)
            b += residual.coeff(x,degree)*x**degree/2
        residual = sp.expand(
            lam*(target-x*b.diff(x)-h*b)-2*(1-x*lam.diff(x))*b)
        assert all(residual.coeff(x,d) == 0 for d in range(j, j+s+9))
        assert (b-lam*target).expand().coeff(x,j+s) == -1

# Chart reversion Z=z+eps*d*E, dZ integration and evaluation at Z.
# Here E'=g E and p'+g*p=f, v'+2g*v=u for the first and second primitives.
d, d1, g, g1, f, f1, p, p1, p2, v, v1, u = sp.symbols(
    "d d1 g g1 f f1 p p1 p2 v v1 u")
D = lambda expr: sum(sp.diff(expr,a)*da for a,da in (
    (d,d1),(E,g*E),(p,p1),(p1,p2),(g,g1),(v,v1),(f,f1)))
Zprime = 1+eps*D(d*E)
axis_at_Z = eps*E*f+eps**2*(E**2*u+d*E*D(E*f))
primitive_at_Z = eps*E*p+eps**2*(E**2*v+d*E*D(E*p))
residual = sp.expand(D(primitive_at_Z)-axis_at_Z*Zprime)
identities = {p1:f-g*p, p2:f1-g1*p-g*(f-g*p), v1:u-2*g*v}
assert all(sp.expand(residual.coeff(eps,n).subs(identities)) == 0 for n in (1,2))

# Subtracting the shifted primitive of the leading remote displacement
# recovers the second displacement in the first coordinate.
c, c1, eta2 = sp.symbols("c c1 eta2")
direct = (c+eps*d*E*c1)*(eps*E+eps**2*E**2*eta2)
as_graph = eps*(c*E+eps*d*E*(E*c1+c*g*E))+eps**2*E**2*c*(eta2-d*g)
assert all(sp.expand(direct-as_graph).coeff(eps,n) == 0 for n in (1,2))

print("Singular inverse and change of parameter checks passed.")
runpy.run_path(str(Path(__file__).with_name("check_second_wall_displacement.py")))
