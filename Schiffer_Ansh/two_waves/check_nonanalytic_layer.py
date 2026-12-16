"""Local identities for a-layer-following-a-smooth-nonanalytic-curve.md.
Symbolic checks only. The convergence and reflection arguments are analytic.
"""
from sympy import (I, conjugate, cos, diff, exp, Function, im, simplify,
                   symbols, tan)

z = symbols('z')
w = Function('w')(z)
# The derivatives in the numerator and denominator are partial derivatives.
Z, W = symbols("Z W")
R, U, V = [Function(name)(Z,W) for name in ('R','U','V')]
F = V.diff(Z)-R*U.diff(Z)
G = F.diff(Z)+w.diff(z)*F.diff(W)
G = G.subs({U.diff(Z,W): -U/4, V.diff(Z,W): -V/4})
# Substitute jets independently before imposing the Dirichlet data.
j1, j2, j11, j22 = symbols("j1 j2 j11 j22")
G = G.xreplace({U.diff(Z,2):j11, V.diff(Z,2):j22, U.diff(Z):j1,
                V.diff(Z):j2, U:0,V:0})
slope = (j22-R*j11-R.diff(Z)*j1)/(R.diff(W)*j1)
assert simplify(G.subs(w.diff(z),slope)) == 0
p,q,h,a,b,c,d = symbols("p q h a b c d", real=True)
inner = p+I*q
jump = im(conjugate(h*inner)*(a+I*b))-im(conjugate(h*inner)*h*(c+I*d))
assert simplify(jump-h*im(conjugate(inner)*(a+I*b-h*(c+I*d)))) == 0
print("Derivative quotient and normal current jump passed")

x,y,ell,mu,s = symbols("x y ell mu s",real=True)
f = Function('f')(x)
angle = ell*(y-f)/s
for sign in (1,-1,0):
    barrier = exp(sign*mu*x/s)*cos(angle)
    op = s**2*(diff(barrier,x,2)+diff(barrier,y,2)+barrier)/barrier
    expected = ((sign*mu)**2 - ell**2*(1+diff(f,x)**2)+s**2
                + ell*(2*sign*mu*diff(f,x)+s*diff(f,x,2))*tan(angle))
    assert simplify(op-expected) == 0
print("All three terms of the curved strip barrier passed")
