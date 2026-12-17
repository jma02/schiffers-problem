"""Coefficient checks for the one-wave extension. Requires sympy."""
import sympy as s
x, y, a, b, d, alpha, L, A, B, P, Q, R, S = s.symbols("x y a b d alpha L A B P Q R S", nonzero=True)
p = -alpha**2
def cut(g, n=4):
    return s.series(g,x,0,n).removeO().expand()
# T=1/x+b/a after the translation, so the second term vanishes.
T = 1/x+b/a
assert cut(a/T+b/T**2+d/T**3).coeff(x,2)==0
incident = alpha*d
kernel = cut((-p*(1/x-b))*(-3*d*x**4/(1-x*y)**4))
assert s.expand(incident-kernel.coeff(x,3)/alpha - 4*alpha*d)==0

def correction(x, a, b, d):
    return 2*alpha*a*x+(alpha*b+2*a)*x**2+(alpha*d+2*b+a*(6-p*a)/alpha)*x**3
D = 2*(A-B)
shifted = x/(1+L*x+D*x**2)
eq = cut((correction(x,A,P,R)-correction(shifted,B,Q,S))/alpha)
assert s.expand(eq.coeff(x,1)-D)==0
assert s.expand(eq.coeff(x,2)-P+Q-2*B*L-2*(A-B)/alpha)==0
g = eq.coeff(x,3).subs(B,A)
assert s.expand(g-R+S-2*L*Q+2*A*L**2-2*(P-Q+2*A*L)/alpha)==0

# A germ F vanishing to order n separates equal-tangent branches:
# the first difference is multiplied by n after normalization.
for n in range(1,9):
    for j in range(2,8):
        def f(t):
            return t**n*(1+t+3*t*t)
        assert s.expand(f(x+d*x**j)-f(x)).coeff(x,n-1+j)==n*d
print("First curvature perturbation, two sign equations and primitive jets passed.")
