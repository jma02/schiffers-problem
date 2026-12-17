"""Cross-check the repeated zero argument and the angular cutoff. Requires sympy."""
from sympy import symbols, diff, Function, simplify, factorial, Rational

x,y,z,a,b,p,c = symbols("x y z a b p c", real=True)
root = Function("root")(x,y)
coeff = Function("coeff")(x,y)
def lap(g):
    return diff(g,x,2)+diff(g,y,2)
def angular(u):
    return (1-z*z)*diff(u,z,2)-(p-1)*z*diff(u,z)
def at(g):
    return g.subs(z,root)
for m in range(2,10):
    u = coeff*(z-root)**m/factorial(m) + b*(z-root)**(m+1)/factorial(m+1)
    w = diff(u,z,m-2)
    assert simplify(at(lap(w))-coeff*(diff(root,x)**2+diff(root,y)**2)) == 0
    assert simplify(at(diff(angular(u),z,m-2))-(1-root**2)*coeff) == 0
    for t in (x,y):
        assert simplify(at(diff(w,t,z))+coeff*diff(root,t)) == 0
for m in range(1,11):
    u = a*(z-c)**m/factorial(m) + b*(z-c)**(m+1)/factorial(m+1)
    for end in (-1,1):
        val = diff(angular(u),z,m-1).subs(z,end).subs(c,end)
        assert simplify(val+(2*m+p-3)*end*a)==0
for d in (2,3,4,11):
    for L in (Rational(2,3),2,17,121):
        l = int(L)+1
        assert l*(l+d-2)/L**2 > 1
print("Two-variable chain rule, interior and endpoint orders, and energy bound passed.")
