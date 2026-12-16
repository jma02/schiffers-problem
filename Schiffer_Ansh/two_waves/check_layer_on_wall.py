"""Local calculations accompanying when-the-layer-collapses-onto-the-wall.md.
Uses SymPy. These checks do not verify the compactness or limiting arguments.
"""
from sympy import (Function, Matrix, cos, diff, exp, integrate, simplify,
                   sin, symbols, tan)

# Test (8) through the wall y=0 with v=b sin(y).
# The test and first derivative vanish at both outer endpoints.
x,y,ell,mu,s = symbols("x y ell mu s",real=True)
test = (1-y**2)**2*(1+y/3)
adjoint = test+diff(test,y,2)
inner = integrate(sin(y)*adjoint,(y,-1,0))
outer = integrate(sin(y)*adjoint,(y,0,1))
for b in [-3,1,7]:
    assert simplify(-b*inner-b*test.subs(y,0)) == 0
    for sign in [-1,1]:
        assert simplify(max(sign*b,0)*outer-
                        max(sign*b,0)*test.subs(y,0)) == 0
print("Signs of interior and truncated exterior measures passed")

f = Function('f')(x)
angle = ell*(y-f)/s
for sign in (1,-1):
    barrier = exp(sign*mu*x/s)*cos(angle)
    op = s**2*(diff(barrier,x,2)+diff(barrier,y,2)+barrier)/barrier
    expected = (mu**2 - ell**2*(1+diff(f,x)**2)+s**2
                + ell*(2*sign*mu*diff(f,x)+s*diff(f,x,2))*tan(angle))
    assert simplify(op-expected) == 0
print("Both lateral barriers passed")

# In coefficient m+l of bar(Q)G-Q bar(G) the terms with index
# below l use strictly higher orders of the disk column.
for top in range(12):
    for m in (64,65):
        assert all(m+top-j>m for j in range(-top,top))
parity = Matrix([[1,-(-1)**m] for m in (64,65)])
assert parity.det()==2
print("Parity elimination and order shifts passed")
