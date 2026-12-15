"""Coefficient and scale checks for isolated-contacts-and-analytic-continuation.md."""
import sympy as s

d = s.symbols("d", positive=True)
r = s.symbols("r", integer=True, positive=True)
c, k, g = s.symbols("c k g")
# On a disk x=d+rho*t the kernel q(y)/q(x) for q(x)=x**(h-1)
# has leading term 1. Test the integrated first variation on monomials.
u, t, eps, rho = s.symbols("u t eps rho")
count = 0
for h1, h2 in [(1,2), (3,5), (4,2), (6,9)]:
    for j in [0, 1, 4]:
        def obj(a):
            return ((1+eps*u)/(1+eps*t))**(a-1)
        difference = obj(h2)-obj(h1)
        assert difference.subs(eps, 0) == 0
        linear = s.diff(difference, eps).subs(eps, 0)
        got = s.integrate(linear*u**j, (u, 0, t))
        assert s.expand(got+(h2-h1)*t**(j+2)/((j+1)*(j+2))) == 0
        count += 1
print(count, "row differences verified through the first kernel correction.")

# Verify the exact dependence on the determinant and on the radius.
M = s.Matrix([[1, k], [1, k+g*d**r]])
assert s.simplify(M.det()-g*d**r) == 0
coeff = s.simplify((M.inv()*s.Matrix([rho, rho+rho*(d**r+rho/d)]))[1])
assert s.simplify(coeff-(rho+rho**2/d**(r+1))/g) == 0
for order in range(1, 17):
    radius = c*d**(order+1)
    gap = 2*order+1
    assert s.simplify(radius**2/d**(gap+1)) == c**2
    assert s.simplify(radius**2/d**gap) == c**2*d
print("Determinant loss and 16 odd-order scales verified.")
