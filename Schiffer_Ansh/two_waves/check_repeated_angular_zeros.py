"""Check radial and angular differentiations. Requires sympy."""
import sympy as s
r,z,n,L = s.symbols("r z n L", positive=True)
u,h = [s.Function(x)(r) for x in ("u","h")]
p = r**(n-1)*h**2
q = s.diff(r**(n-1)*s.diff(h,r),r)/h
def dt(x):
    return p*s.diff(x,r)
lhs = dt(dt(u/h)) + p**2*(1-L/r**2)*u/h
rhs = p*h*(s.diff(r**(n-1)*s.diff(u,r),r)
           - (q+L*r**(n-3)-r**(n-1))*u)
assert s.simplify(lhs-rhs) == 0
a,b,c = s.symbols('a b c')
def angular(y):
    return (1-z*z)*s.diff(y,z,2)-(n-1)*z*s.diff(y,z)
for m in range(1,16):
    y = a*(z-c)**m/s.factorial(m)+b*(z-c)**(m+1)/s.factorial(m+1)
    if m > 1:
        value = s.diff(angular(y),z,m-2).subs(z,c)
        assert s.simplify(value-(1-c*c)*a) == 0
    value = s.diff(angular(y),z,m-1).subs(z,c)
    for end in (-1,1):
        assert s.simplify(value.subs(c,end)+(2*m+n-3)*end*a) == 0
print("Radial identity and angular multiplicities through order 15 passed.")
