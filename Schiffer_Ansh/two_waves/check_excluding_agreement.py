"""Algebra checks for excluding-agreement-to-every-order.md (SymPy)."""
import sympy as s

x, v, d, h1, h2, j, m = s.symbols("x v d h1 h2 j m")
p, b, U, q, B1, Q, a, H, delta = s.symbols("p b U q B1 Q a H delta")

# Equation (9). The zero at the moved endpoint has derivative -U*q/B1.
remote = H-U*q*delta/B1 + a*delta**2
G = q*U*delta/(Q*B1)
assert s.cancel(Q*(H/Q-G)-remote+a*delta**2) == 0

# Equation (7). Balance integral and Taylor errors at scale ell.
# For derivative i, both terms have exponent 1-(i+1)/6 in A.
for i in range(3):
    exponent = 1-s.Rational(i+1, 6)
    assert exponent == s.Rational(5-i, 6)
    assert 2*exponent >= 1

# A general monomial in an endpoint-zero kernel has a factor 1-v.
# After two differentiations of the integral there is no factor growing
# with input degree d, unlike a monomial without the endpoint factor.
def euler(degree):
    return (degree+h1)*(degree+h2)/(h1-h2)


assert s.cancel(euler(d)*(1/(d+h2)-1/(d+h1))) == 1
good = euler(d+m+1)*(1/(d+j+1)-1/(d+j+2))
bad = euler(d+m+1)/(d+j+1)
assert s.limit(good, d, s.oo) == 1/(h1-h2)
assert s.limit(bad/d, d, s.oo) == 1/(h1-h2)
print("Displacement sign, interpolation powers, and Euler inversion verified.")

# Check by integrating and differentiating polynomials in x and v.
def D(f):
    return x*s.diff(f, x)


def transfer(L):
    return (D(L)-s.diff(v*L, v)).expand()


g = x**4 + 5*x**6 - x**13
kernels = [(1-v)*(1+x*v+v**2*x**2), v**3*(v**2-1)*(1+x+x*v)]
for L in kernels:
    assert L.subs(v, 1) == 0
    val = s.integrate(L*g.subs(x, v*x), (v, 0, 1))
    second = transfer(L).subs(v, 1)*g
    second += s.integrate(transfer(transfer(L))*g.subs(x, v*x), (v, 0, 1))
    assert s.expand(D(D(val))-second) == 0
print("Twice-differentiated remainder verified for two variable kernels.")
