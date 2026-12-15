"""Algebra checks for convergence-when-all-derivative-ratios-agree.md."""
import sympy as s

j, h, k, l, p, b, c = s.symbols("j h k l p b c")
m2 = (1/(j+k)-1/(j+h))/(k-h)
m3 = m2 - (1/(j+l)-1/(j+h))/(l-h)
assert s.cancel(m2*(j+h)*(j+k)+1) == 0
assert s.cancel(m3*(j+h)*(j+k)*(j+l)-(k-l)) == 0
print("Euler multipliers for two and three integrations verified.")

# First two iterations of the transfer kernel at the diagonal.
# All later iterations vanish there even after one derivative.
z, w, u, v, y, a, q = s.symbols("z w u v y a q")
B = b+a*z+q*z**2
K0 = -p*(w-B)
K1 = -p*s.integrate(s.integrate(K0.subs({z: v, w: y}), (v, u, z)), (y, B, w))
K = K0+K1
assert s.expand(K.subs(u, z)-p*(B-w)) == 0
assert s.expand(s.diff(K, w).subs(u, z)+p) == 0
assert s.expand(s.diff(K, z).subs(u, z)-p*s.diff(B, z)-p**2*(w-B)**2/2) == 0
entry = (s.diff(K, z).subs({u: 0, z: 0, w: 0})
         +a*s.diff(K, w).subs({u: 0, z: 0, w: b}))
matrix = s.Matrix([[p*b, -p*c], [entry, p]])
assert s.expand(matrix.det()-p**2*b*(1+p*b*c/2)) == 0
print("Kernel derivatives and determinant verified.")

# Derivatives at v=1 for nonconstant q_i(z)/z**(h_i-1).
def weight(f, g):
    return (f.subs(z, z*v)/f-g.subs(z, z*v)/g)/(z*(s.diff(f,z)/f-s.diff(g,z)/g))


count = 0
for h1, h2, h3 in [(1,2,3), (1,3,6), (3,5,8), (5,3,1)]:
    f = z**(h1-1)*(1+2*z-3*z**2)
    g = z**(h2-1)*(1+z**2)
    r = z**(h3-1)*(1+5*z+z**3)
    W = weight(g, f)-weight(r, f)
    assert s.cancel(W.subs(v, 1)) == 0
    assert s.cancel(s.diff(W, v).subs(v, 1)) == 0
    assert s.cancel(s.diff(W, v, 2).subs(v, 1)).subs(z, 0) == h2-h3
    count += 1
print(count, "nonconstant triples verified, including reversed orders.")
