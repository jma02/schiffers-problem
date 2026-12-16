"""Exact symbolic identities for variation-along-all-common-zero-arcs.md.

Run with Python and sympy. These checks concern algebra in the proof.
The nodal domain argument and the angular estimates are analytic.
"""
import sympy as s

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# b_l and a_l are complex. Here a_back denotes conjugate(a_{-l}).
b, a, a_back, J, Y = s.symbols("b a a_back J Y")
H1, H2 = J + s.I*Y, J - s.I*Y
A, D = b + a_back, (a - a_back)/2
assert s.expand(A*J+D*H1-((b+a)*H1+(b+a_back)*H2)/2) == 0
print("Fourier split passed")

# A real pair of coefficient coordinates has zero cross moment and
# second moment one in each entry on the chosen sphere. Verify the
# contribution of a single pair for arbitrary phase and scattering data.
x, y, r, u, v, g, h = s.symbols("x y r u v g h", real=True)
z = r*(x-s.I*y)
def second_moment(linear):
    return s.expand(sum(abs(s.diff(linear, q))**2 for q in [x,y]))

for n in range(4):
    inc = (u+s.I*v)*s.re(s.I**n*z)
    assert s.expand(second_moment(inc)-r**2*(u**2+v**2)) == 0
out = z*(g+s.I*h)
assert s.expand(second_moment(out)-2*r**2*(g**2+h**2)) == 0
print("Incident and outgoing moments passed")

# For vector (x,y,u,v) with derivative (X,Y,U,V), the squared speed
# in (1) dominates the squared speed of atan2(norm(pair2),norm(pair1)).
X,Y,U,V = s.symbols("X Y U V", real=True)
p, q = x**2+y**2, u**2+v**2
dp, dq = x*X+y*Y, u*U+v*V
length_num = (p+q)*(X**2+Y**2+U**2+V**2)-(dp+dq)**2
angle_num = (p*dq-q*dp)**2
remainder = (p+q)*(q*(x*Y-y*X)**2+p*(u*V-v*U)**2)
assert s.expand(p*q*length_num-angle_num-remainder) == 0
print("Two-wave variation inequality passed")
