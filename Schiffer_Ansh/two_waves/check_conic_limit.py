"""Checks of the conic calculation in cubic-test-at-a-limiting-pair.md."""
import sympy as S

u, a, b = S.symbols("u a b", nonzero=True)
s, t = u-a, a*b/u-b
assert S.cancel(s*t+b*s+a*t) == 0
x = [s, t]
dx = [v.diff(u) for v in x]
area = S.Matrix(2, 2, lambda i, j: S.expand(x[i]*dx[j]).coeff(u, -1))
assert area == S.Matrix([[0, -a*b], [a*b, 0]])
print("The two opposite residues and the zero diagonal are correct")

# No nonzero homogeneous quadratic vanishes on a germ of this shifted conic.
powers = [s*s, s*t, t*t]
test = S.Matrix(3, 3, lambda i, j: S.expand(u**2*powers[j]).coeff(u, i))
assert S.factor(test.det()) != 0
print("Independence of the three quadratic restrictions verified")

# The symmetric first two slots turn the ordered integrals into x_i*x_j/2.
p, q, r, h, l, m = S.symbols("p q r h l m")
one_form = (p*s**2 + 2*q*s*t + r*t**2)*dx[0]/2 + (h*s**2 + 2*l*s*t + m*t**2)*dx[1]/2
P, Q, R = S.symbols("P Q R")
total = S.expand(one_form + (P*s**2 + Q*s*t + R*t**2).diff(u))
assert total.coeff(u, 2) == p/2
assert S.expand(total.coeff(u, -4)+m*(a*b)**3/2) == 0
print("Extreme Laurent powers isolate the cubic in the two null directions")

# After symmetry in all slots, divisible cubic terms really can cancel.
x1, x2, f, g = S.symbols("x1 x2 f g")
cubic = x1*x2*(f*x1+g*x2)
correction = (b*x1+a*x2)*(f*x1+g*x2)
assert S.cancel((cubic+correction).subs({x1:s, x2:t})) == 0
print("Divisibility allows cancellation with the lower-order quadratic")
