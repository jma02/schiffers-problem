"""Algebra checks for two-prescribed-waves-and-short-analytic-boundary.md."""
import sympy as s

a, b, c, d = s.symbols("a b c d", real=True)
directions = s.Matrix([[a,b],[c,d]])
first = s.Matrix([[-b,a],[-d,c]])
second = s.Matrix([[b,a],[d,c]])
assert first.det() == directions.det()
assert second.det() == -directions.det()
assert first.subs({c:-a, d:-b}).det().expand() == 0
x, y, u, v = s.symbols("x y u v", real=True)
phase = (a-s.I*b)*(x+s.I*y)+(a+s.I*b)*(u+s.I*v)
assert s.expand(s.im(phase)-first.row(0).dot([x,y])-second.row(0).dot([u,v])) == 0
print("Both phase matrices and the antipodal rank failure verified.")

H, J, C = s.symbols("H J C", positive=True)
assert s.simplify(H/2+C**2*J/2-C*s.sqrt(H*J)-(s.sqrt(H)-C*s.sqrt(J))**2/2) == 0
print("Absorption in the height estimate verified.")

# Differentiate along the imaginary direction of the complexified arc.
r = s.symbols("r", real=True)
z = x+s.I*y + (a+s.I*b)*(s.I*r) + (c+s.I*d)*(s.I*r)**2
w = x-s.I*y + (a-s.I*b)*(s.I*r) + (c-s.I*d)*(s.I*r)**2
g = s.Function("g")
left = g(s.re(z), s.im(z))-g(s.re(w), -s.im(w))
target = 2*(-b*s.diff(g(x, y), x) + a*s.diff(g(x, y), y))
assert s.simplify(s.diff(left,r).subs(r,0)-target) == 0
print("Normal derivative sign and factor of two verified for arbitrary g.")
