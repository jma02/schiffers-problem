"""Symbolic checks for lower-bounds-on-a-hidden-wall.md. Needs sympy."""
import sympy as s
if not __debug__:
    raise RuntimeError("Use assertions")

# Check the divergence before and after imposing the equation.
x,y,a,b,k=s.symbols("x y a b k",real=True)
f=s.Function("f")(x,y)
g=s.Matrix([s.diff(f,x),s.diff(f,y)])
e=s.Matrix([a,b])
V=2*e.dot(g)*g-e*(g.dot(g)-k**2*f**2)
d=s.diff(V[0],x)+s.diff(V[1],y)
assert s.expand(d-2*e.dot(g)*(s.diff(f,x,2)+s.diff(f,y,2)+k**2*f))==0
n=s.Matrix([s.cos(x),s.sin(x)])
p=s.symbols("p",real=True)
assert s.trigsimp(n.dot(2*e.dot(p*n)*(p*n)-e*p**2*n.dot(n))-e.dot(n)*p**2)==0
print("Translation identity passed")

# Kernel mass, and the comparison on 0 <= t,y, t+y <= pi/2.
# In this range the displayed difference is nonnegative.
t=s.symbols("t", real=True)
H=s.cos(t)**2
assert s.integrate(H,(t,-s.pi/2,s.pi/2))==s.pi/2
assert s.integrate(H,(t,0,s.pi/2))==s.pi/4
assert s.trigsimp(s.cos(t)*s.cos(y)-s.cos(t+y)-s.sin(t)*s.sin(y))==0
print("Length kernel passed")

# M = outer+ plus inner-, also outer- plus inner+.
# For arbitrary symmetric inner contributions verify the total
# normalized outer mass using one nondiagonal invertible T.
T=s.Matrix([[2,1,0,0],[0,1,2,0],[0,0,1,1],[0,0,0,3]])
M=(T.T*T).inv()
def symmetric(prefix):
    B=s.Matrix(4,4,s.symbols(prefix+"0:16"))
    return B.T+B
P,Q=symmetric("a"),symmetric("b")
outer1,outer2=M-Q,M-P
def mass(H):
    return s.trace(T*H*T.T)
assert s.expand(mass(outer1)+mass(outer2)+mass(P+Q)-8)==0
assert s.expand(s.pi*(mass(outer1)+mass(outer2)-2)/2-3*s.pi
                +s.pi*mass(P+Q)/2)==0
print("Two-arc correction passed")
