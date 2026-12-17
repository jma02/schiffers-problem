"""Exact algebra checks for the prescribed coincidence."""
import sympy as s

t,A,B,u,v,w = s.symbols("t A B u v w")
delta = A*t+B*t**2
p1 = v/A
p2 = 2*(w-B*p1)/A**2
jet = s.expand(u+p1*delta+p2*delta**2/2)
assert [s.simplify(jet.coeff(t,i)) for i in range(3)] == [u,v,w]
K = s.symbols("K",positive=True)
shift = (1+s.I)*s.pi/K
U = [0,0,0]
V = [1,2,1]
W = [0,0,-shift/3]
area = sum(V[i]*U[i+1]-V[i+1]*U[i] for i in range(2))
assert V[0] != V[1] and V[2] == V[0]
assert s.simplify((3*(W[0]-W[2])-area)/V[0]-shift) == 0
assert U[0] == U[2]
assert 0 < abs(shift)*K < 4*s.pi
print("Jet inversion, displacement and strict band bound passed.")
