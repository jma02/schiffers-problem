"""Deterministic checks for the incidence and intersection estimates."""
from itertools import product
from math import sqrt, sin, cos, pi, hypot

def cut(z,w):
    return z*min(1,abs(w)/abs(z)) if z else 0j

grid=[complex(a,b) for a,b in product(range(-2,3),repeat=2)]
for z,i,j in product(grid, (0,1),(0,1)):
    assert cut(i*z,j*z)==i*j*z
for z,w,t in product(grid,repeat=3):
    assert abs(cut(z,w)-cut(t,w))<=abs(z-t)+1e-12
    assert abs(cut(z,w)-cut(z,t))<=abs(w-t)+1e-12
for i in range(-200,201):
    a=i/200
    b=sqrt(1-a*a)
    assert hypot(1-abs(a),b)<=sqrt(2)*b+1e-12
    for j in range(-200,201):
        t=j/200
        d=abs(a-t)
        assert hypot(a-t,b-sqrt(1-t*t))**2 <= d*d+2*d+1e-12
for n in range(1,9):
    M=n*(2**n-1)
    for sigma in (1, .4, .015):
        step=2*pi/(M+1)
        sep=sigma*min(hypot(1-cos(j*step),sin(j*step)) for j in range(1,M+1))
        assert abs(sep-2*sigma*sin(pi/(M+1)))<1e-12
print("Projection, latitude and cap-packing checks passed.")
