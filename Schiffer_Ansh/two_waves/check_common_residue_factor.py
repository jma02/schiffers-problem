"""Integer polynomial checks for the multiplier 1-s^2+i*s."""
from itertools import product

def coeffs(a,b,c,d):
    # coefficients in ascending powers of the real parameter
    return a+b+d, c, -b-d, 0, d

def inverse(p):
    x,y,z,zero,t = p
    assert zero == 0
    return x+z,-z-t,y,t

for v in product(range(-3,4),repeat=4):
    p = coeffs(*v)
    assert inverse(p) == v
    for s in range(-2,3):
        u = 1-s*s+1j*s
        assert u != 0
        assert sum(b*s**j for j,b in enumerate(p)) == sum(
            a*b for a,b in zip(v,(1,u.real,u.imag,(u*u.conjugate()).real)))
# Im(conj(w)*(A*u + B*|u|^2)) with A and w nonzero.
for x,y,z,r,e,f in product(range(-2,3),repeat=6):
    if (x,y) == (0,0) or (z,r) == (0,0):
        continue
    A,w,B = complex(x,y),complex(z,r),complex(e,f)
    p = coeffs(0,(w.conjugate()*A).imag,(w.conjugate()*A).real,
               (w.conjugate()*B).imag)
    assert any(p)
    for s in (-2,0,3):
        u = 1-s*s+1j*s
        assert sum(b*s**j for j,b in enumerate(p)) == (
            w.conjugate()*(A*u+B*u*u.conjugate())).imag
print("Polynomial independence and exclusion of fixed rays passed.")
