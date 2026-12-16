"""Local order formula for four planar solutions. Requires numpy and sympy."""
import sympy as S
import numpy as np

n,l,h,s,t,c,d = S.symbols("n l h s t c d", real=True)
m = S.diag(n,n,l,h)
Y = S.Matrix([1,0,s,t])
Z = S.Matrix([0,n,l*c,h*d])
D = S.Matrix.hstack(Y,m*Y,Z,m**2*Y-S.I*m*Z)
assert S.expand(D.det()+n*(l-n)*(h-n)*((h-l)*s*t-S.I*(h*s*d-l*c*t))) == 0
print("Repeated order reduction passed")

# Use real or imaginary parts of polynomials in z as harmonic solutions.
# Each row is a list of (order, coefficient) for the imaginary part.
# These finite numerical tests exercise the index, including its sign.
def try_case(rows, radius=0.063, skip_axes=False):
    a,b,c,d=sorted(min(m for m,_ in row) for row in rows)
    goal=b-a+d-c-2
    angles=(np.arange(65536)+0.379)*2*np.pi/65536
    z=radius*np.exp(1j*angles)
    def col(j):
        def term(m,x):
            return x*np.prod([m-l for l in range(j)])*z**(m-j)
        return np.array([sum(term(m,x) for m,x in row) for row in rows])
    f,g,k=col(0),col(1),col(2)
    A=np.stack([f.imag,g.imag,g.real,k.imag-1j*k.real],axis=-1)
    Q=np.linalg.det(A.transpose(1,0,2))
    if skip_axes:
        # Remove only small neighborhoods of known zero curves.
        Q=Q[(abs(np.sin(angles))>0.03) & (abs(np.cos(angles))>0.03)]
    changes=np.angle(np.roll(Q,-1)/Q)
    assert np.max(abs(changes)) < 1.5, (a,b,c,d,np.max(abs(changes)))
    number=sum(changes)/(2*np.pi)
    print((a,b,c,d),"index",round(number,6),"predicted",goal)
    assert abs(number-goal)<1.e-7

def pure(orders, phases, **kw):
    try_case([[(m,s)] for m,s in zip(orders,phases)],**kw)

for m in [(1,2,4,6),(0,1,2,6),(0,2,3,7),(2,3,5,8)]:
    pure(m,[1j,0.3+1j,1+0.35j,1+1.1j])
for m in [(0,1,4,4),(0,3,3,5),(1,1,4,5),(2,2,3,3),(1,1,3,3),
          (2,3,4,4),(1,3,3,6),(0,2,4,4)]:
    pure(m,[1j,1,1j,0.7+0.31j])
# Common rays in the two residual orders and triple leading zeros.
for m in ((1,1,2,4),(0,1,2,4),(1,2,4,4)):
    rows=[[(a,x),(a+1,(j+1)**2+1j*(j+1))] for j,(a,x)
          in enumerate(zip(m,[1j,1,1,1] if m[2]!=m[3] else [1,1,1,1j]))]
    for r in (0.012,0.006):
        try_case(rows,r)
# Entire rank loss curves with all four fields vanishing, and without.
pure([2,4,6,8],[1,1,1,1],skip_axes=True)
pure([0,2,4,6],[1j,1j,1j,1j],skip_axes=True)
pure([1,1,2,4],[1j,1,1,1],skip_axes=True)
print("Interior index checks passed")
