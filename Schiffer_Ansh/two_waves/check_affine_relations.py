"""Algebra and volume checks for the affine relation bound."""
import numpy as np
import sympy as sp

I = sp.I
B = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]),
     sp.diag(1, -1)]
L = sp.Matrix([[2, 1-I], [I, 3]])
A = [L.inv()*m*L for m in B]
z = sp.symbols("x y z", real=True)
for n in [2, 3]:
    Id = sp.eye(2)
    H = sp.zeros(2)
    for mask in range(1 << n):
        g = Id
        for j in range(n):
            if (mask >> j) & 1:
                g = (g*A[j]).applyfunc(sp.simplify)
        H += g.H*g
    H = H.applyfunc(sp.simplify)
    M = sum((A[j]*z[j] for j in range(n)), sp.zeros(2))
    r2 = sum(t*t for t in z[:n])
    assert sp.simplify((Id+M).det()-(1-r2)) == 0
    assert (M.H*H*M-r2*H).applyfunc(sp.simplify) == sp.zeros(2)
    for m in A[:n]:
        assert (m.H*H-H*m).applyfunc(sp.simplify) == sp.zeros(2)
    print("determinant and normal isometry, dimension", n)

# Check the one-direction Rellich constant for a two-component
# eigenfunction in the box (0,5*pi)^2 with eigenvalue one.
N = 256
t = np.arange(N)*np.pi/N
x, y = np.meshgrid(t, t, indexing="ij")
u = np.array([np.sin(3*x)*np.sin(4*y), np.sin(4*x)*np.sin(3*y)])
dx = np.array([3*np.cos(3*x)*np.sin(4*y), 4*np.cos(4*x)*np.sin(3*y)])/5
dy = np.array([4*np.sin(3*x)*np.cos(4*y), 3*np.sin(4*x)*np.cos(3*y)])/5
L0 = np.array(L.tolist(), dtype=complex)
metric = L0.conj().T@L0
def mass(f):
    w = f.reshape(2, -1)
    return (w.conj()*(metric@w)).sum().real/w.shape[1]
assert np.isclose(mass(dx)+mass(dy), mass(u))
assert np.isclose(2*mass(dx), mass(dx[:, 0, :]))
assert np.isclose(2*mass(dy), mass(dy[:, :, 0]))
assert 2*mass(dx) < 2*mass(u)
print("directional boundary integral and strict energy deficit passed")
