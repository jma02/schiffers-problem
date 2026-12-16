"""Checks for fixed-ball-two-wave-construction.md. Needs SymPy, mpmath."""
import mpmath as mp
import sympy as s


def disk_test():
    mp.mp.dps = 55
    errors = []
    for m in [mp.mpf("0.2"), mp.mpf("0.02"), mp.mpf("0.002")]:
        t = mp.exp(-2*mp.pi/m)
        coef = -mp.besselj(0, t)/mp.hankel1(0, t)
        errors.append(abs(coef + 1j*m/4)/m**2)
        assert abs(coef + 1j*m/4) < m*m/10
    print("monopole error/m^2", *(mp.nstr(v, 8) for v in errors))


def feedback_test():
    # Outgoing coordinates dual to the regular ones for the bilinear bracket.
    T = s.Matrix([[1, 3, 0, 1], [3, 2, 1, 0],
                  [0, 1, 5, 2], [1, 0, 2, 1]])/50
    A = s.diag(1, 2, 3, 4)
    B = s.diag(1, 2, -1, -3)
    U = s.eye(4)
    sol = lambda S: (U-S*T).inv()*S
    D = sol(A)-sol(B)
    assert D == D.T
    assert D == (U-A*T).inv()*(A-B)*(U-T*B).inv()
    p = s.Matrix([1, 2*s.I, 0, 0])
    w = A*p
    v = p-T*w
    assert D*v == s.zeros(4, 1)
    assert sol(A)*v == w == sol(B)*v
    h = s.Matrix([1, s.I, 2, 3])
    delta = s.Symbol("delta")
    trial = v+delta*h
    assert s.expand((trial.T*D*trial)[0]-delta**2*(h.T*D*h)[0]) == 0
    assert (h.T*D*h)[0] != 0
    E = s.diag(1, -1, 2, 2)
    val = s.expand((trial.T*(D+delta**3*E)*trial)[0])
    assert s.expand(val.coeff(delta, 2) - (h.T*D*h)[0]) == 0
    print("symmetric returns and self measurement ok")


def observations():
    # The two extra directions use complex bilinear (not Hermitian) data.
    rows = s.Matrix([[1, 0, 0, 2, 0, 0], [0, 1, 1, 0, 0, 0]])
    C = s.diag(1, 1, 2, 2, 1, 1)
    u, v = s.eye(6)[:, 4], s.eye(6)[:, 5]
    h = u+s.I*v
    assert rows*C*h == s.zeros(2, 1)
    assert (h.T*C*h)[0] == 0 and C*h != s.zeros(6, 1)
    assert (rows*C).col_join(2*h.T*C).rank() == 3
    # Translating two continuous densities separates their span from
    # a prescribed finite family. Example using four Fourier modes.
    mp.mp.dps = 45
    t = mp.mpf("0.75")
    mat = mp.matrix(4, 2)
    for n in range(4):
        for j in range(2):
            mat[n, j] = (-1j)**(n-j)*mp.besselj(n-j, t)
    assert abs(mp.det(mat[2:4, :])) > mp.mpf("1e-5")
    print("independent first derivatives at the null vector ok")


if __name__ == "__main__":
    disk_test()
    feedback_test()
    observations()
