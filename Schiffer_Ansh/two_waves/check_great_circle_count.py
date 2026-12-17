"""Finite checks for a uniform number of directions on any great circle.

Uses numpy and mpmath. The translation singular values are computed in the
actual unit-ball L2 norm in R^3. The argument for all data is analytic.
"""
import numpy as np
import mpmath as mp

mp.mp.dps = 125


def check_translation(m, spacing):
    d = [mp.matrix([mp.cos(j*spacing), mp.sin(j*spacing), 0]) for j in range(m)]
    y = mp.matrix([101, -503, 22])

    def ball_average(i, j):
        z = mp.norm(d[i]-d[j])
        if not z:
            return mp.mpf(1)
        return 3*(mp.sin(z)-z*mp.cos(z))/z**3

    # Gram matrix, orthonormalizing factor and translation in orthonormal coordinates.
    gram = mp.matrix([[ball_average(i, j) for j in range(m)] for i in range(m)])
    B = mp.cholesky(gram).T
    D = mp.diag([mp.exp(1j*mp.fdot(dj, y)) for dj in d])
    T = B*D*(B**-1)
    assert mp.norm(T*T.conjugate()-mp.eye(m)) < mp.mpf('1e-47')
    sigma = mp.svd(T, compute_uv=False)
    for j in range(m):
        assert abs(sigma[j]*sigma[m-1-j]-1) < mp.mpf('1e-40')
    assert abs(sigma[m//2]-1) < mp.mpf('1e-40')
    return float(mp.log10(sigma[0]))


def check_real_intersection():
    for q in range(1, 12):
        I = np.eye(q)
        J = np.block([[0*I, -I], [I, 0*I]])
        M = np.arange(1, (q+1)*2*q+1, dtype=float).reshape(2*q, q+1)
        W = np.linalg.qr(np.sin(M*np.sqrt(M)))[0]
        H = np.column_stack((W, J@W))
        assert 2*(q+1)-np.linalg.matrix_rank(H) >= 2
        a = np.linalg.svd(H, full_matrices=True)[2][-1]
        assert np.linalg.norm(H@a) < 1e-12
        v = W @ a[:q+1]
        assert np.linalg.norm(v) > 0.6
        assert np.linalg.norm(J@v-W@a[q+1:]) < 1e-12
    print("Real intersections verified for dimensions 2 through 22")


def check_support():
    for tau in [1e-10, 0.12, 0.53, 0.993, 1.0]:
        e = np.array([1., 0., 0.])
        c = np.sqrt(1-tau*tau)*np.array([0., 1., 0.])
        v = np.array([0., 0., 1.])
        for d in (c-tau*e, c+tau*e):
            assert abs(np.linalg.norm(d)-1) < 1e-14 and d@v == 0
        for t in (-1e12, -1., 0., 50., 1e11):
            C, S = np.cos(tau*t), np.sin(tau*t)
            M = np.array([[C, S/tau], [-tau*S, C]])
            assert np.linalg.norm(M[:, 0]) <= 2
            assert np.linalg.norm(M[:, 1]) <= 1+min(abs(t), 1/tau)
            for A, B in [(1, 0), (0, 1), (0.6j, 0.8)]:
                h, hp = M@np.array([A, B])
                assert 2*abs(h)+(1+min(abs(t), 1/tau))*abs(hp) >= 1-1e-12
    print("Two-wave translation and tangent geometry verified")


def check_outgoing():
    y = np.array([0.3, 1.5, -2.])
    theta = np.array([2., 3., -6.])/7.
    for r in (20., 80., 320., 1280., 5120.):
        z = r*theta-y
        t = np.linalg.norm(z)
        G = np.exp(1j*t)/(4*np.pi*t)
        grad = (1j-1/t)*G*z/t
        assert r*r*np.linalg.norm(grad-1j*theta*G) < 1
    print("Three-dimensional derivative remainder verified")


if __name__ == "__main__":
    for m in [1, 3, 5, 7]:
        for spacing in [mp.mpf('0.4'), mp.mpf('0.001'), mp.mpf('0.000001')]:
            largest = check_translation(m, spacing)
            print(f"{m} waves at spacing {float(spacing):g}: log10 maximum = {largest:.3f}")
    check_real_intersection()
    check_support()
    check_outgoing()
