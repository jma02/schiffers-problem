"""Numerical tests of the Green pairing and the weighted flux at k=1.
The outgoing corrections are chosen freely to test the identity with
nonzero flux. They are not counterexamples or physical Dirichlet data.
"""
import numpy as np
import mpmath as mp


def verify_flux(angle, q):
    N, R = 2048, 4.25
    phi = np.arange(N)*2*np.pi/N
    theta = np.array([np.cos(phi), np.sin(phi)])
    t = np.array([-np.sin(phi), np.cos(phi)])
    a, b = np.array([np.cos(angle), np.sin(angle)]), np.array([np.cos(angle), -np.sin(angle)])
    c = (a+b)/2
    ell = q@((a-b)/2)
    qr, qt, qc = q@theta, q@t, q@c
    w, wr, wt, wrr, wrt, far = [np.zeros(N, complex) for _ in range(6)]
    for j, v in [(-5, 2+1j), (-1, -2j), (0, 1.3), (3, -1+3j)]:
        m = abs(j)
        h = complex(mp.hankel1(m, R))
        hp = m/R*h-complex(mp.hankel1(m+1, R))
        hpp = -hp/R-(1-m*m/R**2)*h
        z = v*np.exp(1j*j*phi)
        w += z*h
        wr += z*hp
        wt += 1j*j*z*h
        wrr += z*hpp
        wrt += 1j*j*z*hp
        far += z*np.sqrt(2/np.pi)*np.exp(-1j*(np.pi*m/2+np.pi/4))
    U, Ur = w.copy(), wr.copy()
    X = qr*wr+qt*wt/R-1j*qc*w
    Xr = qr*wrr+qt*(wrt/R-wt/R**2)-1j*qc*wr
    for d, z in [(a, 2+.2j), (b, 1.3-1j)]:
        inc = z*np.exp(1j*R*(d@theta))
        dn = 1j*(d@theta)*inc
        U += inc
        Ur += dn
        X += 1j*(q@(d-c))*inc
        Xr += 1j*(q@(d-c))*dn
    flux = lambda u, r: R*np.mean((u.conj()*r).imag)
    actual = flux(X, Xr)-ell**2*flux(U, Ur)
    expected = np.mean(((qr-qc)**2-ell**2)*abs(far)**2)
    assert abs(actual-expected) < 2e-10
    if abs(ell) < 1e-10:
        assert expected > 0


def check_real_matrix():
    # Functions on a box vanish on the sides. A Fourier differentiation
    # test on a smooth periodic extension checks the integrated symmetry.
    for n in (2, 3, 4):
        t = 2*np.pi*np.arange(16)/16
        x = np.array(np.meshgrid(*([t]*n), indexing='ij'))
        u = np.prod(np.sin(x), axis=0)*(1+.2j*np.cos(np.sum(x, axis=0)))
        p = np.fft.fftn(u)
        grad = []
        for j in range(n):
            shape = [1]*n
            shape[j] = 16
            freq = np.fft.fftfreq(16, 1/16).reshape(shape)
            grad.append(np.fft.ifftn(1j*freq*p).ravel())
        gram = np.array(grad).conj()@np.array(grad).T/u.size
        assert np.max(np.abs(gram.imag)) < 1e-12
        assert np.min(np.linalg.eigvalsh(gram)) > 0


if __name__ == "__main__":
    for angle in (.2, .7, np.pi/2):
        for q in (np.array([1., 0.]), np.array([.7, 1.2])):
            verify_flux(angle, q)
    check_real_matrix()
    print("Directional flux identity and real positive gradient matrices passed")
