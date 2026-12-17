"""Independent checks for the support-plane and flux calculations."""
import numpy as np


def test_real_functional():
    # Columns span L. The two systems state that w.Im z=t.Re z
    # for z equal to a column and to i times a column.
    eye = np.eye(6)
    a, b, c, d = eye[:4]
    for u, v, t, expected in [
        (a+1j*b, 2j*(a+1j*b), b, True),
        (a+1j*b, c+1j*d, a-b+2*d, True),
        (a+1j*b, c+1j*b, a+c, True),
        (a+1j*b, c+1j*b, a-c, False),
        (a, b, a, False),
    ]:
        q = np.array([u, v])*(1-2j)
        eqs = np.concatenate([q, 1j*q])
        w = np.linalg.lstsq(eqs.imag, eqs.real@t, rcond=None)[0]
        assert bool(np.linalg.norm(eqs.imag@w-eqs.real@t) < 1e-10) == expected
        if expected:
            y = (2+4j)*q[0]+(1-5j)*q[1]
            assert abs(y.real@t-y.imag@w) < 1e-10


def test_degenerate_support():
    # The support of z= -x^4-y^2 above (x,y)=(0,0) has zero
    # curvature along x. Maximize z + eps*(4*x+2*y).
    for eps in (1e-3, 1e-6, 1e-12):
        x, y = eps**(1/3), eps
        normal = np.array([4*x**3, 2*y, 1])
        assert np.linalg.norm(normal-[4*eps, 2*eps, 1]) < 1e-14
    z = np.array([1., 0.])
    B = np.diag([0., 2.])
    assert z@B@z == 0 and np.linalg.norm(B@z) == 0


def test_flux():
    # Circle of radius R, t horizontal, H vertical. Choose a modulated
    # sine vanishing at both horizontal tips so that H is smooth.
    N = 1024
    phi = 2*np.pi*np.arange(N)/N
    freq = np.fft.fftfreq(N, 1/N)
    R = 2*np.pi
    c = np.sqrt(.75)
    x, y = R*np.cos(phi), R*np.sin(phi)
    P = np.exp(1j*c*y)*np.sin(.5*x)
    H = np.zeros(N, complex)
    good = abs(y)>1e-10
    H[good] = R*P[good]/y[good]
    ht = np.cos(phi)*H
    div = np.fft.ifft(1j*freq*np.fft.fft(ht))/R
    lhs = np.vdot(P, div-1j*c*H)/N
    dn = 1j*c*np.sin(phi)*P+.5*np.cos(phi)*np.exp(1j*c*y)*np.cos(.5*x)
    rhs = np.vdot(dn, P)/N
    assert abs(rhs) > .01
    assert abs(lhs-rhs) < 1e-11 and abs(lhs.imag) < 1e-11


if __name__ == "__main__":
    test_real_functional()
    test_degenerate_support()
    test_flux()
    print("Real functional, degenerate support and tangential flux checks passed")
