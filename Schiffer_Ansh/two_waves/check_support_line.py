"""Checks for one-wave-against-all-convex-planar-rivals.md.

The numerical test computes the projected support-line trace from the
exact disk series, including at test points lying inside the disk.
Requires numpy and mpmath.
"""
from math import sqrt, pi, sin, cos, atan2, ceil, log2
import numpy as np
import mpmath as mp


def geometry():
    count = 0
    for theta in (-.65, -.2, .1, .7):
        alpha, beta = sin(theta), cos(theta)
        d = np.array([alpha, -beta])
        r = np.array([alpha, beta])
        tangent = np.array([1., 0.])
        normal = np.array([0., 1.])
        for frame in (-.27, 0., .23):
            T = np.array([cos(frame), -sin(frame)])
            n = np.array([sin(frame), cos(frame)])
            xi, gamma = T@r, n@r
            assert gamma > 0 and abs(xi*xi+gamma*gamma-1) < 1.e-14
            omega1 = T-xi*n/gamma
            omega2 = -n/gamma**3
            for kap in (.35, 1., 2.2):
                for b in (-1., -.6, -.3, 0., .2):
                    v = beta*b/kap
                    # p''=-kap*n at the true wall, r is the outgoing direction.
                    ss = (d-r)@(-kap*normal)
                    sx = -tangent@omega1
                    xx = v*r@omega2
                    det = ss*xx-sx*sx
                    ratio = 1+2*kap*v/beta
                    assert abs(det+(beta/gamma)**2*ratio) < 1.e-13
                    amp = (-1j)/(4*pi)*(-2j*beta/gamma)*2*pi/sqrt(abs(det))
                    assert abs(amp+1/sqrt(abs(ratio))) < 1.e-13
                    curvature = kap/ratio
                    vdot = 2*v*alpha*curvature/beta
                    dr = 2*curvature*(beta*tangent-alpha*normal)
                    dq = curvature/kap*tangent+vdot*r+v*dr
                    assert np.linalg.norm(dq-tangent) < 2.e-14
                    if b == -1.:
                        assert curvature < 0 and abs(amp+1) < 1.e-13
                    count += 1
    print("Hessian, stationary constant and curvature checks:", count)


def disk_coefficients(k):
    last = k+ceil(14*k**(1/3))+25
    # J is evaluated backwards, Y forwards, using long starting tails.
    J = np.zeros(last+201)
    J[-2] = 1.
    for n in range(len(J)-2, 0, -1):
        J[n-1] = (2*n/k)*J[n]-J[n+1]
    J /= J[0]+2*sum(J[2::2])
    Y = np.empty(last+1)
    Y[:2] = [float(mp.bessely(n, k)) for n in (0, 1)]
    for n in range(1, last):
        Y[n+1] = (2*n/k)*Y[n]-Y[n-1]
    assert abs(J[0]-float(mp.besselj(0, k))) < 1.e-12
    theta = np.arange(16*k)*(2*pi/(16*k))
    reference = np.mean(np.cos(k*(theta-np.sin(theta))))
    assert abs(J[k]-reference) < 1.e-12
    c = J[:last+1]/(J[:last+1]+1j*Y)
    assert max(abs(c[-12:])) < 1.e-25
    return c


def disk():
    # d=(alpha,-beta), central reflected source (0,1).
    # q = (0,1)+v*(alpha,beta), in a parallel line used in (10).
    for k in (128, 256, 512, 1024, 2048, 4096):
        c = disk_coefficients(k)
        N = 2**ceil(log2(32*k))
        angles = 2*pi*np.arange(N)/N
        modes = np.arange(len(c))
        worst = 0.
        for alpha in (0., .36):
            beta = sqrt(1-alpha**2)
            incident = atan2(-beta, alpha)
            out = atan2(beta, alpha)
            # Smooth cutoff around the reflected direction away from grazing.
            w = (abs(angles-out)-.35)/.45
            chi = np.ones(N)
            chi[w >= 1.] = 0.
            I = (w > 0.) & (w < 1.)
            z = w[I]
            chi[I] = .5*(1+np.tanh(.5/z-.5/(1-z)))
            data = np.zeros(N, dtype=complex)
            data[modes] = c*np.exp(-1j*incident*modes)
            data[-modes[1:]] = c[1:]*np.exp(1j*incident*modes[1:])
            spectrum = N*np.fft.ifft(data)
            for v in (-.12, 0., .25):
                dot = (alpha*v)*np.cos(angles)+(1+beta*v)*np.sin(angles)
                # Transform of q_D is -4i times the disk series.
                # dxi/gamma gives angular measure on the outgoing semicircle.
                scattered = -2*np.mean(chi*spectrum*np.exp(1j*k*dot))
                expected = -np.exp(1j*k*(-beta+v))/sqrt(1+2*v/beta)
                worst = max(worst, abs(scattered-expected))
        print("Disk k=%d max complex error %.4g, k times error %.5g"
              % (k, worst, k*worst))
        assert worst < .1
        if k >= 512:
            assert k*worst < 1.


if __name__ == "__main__":
    geometry()
    disk()
