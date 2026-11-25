"""Numerical physics check of the second centered optical root for a soft spheroid."""

import numpy as np
from numpy.polynomial.legendre import leggauss


Z = np.array([0., 0., 1.])
X = np.array([1., 0., 0.])
Y = np.array([0., 1., 0.])
D = 0.8*X + 0.6*Z


def ring(mu, angle, e=Z, u=X):
    return (mu[:, None, None]*e + np.sqrt(1-mu**2)[:, None, None]
            *(np.cos(angle)[None, :, None]*u + np.sin(angle)[None, :, None]*Y))


def source_solution(k, order, axial_radius):
    """Ring collocation, with interior point sources and discrete azimuthal FFT."""
    mu, _ = leggauss(order)
    angles = 2*np.pi*np.arange(2*order)/(2*order)
    wall = ring(mu, angles)*[1., 1., axial_radius]
    sources = 0.72*wall
    distance = np.linalg.norm(wall[:, :, None, :] - sources[None, None, :, 0, :], axis=-1)
    kernel = np.exp(1j*k*distance)/(4*np.pi*distance)
    matrices = np.fft.fft(kernel, axis=1).transpose(1, 0, 2)
    rhs = np.fft.fft(-np.exp(1j*k*(wall @ D)), axis=1).T
    coeff = np.empty_like(rhs)
    for j in range(len(angles)):
        # Discard tiny incident modes already below roundoff rather than solve
        # for their ill-conditioned, physically negligible source amplitudes.
        if np.max(np.abs(rhs[j])) < 3e-13:
            coeff[j] = 0
        else:
            coeff[j] = np.linalg.solve(matrices[j], rhs[j])
    amplitude = np.fft.ifft(coeff.T, axis=1).ravel()/(4*np.pi)
    return sources.reshape(-1, 3), amplitude


def inspect(k, order, check_affine=False, axial_radius=1.6, near_incidence=False):
    sources, amplitude = source_solution(k, order, axial_radius)
    mu, weights = leggauss(16)
    angles = 2*np.pi*np.arange(40)/40

    def far(omega):
        return np.exp(-1j*k*(omega @ sources.T)) @ amplitude

    sphere = ring(mu, angles)
    phase = np.exp(-1j*k*(sphere @ sources.T))
    at_d = np.exp(-1j*k*(sources @ D))*amplitude

    def quadratic(e):
        first = np.cross(e, sphere) @ sources.T
        xfield = (-1j*k*first*phase) @ amplitude
        d1 = np.cross(e, D)
        d2 = np.cross(e, d1)
        second = at_d @ (-1j*k*(sources @ d2) - k*k*(sources @ d1)**2)
        norm = 2*np.pi*np.sum(weights*np.mean(abs(xfield)**2, axis=1))
        return -second.imag-k*norm/(4*np.pi)

    qx, qz = quadratic(X), quadratic(Z)
    mix = quadratic(X+Z)-qx-qz
    ratios = np.roots([qx, mix, qz])
    assert np.all(np.isreal(ratios))
    orientations = sorted([np.arctan(r.real) for r in ratios], key=abs)

    def mode(alpha, m=2, offset=0.):
        e = np.sin(alpha)*X + np.cos(alpha)*Z
        u = np.cos(alpha)*X - np.sin(alpha)*Z
        def shifted(omega):
            return far(omega)*np.exp(1j*k*offset*((omega-D) @ u))
        full = np.fft.fft(shifted(ring(mu, angles, e, u)), axis=1)[:, m]/len(angles)
        at_inc = shifted(ring(np.array([D@e]), angles, e, u))[0]
        lhs = np.mean(at_inc*np.exp(-1j*m*angles)).imag
        rhs = k/2*np.sum(weights*abs(full)**2)
        return lhs-rhs

    if check_affine:
        f = phase @ amplitude
        derivative = [(-1j*k*(np.cross(e, sphere) @ sources.T)*phase) @ amplitude
                      for e in (X, Z)]
        phase_derivative = -1j*sphere[:, :, 1]*f

        def integrate(g):
            return 2*np.pi*np.sum(weights*np.mean(g, axis=1))

        quad = -k**3*integrate(abs(phase_derivative)**2)/(4*np.pi)

        def offset(alpha):
            s, c = np.sin(alpha), np.cos(alpha)
            b = D @ (c*X-s*Z)
            linear = k*b*at_d.sum().real - k**2/(2*np.pi)*integrate(
                np.conj(s*derivative[0]+c*derivative[1])*phase_derivative).real
            base = s*s*qx+s*c*mix+c*c*qz
            return -2*base/(linear+np.copysign(np.sqrt(linear**2-4*quad*base), linear))

        def two_residual(angle):
            return mode(angle, 2, offset(angle))

        if near_incidence:
            points = np.arctan2(D[0], D[2]) - k*np.linspace(1.1, 0.02, 27)
        else:
            points = -k*k*np.linspace(4, 0.03, 13)
        lo = points[0]
        left_val = two_residual(lo)
        for hi in points[1:]:
            right_val = two_residual(hi)
            if left_val*right_val < 0:
                break
            lo, left_val = hi, right_val
        else:
            raise ValueError("No separate nonzero root found on the trial interval")
        for _ in range(25):
            mid = (lo+hi)/2
            val = two_residual(mid)
            if left_val*val < 0:
                hi = mid
            else:
                lo, left_val = mid, val
        tilt = (lo+hi)/2
        h = offset(tilt)
        return np.rad2deg(tilt), h, -h/np.sin(tilt), mode(tilt, 3, h), mode(0, 3)

    return orientations, tuple(mode(a) for a in orientations)


if __name__ == '__main__':
    for k in (0.25, 0.4):
        for order in (16, 22, 28):
            roots, residuals = inspect(k, order)
            print(f"k={k:.2f}, rings={order:2}, degrees={np.rad2deg(roots)}, "
                  f"mode-2 residuals={residuals[0]:.4e}, {residuals[1]:.4e}")
        for order in (20, 28):
            tilt, h, t, third, true_third = inspect(k, order, True)
            print(f"affine k={k:.2f}, rings={order:2}, tilt={tilt:.5f}, h={h:.6g}, "
                  f"t={t:.6g}, mode-3 false={third:.4e}, true={true_third:.4e}")
    for order in (20, 28):
        tilt, h, t, third, true_third = inspect(0.25, order, True, 0.7, True)
        print(f"oblate k=0.25, rings={order:2}, tilt={tilt:.5f}, h={h:.6g}, "
              f"t={t:.6g}, mode-3 false={third:.4e}, true={true_third:.4e}")
