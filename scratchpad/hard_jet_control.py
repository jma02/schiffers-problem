"""Real shape jets and disjoint Neumann wall bumps for one physical plane wave."""

import numpy as np
from scipy.special import h1vp, hankel1


K = 2.1
A = 1.
DIRECTION = -.4
PROBE = (1.21, .48)


def bump(theta, center):
    width = .95
    x = np.angle(np.exp(1j*(theta-center)))/width
    inside = abs(x) < 1
    y = x[inside]
    h, dh = np.zeros_like(x), np.zeros_like(x)
    h[inside] = np.exp(-y*y/(1-y*y))
    dh[inside] = -2*y*h[inside]/(width*(1-y*y)**2)
    return h, dh


def disk_control(order, steps):
    n = np.arange(-order, order+1)
    m = abs(n)
    theta = 2*np.pi*np.arange(4*order+4)/(4*order+4)
    angular = np.exp(1j*np.outer(theta, n))
    analysis = angular.conj().T/len(theta)
    ha = hankel1(m, K*A)
    ntd = ha/(K*h1vp(m, K*A))
    direction = np.cos(theta-DIRECTION)
    inc = np.exp(1j*K*A*direction)
    trace = inc - angular @ (ntd*(analysis @ (1j*K*direction*inc)))
    r_probe, phi = PROBE
    mode = np.exp(1j*n*phi)*hankel1(m, K*r_probe)/ha
    radial = np.exp(1j*n*phi)*K*h1vp(m, K*r_probe)/ha
    jets = np.array([mode, radial, (1j*n/r_probe)*mode,
                     (1j*n/r_probe)*radial, -(n/r_probe)**2*mode])

    def boundary_source(h, u):
        u_theta = angular @ ((1j*n)*(analysis @ u))
        return (1j*n)*(analysis @ (h*u_theta))/A**2 + K**2*(analysis @ (h*u))

    # Five complex jet coordinates; the omitted radial second derivative
    # is determined by the polar Helmholtz equation at the probe.
    speeds = [np.ones_like(theta)]
    for j in range(1, 17):
        speeds.extend((np.cos(j*theta), np.sin(j*theta)))
    columns = np.stack([jets @ (ntd*boundary_source(h, trace)) for h in speeds], axis=1)
    real_map = np.vstack((columns.real, columns.imag))
    scales = np.linalg.svd(real_map / np.linalg.norm(real_map, axis=1)[:, None],
                           compute_uv=False)
    print(f"  order {order:2}: real 2-jet map {real_map.shape}, "
          f"scaled extreme singular values {scales[0]:.8g}, {scales[-1]:.8g}")

    h, dh = bump(theta, -.7)
    l, dl = bump(theta, 1.6)
    assert not np.any(h*l)
    vh = angular @ (ntd*boundary_source(h, trace))
    vl = angular @ (ntd*boundary_source(l, trace))
    predicted = mode @ (ntd*(boundary_source(h, vl) + boundary_source(l, vh)))

    def direct(t, s):
        radii, slopes = A+t*h+s*l, t*dh+s*dl
        phi_factor = slopes/radii**2
        z = K*radii[:, None]
        matrix = angular/ha*(K*h1vp(m, z) - phi_factor[:, None]*(1j*n)*hankel1(m, z))
        inc_r = np.exp(1j*K*radii*direction)
        inc_normal = 1j*K*(direction + slopes/radii*np.sin(theta-DIRECTION))*inc_r
        coefficients = np.linalg.lstsq(matrix, -inc_normal, rcond=None)[0]
        return mode @ coefficients

    errors = []
    for step in steps:
        mixed = sum(i*j*direct(i*step, j*step) for i in (-1, 1) for j in (-1, 1))/(4*step**2)
        errors.append(abs(mixed-predicted))
        print(f"    step {step:.3g}: mixed={mixed:.9f}, error={errors[-1]:.3e}")
    return predicted, scales, errors


if __name__ == "__main__":
    print("Hard disk: one fixed incident direction and real boundary displacements")
    coarse, coarse_scales, _ = disk_control(48, (.01,))
    fine, fine_scales, errors = disk_control(72, (.02, .01, .005))
    print(f"  mixed trace prediction={fine:.9f}, order change={abs(fine-coarse):.3e}")
    assert fine_scales[-1] > 1e-5 and np.max(abs(fine_scales-coarse_scales)) < 1e-7
    assert abs(fine-coarse) < .002*abs(fine)
    assert errors[-1] < .002*abs(fine) and errors[2] < .5*errors[1] < .22*errors[0]
