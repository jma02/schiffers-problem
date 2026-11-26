"""Fixed and moving source radii, and the tangent rank of hard-sphere fields."""

from math import factorial

import numpy as np
from scipy.special import spherical_jn, spherical_yn


def axis_coeff(n, center, pole, dx, weight):
    distance = center-pole
    part = sum((-1j*distance)**j/factorial(j) for j in range(n+1))
    incident = np.exp(1j*center*dx)*(-1j*dx)**n/factorial(n)
    return incident + weight*np.exp(1j*distance)*part/distance**(n+1)


def source_control():
    # Taylor-expand in t on the incoming ray x=(2-t,0,0), at unit k.
    for pole, weight in ((0., .8), (0., 1e-14), (0., 0.), (-.8, 1.), (.8, 1.)):
        dx = .6
        ratios = [abs(axis_coeff(n, 2., pole, dx, weight) /
                      axis_coeff(n+1, 2., pole, dx, weight)) for n in (10, 20, 36)]
        print(f"  pole={pole:4.1f}, weight={weight:.1e}, "
              f"Taylor radius ratios {np.round(ratios, 6)}")
        if weight:
            assert abs(ratios[-1]-(2-pole)) < 1e-9
        else:
            assert abs(ratios[-1]-37/dx) < 1e-9


def hard_sphere_slope(t, cutoff, z=.8):
    old, current = np.ones_like(t), t.copy()
    d_old, d_current = np.zeros_like(t), np.ones_like(t)
    result = np.zeros_like(t, dtype=complex)
    for n in range(1, cutoff+1):
        hp = complex(spherical_jn(n, z, True), spherical_yn(n, z, True))
        # Wronskian evaluates the Neumann total trace without cancellation.
        result += (2*n+1)*1j**(n+1)/(z*z*hp)*d_current
        d_old, d_current = d_current, ((2*n+1)*(current+t*d_current)-n*d_old)/(n+1)
        old, current = current, ((2*n+1)*t*current-n*old)/(n+1)
    return result


def rank_control():
    lat, lon = np.meshgrid(np.linspace(-np.pi/2, np.pi/2, 61),
                           np.arange(120)*2*np.pi/120, indexing="ij")
    normals = np.stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon),
                        np.sin(lat)), axis=-1)
    tangents = np.eye(3)-normals[..., :, None]*normals[..., None, :]
    coarse, fine = (hard_sphere_slope(normals, n) for n in (12, 21))
    assert np.max(abs(coarse-fine)) < 1e-10
    fields = fine[..., None, :]*tangents
    values = []
    for count in (2, 3):
        grad = fields[..., :count]
        real_map = np.concatenate((grad.real, grad.imag), axis=-1)
        singular = np.linalg.svd(real_map, compute_uv=False)[..., 1]
        equator = singular[30]
        values.append((equator.max(), singular.min()))
        print(f"  {count} waves: equatorial max second singular value {equator.max():.8g}, "
              f"global sampled minimum {singular.min():.8g}")
    assert values[0][0] < 1e-12 and values[1][1] > .3


if __name__ == "__main__":
    print("Continuation controls: fixed pole, cancellation and moving pole")
    source_control()
    print("Actual hard sphere: tangential real-gradient span, ka=0.8")
    rank_control()
