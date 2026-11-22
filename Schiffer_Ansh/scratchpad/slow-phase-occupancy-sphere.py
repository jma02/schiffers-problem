"""Deterministic angular/radial grid experiment for the slow-phase occupancy test.

Uses the physical 3D soft-sphere field at k=1.  Newton integration uses
azimuthal elliptic kernels and four off-center quadrature points per source
cell.  The reported thresholds are numerical rather than interval bounds.
"""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np


def radial_library():
    here = Path(__file__).resolve()
    name = 'soft-inward-energy-sphere.py'
    path = next(p for p in [here.with_name(name), here.parents[2]/name] if p.is_file())
    spec = spec_from_file_location('sphere_radials', path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


radial = radial_library()


def slow_density_and_threshold(a, radii, cosines, degree):
    orders = np.arange(degree + 1)
    p = np.polynomial.legendre.legvander(cosines, degree).T
    dp = np.zeros_like(p)
    for l in range(1, degree + 1):
        dp[l] = l * (p[l - 1] - cosines*p[l]) / (1 - cosines**2)
    ja = np.array([radial.regular_mode(m, a) for m in orders])
    ya = np.array(radial.irregular_modes(degree, a))
    ratios = ja / (ja + 1j*ya)
    partial = (2*orders+1)*1j**orders
    density, threshold = [], []
    for r in radii:
        jr = np.array([radial.regular_mode(m, r) for m in range(degree+2)])
        yr = np.array(radial.irregular_modes(degree + 1, r))
        hr = jr + 1j*yr
        value = partial*(jr[:-1]-ratios*hr[:-1])
        deriv = orders/r*value - partial*(jr[1:]-ratios*hr[1:])
        u = value @ p
        ur = deriv @ p
        ut = -(value @ dp)*np.sqrt(1-cosines**2)/r
        radial_phase = np.divide(ur,u,out=np.zeros_like(u),where=u!=0).imag
        tangential_phase = np.divide(ut,u,out=np.zeros_like(u),where=u!=0).imag
        phase_square = radial_phase**2 + tangential_phase**2
        density.append(abs(u)*np.maximum(0, 1-phase_square))
        threshold.append(1 + abs(u) + abs(np.exp(1j*r*cosines)-u))
    return np.array(density).ravel(), np.array(threshold).ravel()


def angular_kernel(r, t, sr, st):
    rho, z = r*np.sqrt(1-t*t), r*t
    rrho, rz = sr*np.sqrt(1-st*st), sr*st
    dz = z[:, None] - rz
    outer = (rho[:, None]+rrho)**2 + dz**2
    inner = (rho[:, None]-rrho)**2 + dz**2
    agm_hi = np.ones_like(outer)
    agm_lo = np.sqrt(inner/outer)
    for _ in range(6):
        agm_hi, agm_lo = (agm_hi+agm_lo)/2, np.sqrt(agm_hi*agm_lo)
    return .5/(agm_hi*np.sqrt(outer))


def trial(a, lo, hi, nr, nt, degree=38):
    dr, dt = (hi-lo)/nr, 2/nt
    radii = lo+dr*(np.arange(nr)+.5)
    angles = -1+dt*(np.arange(nt)+.5)
    r, t = np.meshgrid(radii, angles, indexing='ij')
    r, t = r.ravel(), t.ravel()
    receiver_r = np.concatenate((r, np.full(nt, a)))
    receiver_t = np.concatenate((t, angles))
    kernel = np.zeros((len(receiver_r), len(r)))
    for ir in [-1, 1]:
        sr = r + ir*dr/(2*np.sqrt(3))
        for it in [-1, 1]:
            st = t + it*dt/(2*np.sqrt(3))
            for offset in range(0, len(receiver_r), 48):
                sl = slice(offset, offset+48)
                kernel[sl] += angular_kernel(receiver_r[sl], receiver_t[sl], sr, st)*sr**2*(dr*dt/4)
    s, h = slow_density_and_threshold(a, radii, angles, degree)
    occupied = np.ones(len(r), bool)
    history = []
    for iteration in range(150):
        v = kernel @ (s*occupied)
        margin = np.min(v[len(r):])/2
        keep = occupied & (v[:len(r)] >= h)
        history.append((iteration, occupied.sum(), margin))
        if margin < 1 or np.array_equal(occupied, keep):
            break
        occupied = keep
    return history


if __name__ == '__main__':
    for nr, nt in [(18,26),(26,36),(34,48)]:
        history = trial(2,2,7,nr,nt,40)
        print(f'{nr} radial cells, {nt} polar cells')
        print([(n,int(m),round(float(v),4)) for n,m,v in history])
