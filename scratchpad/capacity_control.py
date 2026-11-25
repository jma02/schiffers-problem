"""Check the static energy comparison and coupled, widely separated soft balls."""

import numpy as np
from scipy.special import eval_legendre, roots_legendre, spherical_jn, spherical_yn


def hankel(n, r):
    return spherical_jn(n, r)+1j*spherical_yn(n, r)


def sphere_test(a=1/6, cutoff=14):
    n = np.arange(cutoff+1)
    incoming = (2*n+1)*1j**n
    sigma = incoming*1j/(a*a*hankel(n, a))
    static = a*sigma/(2*n+1)
    dynamic = -incoming*spherical_jn(n, a)
    # With a zero interior total field, the physical source is minus its exterior flux.
    x, weights = roots_legendre(64)
    polynomials = eval_legendre(n[:, None], x)
    trace, charge = static @ polynomials, sigma @ polynomials
    energy = 2*np.pi*a*a*(weights @ (charge*trace.conj()).real)
    modal_energy = 4*np.pi*a**3*np.sum(abs(sigma/(2*n+1))**2)
    np.testing.assert_allclose(energy, modal_energy, rtol=1e-12)
    perturb = abs(2*np.pi*a*a*(weights @ (charge*((dynamic-static) @ polynomials).conj())))
    theta = 2*a+(4+4/np.sqrt(3))*a*a
    bound = (np.sqrt(2)*a+np.sqrt(2/3)*a*a)*np.sqrt(2+8*a*a/3)/(1-theta)
    values = []
    for ratio in (1., 1.5, 2., 8., 20.):
        physical = dynamic*hankel(n, a*ratio)/hankel(n, a)
        values.append(max(abs((physical-static/ratio**(n+1)) @ polynomials)))
    print(f"sphere kc={a:.5f}: relative quadratic correction {perturb/energy:.7f} "
          f"(bound {theta:.7f}); sampled |s-v| {max(values):.7f} (bound {bound:.7f})")
    assert perturb/energy < theta and max(values) < bound


def design(wall_ids, radii, cosines, centers, a, cutoff):
    n = np.arange(cutoff+1)
    height = centers[wall_ids]+radii*cosines
    rho = radii*np.sqrt(1-cosines**2)
    blocks = []
    for z in centers:
        r = np.hypot(height-z, rho)
        h = hankel(n[:, None], r)/hankel(n, a)[:, None]
        blocks.append((h*eval_legendre(n[:, None], (height-z)/r)).T)
    return np.column_stack(blocks), np.exp(1j*height)


def cloud_test(cutoff, a=.1):
    centers = np.arange(7, dtype=float)
    centers -= centers.mean()
    # Scale the spacings to give a maximum row sum of .019.
    dist = abs(centers[:, None]-centers)
    np.fill_diagonal(dist, np.inf)
    centers *= max((a/dist).sum(axis=1))/.019
    x, w = roots_legendre(2*cutoff+4)
    ids = np.repeat(np.arange(len(centers)), len(x))
    mat, inc = design(ids, a, np.tile(x, len(centers)), centers, a, cutoff)
    scale = np.tile(np.sqrt(w), len(centers))
    coeff = np.linalg.lstsq(mat*scale[:, None], -inc*scale, rcond=None)[0]
    n = np.arange(cutoff+1)
    independent = np.outer(-np.exp(1j*centers), (2*n+1)*1j**n*spherical_jn(n, a)).ravel()
    y = np.linspace(-1., 1., 63)
    ids = np.repeat(np.arange(len(centers)), len(y))
    wall, inc = design(ids, a, np.tile(y, len(centers)), centers, a, cutoff)
    shell, _ = design(ids, 10*a, np.tile(y, len(centers)), centers, a, cutoff)
    err = max(abs(wall @ coeff+inc))
    naive = max(abs(wall @ independent+inc))
    measured = max(abs(shell @ coeff))
    print(f"7 balls, ka={a}, L={cutoff}: wall residual {err:.3e}, "
          f"uncoupled residual {naive:.3e}, shell |s| {measured:.7f}")
    return err, naive, measured


if __name__ == "__main__":
    sphere_test()
    coarse, _, first = cloud_test(4)
    fine, naive, last = cloud_test(8)
    assert fine < 1e-11 and fine < coarse/100 and naive > .003
    assert abs(first-last) < 1e-7 and 0 < last < .75
    a = 8.
    b = a/np.cosh(8*a)
    c = np.sqrt(a*a-b*b)/np.arccosh(a/b)
    flat = np.sqrt(a*a-b*b)/np.arccos(b/a)
    print(f"semiaxes ({a:g}, b, b) vs ({a:g}, {a:g}, b), b={b:.3e}, k=1: "
          f"capacity radii {c:.6f} and {flat:.6f}")
    assert 0 < c < 1/6 < flat and a > 2*np.pi
