"""Conormal transport and translated-column controls, k=1, dmu=dtheta/(2*pi)."""

import numpy as np
from numpy.polynomial.chebyshev import Chebyshev
from scipy.optimize import brentq
from scipy.special import hankel1, jn_zeros, jv, jvp


class NonellipticDoublet:
    def __init__(self, t, basis):
        self.q = jn_zeros(1, 1)[0]
        self.orders = np.array([1, 3, 5])[:, None]
        self.base = np.r_[1., -0.5*t*jvp(1, self.q)/jv([3, 5], self.q)]
        self.partner_orders = np.arange(1, 2*basis, 2)[:, None]
        angles = (np.arange(3*basis) + 0.5) * np.pi / (6*basis)

        def compatibility(eta, return_coeff=False):
            a = self.base + [0., eta, 0.]
            r, _ = self.wall(np.sin(angles), np.cos(angles), a)
            n = self.partner_orders
            high = np.sin(n[1:]*angles)*jv(n[1:], r)/jv(n[1:], self.q)
            first = np.sin(angles)*jv(1, r)
            solve = np.linalg.lstsq(np.vstack((np.sin(angles), high)).T, -first, rcond=None)[0]
            return np.r_[1., solve[1:]/jv(n[1:, 0], self.q)] if return_coeff else solve[0]

        self.eta = brentq(compatibility, -0.035, 0.035, xtol=1e-14)
        self.a = self.base + [0., self.eta, 0.]
        self.partner = compatibility(self.eta, return_coeff=True)

    def wall(self, sn, cs, a):
        # cos(n*theta)/cos(theta) for n=1,3,5 stays regular at both saddles.
        cs2 = cs**2
        h = np.array([np.ones_like(sn), 4*cs2-3, 16*cs2**2-20*cs2+5])
        dh = np.array([np.zeros_like(sn), -8*sn*cs, (40-64*cs2)*cs*sn])
        weighted = a[:, None] * h
        r = np.full_like(sn, self.q)
        for _ in range(8):
            dr = np.sum(weighted*jv(self.orders, r), axis=0) / np.sum(weighted*jvp(self.orders, r), axis=0)
            r -= dr
            if max(abs(dr)) < 2e-14:
                break
        radial = np.sum(weighted*jvp(self.orders, r), axis=0)
        slope = -np.sum(a[:, None]*dh*jv(self.orders, r), axis=0) / radial
        return r, slope

    def chart(self, alpha):
        def positive_conormal(s):
            cs = np.sqrt(1 - s*s)
            r, slope = self.wall(s, cs, self.a)
            h = np.array([np.ones_like(s), 4*cs**2-3, 16*cs**4-20*cs**2+5])
            radial = np.sum(self.a[:, None]*h*jvp(self.orders, r), axis=0)
            return -2*np.pi*(r + slope*slope/r)*radial

        def angular_lobe(s):
            c2 = 1-s*s
            return self.a[0] - self.a[1]*(4*c2-3) + self.a[2]*(16*c2*c2-20*c2+5)

        # In sin(theta) both half-lobe primitives have strictly positive derivative.
        primitives = []
        for fun in (positive_conormal, angular_lobe):
            p = Chebyshev.interpolate(fun, 40, domain=[0, 1]).integ()
            primitives.append((p-p(0))/(p(1)-p(0)))
        C, F = primitives
        values = [brentq(lambda z: C(z)-F(s), 0., 1., xtol=5e-15) for s in abs(np.sin(alpha))]
        sin_phi = np.array(values)*np.sign(np.sin(alpha))
        return np.arctan2(sin_phi, np.sign(np.cos(alpha))*np.sqrt(1-sin_phi**2))

    def evaluate(self, alpha, phi, offset=0j):
        # Differentiate the chart independently of the mass equation.
        delta = np.angle(np.exp(1j*(phi-alpha)))
        freq = np.fft.fftfreq(len(alpha))*len(alpha)
        jac = 1+np.fft.ifft(1j*freq*np.fft.fft(delta)).real
        assert jac.min() > 0.3
        r, slope = self.wall(np.sin(phi), np.cos(phi), self.a)
        n, m = self.orders, self.partner_orders
        dvdr = self.a @ (jvp(n, r)*np.cos(n*phi))
        dvdt = self.a @ (-n*jv(n, r)*np.sin(n*phi))
        dsdr = self.partner @ (jvp(m, r)*np.sin(m*phi))
        dsdt = self.partner @ (m*jv(m, r)*np.cos(m*phi))
        charges = np.column_stack((r*dvdr - slope*dvdt/r, r*dsdr - slope*dsdt/r)) * jac[:, None]
        charges /= np.linalg.norm(charges, axis=0)/np.sqrt(len(alpha))
        theta = np.arange(101)*2*np.pi/101 + 0.017
        radius, _ = self.wall(np.sin(theta), np.cos(theta), self.a)
        sites = radius*np.exp(1j*theta) - offset
        transform = np.exp(1j*(sites[:, None]*np.exp(-1j*alpha)).real)/len(alpha)
        singular = np.linalg.svd(transform @ charges / np.sqrt(len(sites)), compute_uv=False)
        trace = max(abs(self.partner @ (jv(m, radius)*np.sin(m*theta))))
        return singular, trace


def conormal_control():
    alpha = (np.arange(384)+0.37)*2*np.pi/384
    for basis in (6, 11):
        pocket = NonellipticDoublet(0.04, basis)
        phi = pocket.chart(alpha)
        adapted, trace = pocket.evaluate(alpha, phi)
        perturbed, _ = pocket.evaluate(alpha, phi+0.04*np.sin(3*alpha)+0.015*np.cos(5*alpha))
        shifted, _ = pocket.evaluate(alpha, phi, offset=0.28-0.31j)
        print(f"sine basis {basis}: eta={pocket.eta:.10f}, partner wall={trace:.2e}, "
              f"least response adapted={adapted[-1]:.2e}, perturbed={perturbed[-1]:.4f}, "
              f"shifted={shifted[-1]:.4f}")
        assert adapted[-1] < 5e-11 and min(perturbed[-1], shifted[-1]) > 5e-4
    assert trace < 1e-8


def translations():
    # Compare predicted rotated/shifted far fields with a direct physical disk series.
    theta = 2*np.pi*np.arange(493)/493
    direction = np.exp(1j*theta)
    n = np.arange(24)[:, None]
    a = 1.6
    coeff = np.r_[1, 2*np.ones(len(n)-1)]*jv(n[:, 0], a)/hankel1(n[:, 0], a)
    constant = -np.sqrt(2/np.pi)*np.exp(-1j*np.pi/4)
    far = constant * (coeff @ np.cos(n*theta))

    def scattered(z):
        return -(coeff*1j**n[:, 0]) @ (hankel1(n, abs(z))*np.cos(n*np.angle(z)))

    offset, rot = 0.6-0.45j, np.exp(0.38j)
    predicted = np.exp(1j*(direction.conj()*rot.conjugate()*offset).real)*(
        constant * (coeff @ np.cos(n*(theta+np.angle(rot)))))
    error = []
    for r in (1500, 6000):
        observed = np.sqrt(r)*np.exp(-1j*r)*scattered(rot*r*direction+offset)
        error.append(max(abs(observed-predicted)))
    assert error[1] < 0.28*error[0] and error[1] < 0.002
    print(f"rigid-copy asymptotic errors r=1500,6000: {error[0]:.2e}, {error[1]:.2e}")

    for gap in (1., 0.1, 0.01):
        marks = 1j*gap*np.arange(3)
        cols = far[:, None]*np.exp(1j*(direction.conj()[:, None]*marks).real)
        s = np.linalg.svd(cols/np.linalg.norm(far), compute_uv=False)
        print(f"three transverse copies, identical incident phases, gap {gap:g}: least={s[-1]:.3e}")
        assert s[-1] > 1e-7 and (gap == 1 or s[-1] < prev/70)
        prev = s[-1]

    # Sharp translated-space bound, including a shift with nullity two.
    base = np.exp(1j*np.cos(theta)[:, None]*np.array([0, 1]))
    nullities = []
    for j in range(-3, 4):
        shifted = np.exp(1j*j*np.cos(theta))[:, None]*base
        nullities.append(4-int(np.linalg.matrix_rank(np.column_stack((base, shifted)), tol=1e-10)))
    assert nullities == [0, 0, 1, 2, 1, 0, 0]
    print("character-space overlap nullities at integer shifts -3 to 3:", nullities)


if __name__ == "__main__":
    conormal_control()
    translations()
