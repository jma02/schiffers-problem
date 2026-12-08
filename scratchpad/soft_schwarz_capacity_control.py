"""Independent controls for the planar soft Schwarz-capacity tests."""

from math import isqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import hankel1, jn_zeros, jv


def atomic_background():
    center, extent, radius = 0.023+0.01j, 0.4+0.12j, 0.0017
    atom = 1.3e-5-1.7e-5j
    directions = np.exp(1j*np.pi*(np.arange(32768)+0.5)/32768)
    # A continuous-measure semicircle ending at the atom, plus nearby atomic mass.
    n = np.arange(1, 81)
    near, weights = np.exp(1j/np.sqrt(n)), 0.01*2.**(-n)
    for T in (100., 1000., 10000.):
        z, w = center-1j*T, extent

        def normalized(d):
            return np.exp(0.5j*((np.conj(d)-1)*z+(d-1)*w))

        background = radius*np.mean(normalized(directions)) + weights @ normalized(near)
        combined = atom+background
        error = abs(combined-atom)
        print(f"growth ray T={T:g}: normalized error at atom={error:.3e}")
        assert error > 0 and (T == 100 or error < previous/5)
        previous = error
    assert error < 0.04*abs(atom)


def sheet_control():
    u = 1.2+0.4j
    # Integrate Bessel's ODE along entire circuits of Q, not on the principal sheet.
    def circuit(s, state):
        return state[1], 0.25*u*u*np.exp(1j*s)*state[0]

    for wind in (1, 7, 23):
        h = hankel1(0, u)
        sol = solve_ivp(circuit, (0, 2*np.pi*wind), [h, -0.5j*u*hankel1(1, u)],
                        method="DOP853", rtol=2e-11, atol=2e-12)
        gap = sol.y[0, -1]-h
        error = abs(gap+2*wind*jv(0, u))
        assert sol.success and error < 2e-7
        print(f"source product windings {wind}: principal-sheet error={abs(gap):.3f}, "
              f"continued-log error={error:.2e}")


def folded_strip():
    a, width, length = 0.16, 0.22, 4.

    def reflect(s, t):
        v = np.exp(1j*(s-np.pi/2))
        z = v+a*v*v-1j*t
        w = 2*z/(1+np.sqrt(1+4*a*z))
        h = 1/np.conj(w)
        y = h+a*h*h
        jac = (1j*v*(1+2*a*v)).real*abs((1+2*a*h)/(w*w*(1+2*a*w)))**2
        return y, jac

    n, weights = np.polynomial.legendre.leggauss(48)
    _, jac = reflect(width*n[:, None], length*(n[None, :]+1)/2)
    area = (weights @ jac @ weights)*width*length/2
    s, t = np.linspace(-width, width, 2049), np.linspace(0, length, 2049)
    boundary = np.r_[reflect(s, 0)[0], reflect(width, t)[0],
                     reflect(s[::-1], length)[0], reflect(-width, t[::-1])[0]]
    polygon = 0.5*abs(np.imag(np.conj(boundary) @ np.roll(boundary, -1)))
    assert np.min(jac) > 0 and abs(area-polygon) < 1e-6
    print(f"reflected strip area={area:.7f}, independent polygon discrepancy={abs(area-polygon):.2e}")


def disk_antipodal():
    theta = 2*np.pi*np.arange(1024)/1024
    orders = np.arange(38)
    for a in (jn_zeros(1, 1)[0], 0.2, 0.03, 0.003):
        coeff = (2-(orders == 0))*jv(orders, a)/hankel1(orders, a)
        far = coeff @ np.cos(orders[:, None]*theta)
        norm = np.vdot(far, far).real
        ratio = abs(far @ np.roll(far, len(theta)//2))/norm
        print(f"disk ka={a:.5f}: antipodal deficit={1-ratio:.6e}")
        assert 0 < 1-ratio < 1
        if a < 1:
            assert 1-ratio < 0.1 and (a == 0.2 or 1-ratio < old/10)
        old = 1-ratio


def cassini_lift():
    a = 0.65
    t = np.linspace(0, 8*np.pi, 4097)
    primary = np.sqrt(a*a+np.sqrt(1.1))*np.exp(1j*t)
    target = 1/(primary**2-a*a).conjugate()
    reflected_square = a*a+target
    y = np.sqrt(abs(reflected_square))*np.exp(0.5j*np.unwrap(np.angle(reflected_square)))
    assert np.max(abs(y*y-a*a)) < 1
    assert np.max(abs((y*y-a*a)-target)) < 64*np.finfo(float).eps
    # A loop enclosing just the right branch point is incompatible with a single square root.
    interior = a+0.12*np.exp(1j*t[:1025])
    G = a*a+1/(interior**2-a*a)
    winding = (np.unwrap(np.angle(G))[-1]-np.angle(G[0]))/(2*np.pi)
    assert abs(winding+1) < 5e-15
    print(f"Cassini: largest reflected |P|={max(abs(y*y-a*a)):.5f}, "
          f"one-pole interior winding={winding:.2f}")


class PeriodicPocket:
    def __init__(self):
        # In each quadrant choose rational Pythagorean points near midpoint angles.
        target = (np.arange(5)+0.5)*np.pi/10
        self.den = 1105
        points = [(x, isqrt(self.den**2-x*x)) for x in range(1, self.den)]
        points = [(x, y) for x, y in points if x*x+y*y == self.den**2]
        selected = [min(points, key=lambda p: abs(np.arctan2(p[1], p[0])-t)) for t in target]
        assert len(set(selected)) == len(target)
        self.dx, self.dy = np.array(selected).T/self.den
        self.c3 = self.dx*(4*self.dx**2-3)
        self.q = jn_zeros(1, 1)[0]
        assert np.max(abs(self.dx**2+self.dy**2-1)) < 5e-16

    def divided(self, r, theta, eta):
        # Reflection-summed sine plane waves divided by cos(theta), including on the axis.
        X = r[:, None]*self.dx
        return np.mean((self.dx-eta*self.c3)*X*np.sinc(X*np.cos(theta[:, None])/np.pi)
                       *np.cos(r[:, None]*self.dy*np.sin(theta[:, None])), axis=1)

    def wall(self, theta, eta):
        r = np.full_like(theta, self.q)
        for _ in range(10):
            value = self.divided(r, theta, eta)
            if np.max(abs(value)) < 2e-15:
                break
            h = 1e-5
            slope = (self.divided(r+h, theta, eta)-self.divided(r-h, theta, eta))/(2*h)
            r -= value/slope
        assert max(abs(self.divided(r, theta, eta))) < 2e-14
        return r

    def tune(self, size):
        n = np.arange(3, 2*size, 2)[:, None]
        angles = (np.arange(size*5)+0.5)*np.pi/(size*10)

        def partner(eta, vector=False):
            r = self.wall(angles, eta)
            high = jv(n, r)/jv(n, self.q)*np.sin(n*angles)
            M = np.vstack((np.sin(angles), high)).T
            sol = np.linalg.lstsq(M, -jv(1, r)*np.sin(angles), rcond=None)[0]
            return sol[1:] if vector else sol[0]

        eta = brentq(partner, -0.045, 0.045, xtol=1e-14)
        held = np.arange(139)*2*np.pi/139+0.013
        r = self.wall(held, eta)
        trace = jv(1, r)*np.sin(held) + partner(eta, True) @ (jv(n, r)/jv(n, self.q)*np.sin(n*held))
        X = (r*np.cos(held)+2*np.pi*self.den)[:, None]
        Y = (r*np.sin(held))[:, None]
        repeated = np.mean((self.dx-eta*self.c3)*np.sin(X*self.dx)*np.cos(Y*self.dy), axis=1)
        assert max(abs(repeated)) < 2e-12
        print(f"periodic doublet basis={size}: eta={eta:.9f}, max radial change={max(abs(r-self.q)):.3e}, "
              f"companion wall error={max(abs(trace)):.3e}, translated trace={max(abs(repeated)):.2e}")
        return eta, max(abs(trace))


if __name__ == "__main__":
    atomic_background()
    sheet_control()
    folded_strip()
    cassini_lift()
    disk_antipodal()
    pocket = PeriodicPocket()
    coarse, e0 = pocket.tune(5)
    fine, e1 = pocket.tune(11)
    assert abs(coarse-fine) < 2e-7 and e1 < 1e-8 and e1 < 0.01*e0
