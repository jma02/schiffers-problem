"""Fixed-frequency receiver beams on two strictly nested nonsymmetric soft ovals.

Run with Python and NumPy. Kress quadrature uses the system Bessel library
through the existing soft_laurent_return_check experiment. No new incident
illumination is synthesized. Complex far fields are divided by -c_k.
"""
from dataclasses import dataclass
import math
import numpy as np
from soft_laurent_return_check import Oval, bessel_real


def directions(count):
    return 2 * np.pi * np.arange(count) / count


def dot(z, w):
    return np.real(z * np.conj(w))


@dataclass
class Curve(Oval):
    center: complex
    radius: float
    harmonics: tuple
    k: float
    d: complex = 1.0

    def f(self, t):
        return self.center + self.radius * t + sum(
            a * t ** (-j) for j, a in enumerate(self.harmonics, 1)
        )

    def fp(self, t):
        return self.radius - sum(
            j * a * t ** (-j-1) for j, a in enumerate(self.harmonics, 1)
        )

    def frame(self, angles):
        t = np.exp(1j * angles)
        point = self.f(t)
        normal_ds = t * self.fp(t)
        speed = abs(normal_ds)
        return point, normal_ds / speed, speed


def geometry(k):
    outer = Curve(0j, 2.0, (.32*np.exp(.22j), .16*np.exp(.85j),
                            .045*np.exp(-.41j)), k)
    inner = Curve(.10-.57j, .66, (.10*np.exp(-.45j), .038*np.exp(1.1j)), k)
    return outer, inner


def beam_data(point, angle, kappa, count):
    omega = np.exp(1j * directions(count))
    weights = np.exp(kappa * (dot(omega, np.exp(1j*angle))-1))
    weights /= weights.sum()
    return omega, weights


def beam(points, focus, k, omega, weights):
    return np.exp(-1j*k*dot(points[:, None]-focus, omega[None, :])) @ weights


class Wall:
    def __init__(self, curve, count):
        self.curve = curve
        self.theta = directions(count)
        self.points, self.normal, self.speed = curve.frame(self.theta)
        coefficients = curve.trace(count)
        self.q_ds = np.fft.ifft(coefficients) * count
        self.dt = 2*np.pi/count

    def statistics(self, focus, omega, weights, center):
        values = beam(self.points, focus, self.curve.k, omega, weights)
        support = dot(self.points-center, self.normal)
        assert min(support) > 0
        normalized_pairing = self.dt*np.sum(self.q_ds*values)
        absolute_integral = self.dt*np.sum(abs(self.q_ds*values))
        pressure = self.dt*np.sum(support*abs(self.q_ds)**2/self.speed)
        trace = (self.dt*np.sum(self.speed*abs(values)**2/support))**.5
        normalized_far = self.dt * (np.exp(-1j*self.curve.k*dot(
            omega[:,None], self.points[None,:])) @ self.q_ds)
        from_receivers = np.sum(weights*np.exp(1j*self.curve.k*dot(omega,focus))
                                * normalized_far)
        assert abs(normalized_pairing-from_receivers) < 2e-10
        return normalized_pairing, absolute_integral, pressure, trace, max(abs(values))


def mfs(curve, count, focus, omega, weights):
    # Different physical representation, collocation scheme, and evaluation
    # of the observable. The negative monopoles supply the scattered field.
    z, _, _ = curve.frame(directions(2*count))
    raw, _, _ = curve.frame(directions(count))
    src = curve.center + .78*(raw-curve.center)

    def phi(points):
        args = curve.k*abs(points[:,None]-src[None,:])
        return .25*(1j*bessel_real("j0",args)-bessel_real("y0",args))

    coeff, _, _, _ = np.linalg.lstsq(phi(z), np.exp(1j*curve.k*dot(z,curve.d)),
                                     rcond=2e-14)
    check, _, _ = curve.frame(directions(4*count)+np.pi/(4*count))
    res = max(abs(np.exp(1j*curve.k*dot(check,curve.d))-phi(check)@coeff))
    return np.dot(coeff, beam(src, focus, curve.k, omega, weights)), res


def main():
    k = 16.
    outer, inner = geometry(k)
    # A forward-pointing line through the illuminated upper part of the outer
    # wall, above the entire smaller obstacle. All lengths are in mesh units.
    focus = outer.f(np.exp(2.12j))
    angle, kappa, m = 0.0, 36.0, 96
    omega, weights = beam_data(focus, angle, kappa, m)
    print("k, wavelength, focus, transverse sigma, Rayleigh length",
          k, 2*np.pi/k, focus, np.sqrt(kappa)/k, kappa/k)
    for n in (96, 160, 256, 384):
        ow, iw = Wall(outer, n), Wall(inner, n)
        a, la, pressure, _, peak_a = ow.statistics(focus, omega, weights, inner.center)
        b, lb, _, trace, peak_b = iw.statistics(focus, omega, weights, inner.center)
        print(f"N={n} outer={a:.10f} inner={b:.10f} "
              f"absint={la:.9f},{lb:.9f} outer_coherence={abs(a)/la:.8f} "
              f"pressure={pressure:.8f} inner_trace={trace:.9f} "
              f"inner_budget={np.sqrt(pressure)*trace:.9f} peaks={peak_a:.6f},{peak_b:.9f}")
    for v in (outer, inner):
        for n in (80, 112):
            amp, res = mfs(v, n, focus, omega, weights)
            print(f"MFS {v.center}: {n} pairing={amp:.10f} sample_residual={res:.3g}")
    print("beam width sweep: kappa |outer| |inner| outer_coherence "
          "max_inner under_collision")
    for kap in (2, 5, 9, 13, 20, 36, 80, 200, 600):
        om, ww = beam_data(focus, angle, kap, 256)
        a, la, p, _, _ = ow.statistics(focus, om, ww, inner.center)
        b, _, _, tau, peak = iw.statistics(focus, om, ww, inner.center)
        print(f"{kap:4} {abs(a):.8f} {abs(b):.8f} {abs(a)/la:.8f} "
              f"{peak:.8f} {p**.5*tau:.8f}")


if __name__ == "__main__":
    main()
