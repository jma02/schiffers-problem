"""Check focal continuation and a resonant confocal shell. Requires NumPy and SciPy."""

from dataclasses import dataclass

import numpy as np
from scipy import special as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


@dataclass
class Mode:
    order: int
    odd: bool
    eigenvalue: float
    harmonics: np.ndarray
    coefficients: np.ndarray

    @classmethod
    def make(cls, order, odd, q):
        coeff = (sp.mathieu_odd_coef if odd else sp.mathieu_even_coef)(order, q)
        first = 2 if odd and order % 2 == 0 else order % 2
        eigenvalue = (sp.mathieu_b if odd else sp.mathieu_a)(order, q)
        return cls(order, odd, eigenvalue, first + 2 * np.arange(len(coeff)), coeff)

    def plane_coefficient(self, p, alpha, dp, dalpha):
        # Jacobi-Anger projection avoids subtracting O(1) quadrature samples
        # to find the tiny incident coefficients subsequently continued inwards.
        n = self.harmonics
        weights = 2 * (1j ** n) * self.coefficients
        cs, sn = np.cos(n * alpha), np.sin(n * alpha)
        v, dv = (sn, n * cs) if self.odd else (cs, -n * sn)
        j = sp.jv(n, p)
        return weights @ (j * v), weights @ (dp * sp.jvp(n, p) * v + dalpha * j * dv)


class Ellipse:
    def __init__(self, kc, level, incidence, cutoff):
        self.kc, self.q, self.level, self.incidence = kc, (kc / 2) ** 2, level, incidence
        self.modes = [Mode.make(m, odd, self.q) for m in range(cutoff + 1)
                      for odd in (False, True) if m or not odd]
        self.eig = np.array([m.eigenvalue for m in self.modes])
        self.boundary_h = self.outgoing(level)
        self.boundary_i = self.incident(level)

    def evolve(self, a, b, value, derivative):
        def rhs(t, state):
            v, dv = np.split(state, 2)
            return np.concatenate((dv, (self.eig - 2 * self.q * np.cosh(2 * t)) * v))

        sol = solve_ivp(rhs, (a, b), np.concatenate((value, derivative)), method="DOP853",
                        atol=2e-14, rtol=3e-13, t_eval=[b])
        if not sol.success:
            raise RuntimeError(sol.message)
        return np.split(sol.y[:, -1], 2)

    def outgoing(self, t):
        # Upward evaluation of the first-kind radial function can lose most
        # digits at high order. Propagate its regular parity solution instead
        # and normalise by W(J,Y)=2/pi using the dominant second-kind solution.
        even = np.array([not m.odd for m in self.modes])
        reg, dreg = self.evolve(0.0, t, even.astype(float), (~even).astype(float))
        y, dy = np.array([(sp.mathieu_modsem2 if m.odd else sp.mathieu_modcem2)(
            m.order, self.q, t) for m in self.modes]).T
        scale = (2 / np.pi) / (reg * dy - dreg * y)
        return np.array([scale * reg + 1j * y, scale * dreg + 1j * dy])

    def incident(self, t):
        cx, sy = self.kc * np.cos(self.incidence), self.kc * np.sin(self.incidence)
        a, b = cx * np.cosh(t), sy * np.sinh(t)
        da, db = cx * np.sinh(t), sy * np.cosh(t)
        p = np.hypot(a, b)
        return np.array([m.plane_coefficient(p, np.arctan2(b, a), (a * da + b * db) / p,
                                             (a * db - b * da) / p**2)
                         for m in self.modes]).T

    def angular(self, theta):
        return np.array([(sp.mathieu_sem if m.odd else sp.mathieu_cem)(
            m.order, self.q, np.degrees(theta))[0] for m in self.modes])

    def amplitudes(self, bc):
        return -self.boundary_i[bc] / self.boundary_h[bc]

    def scattered_at_lift(self, w, bc):
        t, theta = np.log(abs(w)), np.angle(w)
        h, dh = self.boundary_h
        ratio, _ = self.evolve(self.level, t, np.ones_like(h), dh / h)
        return (self.amplitudes(bc) * h * ratio) @ self.angular(theta)

    def boundary_residual(self, bc):
        theta = np.linspace(0, 2 * np.pi, 127, endpoint=False)
        ax = np.cos(theta) * np.cos(self.incidence)
        by = np.sin(theta) * np.sin(self.incidence)
        inc = np.exp(1j * self.kc * (np.cosh(self.level) * ax + np.sinh(self.level) * by))
        if bc:
            inc *= 1j * self.kc * (np.sinh(self.level) * ax + np.cosh(self.level) * by)
        scat = (self.amplitudes(bc) * self.boundary_h[bc]) @ self.angular(theta)
        return np.max(np.abs(inc + scat))


def lift_two_loops(center, offset):
    # z is in units of the focal half-distance. Follow the LOCAL inverse at
    # each step; taking the principal square root afresh would erase monodromy.
    def roots(z):
        s = np.sqrt(complex(z * z - 1))
        return z + s, z - s

    points = center + offset * np.exp(2j * np.pi * np.arange(1, 257) / 256)
    points[-1] = center + offset
    w = max(roots(points[-1]), key=abs)
    ends = [w]
    for _ in range(2):
        for z in points:
            w = min(roots(z), key=lambda v: abs(v - w))
        ends.append(w)
    return ends


def resonant_shell(ellipse, bc):
    # Match the ce_1 channel, not the whole plane wave. The root itself
    # uses the low-order library radial functions, independently of the solver.
    q, a = ellipse.q, ellipse.level
    j, y = sp.mathieu_modcem1, sp.mathieu_modcem2
    ja, ya = j(1, q, a)[bc], y(1, q, a)[bc]
    b = brentq(lambda t: ja * y(1, q, t)[bc] - ya * j(1, q, t)[bc], 1.04, 1.16,
               xtol=1e-14)
    trace = ellipse.incident(b)[bc] + ellipse.amplitudes(bc) * ellipse.outgoing(b)[bc]
    ce = {m.order: i for i, m in enumerate(ellipse.modes) if not m.odd}
    potential_max = 2 * q * np.cosh(2 * b)
    assert ellipse.eig[ce[8]] > potential_max
    return b, abs(trace[ce[1]]), abs(trace[ce[8]]), np.linalg.norm(trace) / np.sqrt(2)


def run(order):
    ellipse = Ellipse(kc=5.0, level=0.55, incidence=0.37, cutoff=order)
    reach = np.cosh(0.65)
    loops = [(1, reach - 1), (-1, 1 - reach), (0, reach)]
    results = []
    for bc, name in enumerate(("Dirichlet", "Neumann")):
        residual = ellipse.boundary_residual(bc)
        print(f"{name}, order {order}: max original boundary residual {residual:.2e}")
        assert residual < 4e-11
        gaps = []
        for label, (center, offset) in zip(("+focus", "-focus", "both  "), loops):
            lifts = lift_two_loops(center, offset)
            vals = [ellipse.scattered_at_lift(w, bc) for w in lifts]
            physical = (ellipse.amplitudes(bc) * ellipse.outgoing(0.65)[0]) @ (
                ellipse.angular(np.angle(lifts[0])))
            assert abs(physical - vals[0]) < 1e-10
            gap, back = abs(vals[1] - vals[0]), abs(vals[2] - vals[0])
            print(f"  {label}: field change after one loop {gap:.9f}, after two {back:.2e}")
            assert back < 1e-9 and (gap > 1e-2 if center else gap < 1e-9)
            gaps.append(gap)
        b, low, high, rms = resonant_shell(ellipse, bc)
        print(f"  confocal t={b:.10f}: |ce_1 trace|={low:.2e}, |ce_8 trace|={high:.9f},"
              f" angular RMS={rms:.9f}")
        assert low < 2e-10 and high > 1e-3 and rms > 0.1
        results.extend([*gaps[:2], high, rms])
    return results


if __name__ == "__main__":
    coarse, fine = run(32), run(40)
    np.testing.assert_allclose(coarse, fine, rtol=1e-8, atol=1e-9)
