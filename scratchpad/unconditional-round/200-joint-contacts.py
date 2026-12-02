"""Joint-contact certificates at native electrical radius 2.33."""
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from itertools import permutations
from math import comb
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from soft_disk_cert_ia import Cx, Iv, const, sincos

trace = import_module("162-trace")
hankel = import_module("164-hankel")
NATIVE = F(233, 100)
KAPPA = F(13, 50)


def interval(lo, hi):
    return Iv(const(lo).lo, const(hi).hi)


@lru_cache(maxsize=128)
def radial_values(r, order):
    return [
        Cx(interval(F(j[0], hankel.SCALE), F(j[1], hankel.SCALE)),
           interval(F(y[0], hankel.SCALE), F(y[1], hankel.SCALE)))
        for j, y in hankel.point_enclosure(r, order)
    ]


def determinant(rows):
    result = Cx(Iv(0))
    for perm in permutations(range(len(rows))):
        inversions = sum(p > q for i, p in enumerate(perm) for q in perm[i+1:])
        term = Cx(Iv((-1) ** inversions))
        for i, j in enumerate(perm):
            term *= rows[i][j]
        result += term
    return result


def check_geometry():
    # An axial ellipse has support cx*vx + sqrt(ax^2*vx^2+ay^2*vy^2).
    facets = [(1, 0, F(61, 8)), (F(1, 4), 1, F(83, 16)),
              (F(-3, 16), 1, F(73, 16)), (F(1, 8), 1, F(77, 16)),
              (F(-3, 8), 1, F(77, 16)), (-1, 1, F(57, 8)),
              (F(-3, 2), 1, F(77, 8))]
    for cx, ay2 in [(F(5, 2), F(4)), (F(1), F(200, 13))]:
        assert F(13, 4)**2 < 4*ay2 < 64
        for vx, vy, bound in facets:
            residual = bound - cx*vx
            assert residual > 0 and residual**2 > 16*vx**2 + ay2*vy**2


def axial_jet_system():
    matrix, rhs = [], []
    for xn, direction in [(5, 1), (-3, -1)]:
        r = F(abs(xn))
        h = radial_values(r, 7)
        sine, cosine = sincos(Iv(xn))
        plane = Cx(cosine, sine)
        pressure, curvature = [], []
        for n in range(7):
            factor = (1 if n == 0 else 2) * direction**n
            hp = h[n] * const(n/r) - h[n + 1]
            pressure.append(h[n] * factor)
            curvature.append((hp * const(1/r - KAPPA) - h[n] * const((n/r)**2)) * factor)
        matrix.extend([pressure, curvature])
        rhs.extend([-plane, plane.timesi() * const(KAPPA * direction)])
    return matrix, rhs


def fixed_coefficients(t):
    return [Cx(const("-0.32249367520"), const("-0.15825776455")),
            Cx(const("0.05676294789"), const("0.02597054729")),
            Cx(t, const("0.01226341488"))]


def two_axial_contacts():
    """Two full second-order jets, the optical equality, and every real energy."""
    ratios = [interval(*y) / interval(*j) for j, y in trace.bessel_rows(NATIVE, 6)]
    matrix, rhs = axial_jet_system()
    low = [row[:4] for row in matrix]
    det = determinant(low)
    assert det.abslo() > 0

    def moments(t):
        free = fixed_coefficients(t)
        target = [v - sum((w*b for w, b in zip(row[4:], free)), Cx(Iv(0)))
                  for row, v in zip(matrix, rhs)]
        coeffs = []
        for j in range(4):
            replaced = [[target[i] if k == j else low[i][k] for k in range(4)]
                        for i in range(4)]
            coeffs.append(determinant(replaced) / det)
        optical, energy, harmonic = Iv(0), Iv(0), Cx(Iv(0))
        for n, (b, s) in enumerate(zip(coeffs + free, ratios)):
            w = 1 if n == 0 else 2
            rel = b.timesi(-n)
            optical += (b.abs2() + rel.re) * w
            energy += (-s * b.abs2() + rel.im) * w
            harmonic += (b * b * Cx(s, Iv(-1)) - b.timesi(n+1)) * w
        return optical, energy + Iv(harmonic.absup()), coeffs + free

    mid, step = F("0.03572207826"), F(1, 10**7)
    lo, hi = mid - step, mid + step
    opt_lo = moments(const(lo))[0]
    opt_hi = moments(const(hi))[0]
    _, all_phases, coefficients = moments(interval(lo, hi))
    print(f"Axial contacts. Optical at endpoints [{opt_lo.lo:.10g}, {opt_lo.hi:.10g}] "
          f"and [{opt_hi.lo:.10g}, {opt_hi.hi:.10g}].")
    print(f"On their whole interval Q + |C| < {all_phases.hi:.8g}.")
    assert opt_lo.hi < 0 < opt_hi.lo or opt_hi.hi < 0 < opt_lo.lo
    assert all_phases.hi < -0.05386

    # The first additional real obstruction comes from the fourth derivative
    # of a wall graph. Helmholtz expresses it using normal derivatives only.
    for x, d in [(5, 1), (-3, -1)]:
        hh = radial_values(F(abs(x)), 10)
        sine, cosine = sincos(Iv(x))
        plane = Cx(cosine, sine)
        normal = []
        for j in range(1, 5):
            derivative = plane.timesi(d*j)
            for n, b in enumerate(coefficients):
                hp = Cx(Iv(0))
                for m in range(j + 1):
                    k = n-j+2*m
                    parity = -1 if k < 0 and k % 2 else 1
                    hp += hh[abs(k)] * (parity * (-1)**m * comb(j, m) / 2**j)
                derivative += b * hp * ((1 if n == 0 else 2) * d**n)
            normal.append(derivative)
        first, second, third, fourth = normal
        check = fourth + third * const(6*KAPPA) + second * const(2+3*KAPPA**2)
        residual = first.re*check.im - first.im*check.re
        print(f"Fourth-order determinant at x={x} in "
              f"[{residual.lo:.7g}, {residual.hi:.7g}].")
        assert residual.lo > 0 or residual.hi < 0



def reading(box, order):
    """Cos/sin symbols of alpha U + beta (tx U_x + ty U_y) on a polar box."""
    rlo, rhi, cosine, sine, tx, ty, alpha, beta = box
    r = interval(rlo, rhi)
    rad = tx * cosine + ty * sine
    ang = -tx * sine + ty * cosine
    halfwidth = const((rhi - rlo) / 2)
    hmid = radial_values((rlo + rhi) / 2, order + 1)
    hleft = radial_values(rlo, order + 2)

    def inflate(z, err):
        e = Iv(-err.hi, err.hi)
        return Cx(z.re + e, z.im + e)

    sn, cn = Iv(0), Iv(1)
    even, odd = [], []
    for n in range(order + 1):
        # Nicholson monotonicity, H'=(H_{n-1}-H_{n+1})/2, and the
        # twice iterated derivative recurrence bound the Taylor remainders.
        h = inflate(hmid[n], halfwidth * hleft[n+1].absup())
        hprime_mid = -hmid[1] if n == 0 else (hmid[n-1] - hmid[n+1]) * 0.5
        hp = inflate(hprime_mid, halfwidth * hleft[n+2].absup())
        rr, aa = alpha*h + beta*hp*rad, beta*h*(n/r)*ang
        even.append(rr*cn - aa*sn)
        odd.append(rr*sn + aa*cn)
        sn, cn = sn*cosine + cn*sine, cn*cosine - sn*sine
    sl, cl = sincos(r * cosine)
    incident = (Cx(cl, sl) * (alpha + beta.timesi()*tx)).re
    # Euclidean norm across both angular basis entries, bounded by
    # growth |H_n(min r)| (1+n/min r) at every omitted angular order.
    growth = Iv(alpha.absup()) + Iv(beta.absup()) * (Iv(rad.mag()) + Iv(ang.mag()))
    return incident, even, odd, growth


def joint_lower_bound(boxes, lam=16, order=16):
    """Infimum bound for energy plus twice a sum of contact functionals."""
    return complete_square([reading(box, order) for box in boxes],
                           min(box[0] for box in boxes), lam, order)


def complete_square(reads, anchor, lam, order):
    [(lam_iv, weights, _)], tail = trace.trace_data(NATIVE, [lam], anchor, order)
    value = sum((2 * item[0] for item in reads), Iv(0))
    half = Cx(lam_iv, Iv(-1)) * 0.5
    for n, weight in enumerate(weights):
        fc = sum((item[1][n] for item in reads), half.timesi(-n))
        fs = sum((item[2][n] for item in reads), Cx(Iv(0)))
        value -= weight * (fc.abs2() + fs.abs2())
    grow = sum((item[3] for item in reads), Iv(0))
    length = Iv(half.absup())
    return value - (length.sqr()*tail[0, 0] + 2*length*grow*tail[1, 1]
                    + grow.sqr()*tail[2, 2])


def single_transverse_contact():
    # At (0,4) the pressure and horizontal-derivative symbols are
    # orthogonal in each order. The same scalar ellipsoid admits either tip.
    [(lam, weights, _)], _ = trace.trace_data(NATIVE, [16], F(4), 16)
    half = Cx(lam, Iv(1)) * 0.5
    mean_p, mean_x = Cx(Iv(1)), Cx(Iv(0), Iv(1))
    norm_p, norm_x, budget = Iv(0), Iv(0), Iv(0)
    for n, h in enumerate(radial_values(F(4), 4)):
        q = weights[n]
        center = -half.timesi(n) * q
        cs = (1, 0, -1, 0)[n % 4]
        sn = (0, 1, 0, -1)[n % 4]
        mean_p += center * h * cs
        mean_x += center * h * (n*sn/4)
        norm_p += q * h.abs2()
        norm_x += q * h.abs2() * (n/4)**2
        budget += q * half.abs2()
    minimum = mean_p.abs2()/norm_p + mean_x.abs2()/norm_x - budget
    print(f"Separate transverse contact. The order-four minimum in the "
          f"same scalar energy is below {minimum.hi:.8g}.")
    assert minimum.hi < -7.65


def transverse_pair():
    # Concavity in the two independent tangent slopes reduces each to
    # its endpoints. Array broadcasting checks every pair of polar cells.
    order, divisions = 16, 8
    dr, tilt, slope = F(1, 16), F(1, 32), F(1, 32)
    alpha, beta = Cx(Iv(9), const("-0.32")), Cx(const("-0.89"), const("-19.9"))
    reads = []
    for direction in (1, -1):
        patches = []
        for i in range(divisions):
            rlo = 4 - dr + 2 * dr * i/divisions
            rhi = rlo + 2 * dr/divisions
            for j in range(divisions):
                lo = -tilt + 2 * tilt * j/divisions
                cosine = interval(lo, lo + 2*tilt/divisions)
                sine = (1 - cosine.sqr()).sqrt() * direction
                for sign in (-1, 1):
                    patches.append(reading((rlo, rhi, cosine, sine, Iv(1),
                                            const(sign*slope), alpha, beta), order))
        shape = (-1, 1) if direction == 1 else (1, -1)

        def stack(xs):
            return Iv(np.asarray([x.lo for x in xs]).reshape(shape),
                      np.asarray([x.hi for x in xs]).reshape(shape))

        def group(column):
            polar = [p[column] for p in patches]
            return [Cx(stack([z.re for z in row]), stack([z.im for z in row]))
                    for row in zip(*polar)]

        reads.append((stack([p[0] for p in patches]), group(1), group(2),
                      stack([p[3] for p in patches])))
    lower = complete_square(reads, 4-dr, 16, order)
    minimum = np.min(lower.lo)
    print(f"Transverse pairs. On {lower.lo.size} products the least "
          f"square-completion lower bound is {minimum:.8g}.")
    assert minimum > 0.42


if __name__ == "__main__":
    check_geometry()
    two_axial_contacts()
    single_transverse_contact()
    transverse_pair()
