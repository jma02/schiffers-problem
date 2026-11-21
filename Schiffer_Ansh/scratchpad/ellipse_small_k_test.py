"""Check the small-k meridional determinant with the scratchpad point-source solver."""

import math
import sys
from pathlib import Path

scratchpad = next(p for p in Path(__file__).resolve().parents
                  if (p / "ellipse_test.py").is_file())
sys.path.insert(0, str(scratchpad))
from ellipse_test import ellipse_point, solve, traces


def determinant_ratio(k, count, angle, radial_fraction=0.92):
    a, b = 1.5, 0.9
    f = math.sqrt(a * a - b * b)
    wall = math.acosh(a / f)
    d = math.cos(angle), math.sin(angle)
    step = 2 * math.pi / count
    src_a = f * math.cosh(0.56 * wall)
    src_b = f * math.sinh(0.56 * wall)
    sources = [ellipse_point(src_a, src_b, j * step)[:2] for j in range(count)]
    rows, rhs = [], []
    for j in range(count):
        row, inc = traces(ellipse_point(a, b, j * step), sources, k, d, True)
        rows.append(row)
        rhs.append(-inc)
    weights = solve(rows, rhs)

    def evaluate(pt):
        row, inc = traces(pt, sources, k, d, True)
        return inc + sum(w * v for w, v in zip(weights, row))

    residual = max(abs(evaluate(ellipse_point(a, b, (j+0.5)*step))) / k
                   for j in range(count))
    mu = radial_fraction * wall
    theta = angle + math.pi/2
    ct, st = math.cos(theta), math.sin(theta)
    rc, rs = f*math.cosh(mu), f*math.sinh(mu)
    xy = rc*ct, rs*st
    u_mu = evaluate((*xy, rs*ct, rc*st))
    u_theta = evaluate((*xy, -rc*st, rs*ct))
    determinant = u_mu.real*u_theta.imag - u_theta.real*u_mu.imag
    x_theta = -f * math.exp(wall) * math.cosh(mu-wall)
    y_mu = -a*b*math.expm1(-2*(mu-wall))/2
    return determinant / (k**3 * x_theta * y_mu), residual


if __name__ == "__main__":
    print("angle      k      ratio(64)   ratio(88)   residual(88)")
    for angle in (0, 0.37, math.pi/2):
        for k in (0.1, 0.04, 0.016, 0.0064):
            coarse, _ = determinant_ratio(k, 64, angle)
            fine, residual = determinant_ratio(k, 88, angle)
            print(f"{angle:5.2f}  {k:7.4f}   {coarse:9.6f}   "
                  f"{fine:9.6f}   {residual:.2e}")
