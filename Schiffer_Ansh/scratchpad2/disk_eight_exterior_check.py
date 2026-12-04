"""Enclose the unit Dirichlet disk total at k=8 on its entire exterior.

Requires python-flint. The angular mean is not used: the incident field has
amplitude one. The radial coordinate in this calculation is x=8|position|.
"""

import sys
from functools import lru_cache
from math import factorial
from pathlib import Path

try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / ".publication" / "beam-validation-deps"))
    from flint import acb, arb, ctx


ctx.prec = 160
N = 36
I = acb(0, 1)
PI = arb.pi()
SMALL = arb(1) / 10**9
MARGIN = arb(45) / 1000


def hankels(x):
    x = arb(x)
    modes = [acb(x.bessel_j(n), x.bessel_y(n)) for n in (0, 1)]
    for n in range(1, N):
        modes.append(2 * n * modes[-1] / x - modes[-2])
    return modes


BASE = hankels(8)
COEFF = [-(1 + (n > 0)) * I ** n * BASE[n].real / BASE[n] for n in range(N)]


def derivative_bounds():
    # Nicholson's formula makes |H_n(x)| decreasing in x and increasing in n.
    # Sonine's bound gives |J_n(8)| <= 4^n/n!. All omitted derivative
    # majorants below are bounded by (1+n)^4 times this modal bound.
    tail = arb(2) * (1+N)**4 * 4**N / factorial(N)
    tail /= 1 - arb(4)/(N+1) * (arb(N+2)/(N+1))**4
    assert tail < SMALL
    assert abs(BASE[1]) < 2 * abs(BASE[0])
    xx = tt = xxx = xtt = arb(0)
    for n in range(N):
        a = (1+(n>0)) * abs(BASE[n].real)
        d = 1 + arb(n)/8 if n else 2
        # H' = H_{n-1}-nH_n/x; differentiate the Bessel equation for H'''.
        xx += a * (1 + arb(n*n)/64 + d/8)
        tt += a * n*n
        xxx += a * ((1 + arb(2+n*n)/64)*d + arb(1)/8 + arb(3*n*n)/512)
        xtt += a * n*n*d
    assert xx + tail < 8 and tt + tail < 147
    assert xxx + tail < 14 and xtt + tail < 285
    # On [8,16], W=U/(x-8)=integral_0^1 U_x(8+t(x-8))dt.
    # |W_xx| <= (1+14)/3, |W_tt| <= 1+3x+x²+285 <= 590 (t=angle).
    # Everywhere |U_xx| <= 9, |U_tt| <= 147+x+x²; for S=U-incident,
    # |S_xx| <= 8 and |S_tt| <= 147.


@lru_cache(maxsize=None)
def radial(x, near):
    h = hankels(x)
    if not near:
        return tuple(c * h[n] for n, c in enumerate(COEFF))
    if x == 8:
        return tuple(c * (-h[1] if n == 0 else h[n-1]-n*h[n]/8)
                     for n, c in enumerate(COEFF))
    return tuple(c * (h[n] - BASE[n]) / (arb(x)-8) for n, c in enumerate(COEFF))


@lru_cache(maxsize=None)
def angular(y):
    cosine = (PI*y).cos()
    values = [arb(1), cosine]
    for n in range(2, N):
        values.append(2*cosine*values[-1]-values[-2])
    return tuple(values)


@lru_cache(maxsize=200000)
def sample(x, y, near):
    cosine = angular(y)[1]
    wave = (I*x*cosine).exp()
    scattered = sum((z*c for z, c in zip(radial(x, near), angular(y))), acb(0))
    if near:
        plane = I*cosine*wave if x == 8 else (wave-(8*I*cosine).exp())/(arb(x)-8)
        return plane + scattered, arb(0)
    return wave + scattered, abs(scattered)


def verify_box(x0, x1, y0, y1, near):
    corners = [sample(x, y, near) for x in (x0, x1) for y in (y0, y1)]
    dx2 = arb(x1-x0)**2 / 8
    dt2 = (PI*(y1-y0))**2 / 8
    # Tensor-product linear interpolation has sup error at most
    # (dx² sup|f_xx| + dt² sup|f_tt|)/8; both linear interpolants
    # are convex combinations, so the same formula applies to complex fields.
    scatter_max = max(float(s) for _, s in corners)
    if not near and all(s + 8*dx2 + 147*dt2 + SMALL < 1-MARGIN for _, s in corners):
        return 1
    mx, mt = (5, 590) if near else (9, 147+arb(x1)+arb(x1)**2)
    error = mx*dx2 + mt*dt2 + SMALL + (MARGIN/8 if near else MARGIN)
    phase = sum((z for z, _ in corners), acb(0)).conjugate()
    if all((phase*z).real > abs(phase)*error for z, _ in corners):
        return 1
    if not near and scatter_max < .97:
        mx, mt = 8, 147  # A floating heuristic only selects a split direction.
    if mx*dx2 > mt*dt2:
        mid = (x0+x1)/2
        assert x0 < mid < x1
        return verify_box(x0, mid, y0, y1, near) + verify_box(mid, x1, y0, y1, near)
    mid = (y0+y1)/2
    assert y0 < mid < y1
    return verify_box(x0, x1, y0, mid, near) + verify_box(x0, x1, mid, y1, near)


def certify():
    derivative_bounds()
    h = hankels(112)
    assert sum(abs(c*z) for c, z in zip(COEFF, h)) + SMALL < 1-MARGIN
    # Global far exterior follows from the same Nicholson monotonicity.
    near_boxes = verify_box(8., 16., 0., 1., True)
    print(f"Near-wall verification passed on {near_boxes} boxes", flush=True)
    far_boxes = 0
    for x in range(16,112,2):
        far_boxes += verify_box(float(x), float(x+2), 0., 1., False)
    print(f"Finite exterior verification passed on {far_boxes} boxes", flush=True)
    print("Certified |U| > .045 min(1,r-1) for r>1 and |dU/dr| > .045 at r=1.")


if __name__ == "__main__":
    certify()
