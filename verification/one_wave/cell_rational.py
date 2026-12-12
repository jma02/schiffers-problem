"""An integer interval certificate for the finite circular-cell inequalities.

Run with python3 cell_rational.py. Add --controls to test a radius that fails
the continuation inequality and the original singular shape column.

All endpoints below are integers divided by S. Multiplication and division
round outwards. Define B_m(x) = pi Y_m(x)/2 - (gamma + log(a/2)) J_m(x).
The power series for J_0 and the logarithmic Frobenius series for Y_0 give
J_0 = sum t_i and B_0 = log(x/a) J_0 - sum H_i t_i, with H_0 = 0,
H_i = sum_{k=1}^i 1/k and t_i = (-x^2/4)^i/(i!)^2. Differentiating gives
J_1 = -J_0' and B_1 = -B_0'. The ordinary Bessel recurrence gives higher
orders for both sequences because the coefficient subtracted from Y is
independent of x and of the order.

On 3 <= x <= 13, each summand of the four series (unweighted, harmonic,
and the derivatives of both) is bounded in magnitude, for i >= 1, by
v_i = i^2 (169/4)^i/(i!)^2. Indeed H_i <= i and 2i/x <= i. Starting at
i = N, v_{i+1}/v_i = 169/(4i^2) < 1/2, so each tail is at most 2 v_N.
For w = (x-a)/(x+a), |w| <= 5/8 on the same range for x and a. The tail
of log(x/a) = 2 sum_{i>=0} w^(2i+1)/(2i+1), starting at i = K, is at
most 2(5/8)^(2K+1)/(1-25/64) < 4(5/8)^(2K+1). Integer inequalities
below certify that each tail bound is <= 10^-80.

The column J_m(L) B_m(r) - B_m(L) J_m(r) equals (pi/2) X_m(r) in the
notation of cell.py. Thus the determinants reported here equal (pi/2)^2 D_n,
except at n = 2 where the corrected shape gives (pi/2) D_2. The root test
also has the positive factor pi/2. Only the elementary bounds 3 < pi < 4
are needed for the conclusions.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from math import factorial


S = 10**90
N = 100
K = 210
TAIL_DEN = 10**80
ROOT_STARTS = (
    "6.4696202347787155003794441916113621",
    "9.6298370827906962833046026540634084",
    "12.7809286352870508150876509791209493",
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ceil_div(n, d):
    return -((-n) // d)


@dataclass(frozen=True)
class Interval:
    """Closed bounds [lo/S, hi/S]."""

    lo: int
    hi: int

    def __post_init__(self):
        require(self.lo <= self.hi, "reversed interval endpoints")

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        other = box(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __mul__(self, other):
        other = box(other)
        products = [a * b for a in (self.lo, self.hi)
                    for b in (other.lo, other.hi)]
        return Interval(min(products) // S, ceil_div(max(products), S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        require(other.lo > 0 or other.hi < 0, "division by interval containing zero")
        pairs = [(a * S, b) for a in (self.lo, self.hi)
                 for b in (other.lo, other.hi)]
        return Interval(min(n // d for n, d in pairs),
                        max(ceil_div(n, d) for n, d in pairs))

    def __lt__(self, other):
        return self.hi < box(other).lo

    def __gt__(self, other):
        return self.lo > box(other).hi

    def away_from_zero(self, bound):
        return self > bound or self < -box(bound)

    def display(self, places=12):
        """Decimal endpoints rounded outwards for display."""
        units = 10**places

        def fmt(k):
            whole, frac = divmod(abs(k), units)
            return f"{'-' if k < 0 else ''}{whole}.{frac:0{places}d}"

        return f"[{fmt(self.lo * units // S)}, {fmt(ceil_div(self.hi * units, S))}]"


def box(value):
    if isinstance(value, Interval):
        return value
    q = Fraction(value) * S
    return Interval(q.numerator // q.denominator, ceil_div(q.numerator, q.denominator))


def check_tails():
    require(2 * 169 < 4 * N**2, "geometric Bessel tail ratio")
    require(2 * N**2 * 169**N * TAIL_DEN <= 4**N * factorial(N)**2,
            "Bessel tail magnitude")
    require(4 * 5**(2*K+1) * TAIL_DEN <= 8**(2*K+1), "logarithm tail magnitude")


def bessel(x, a, order=1):
    require(3 * S <= x.lo <= x.hi <= 13 * S, "argument outside series bounds")
    require(3 * S <= a.lo <= a.hi <= 13 * S, "log origin outside series bounds")
    tail = Interval(-ceil_div(S, TAIL_DEN), ceil_div(S, TAIL_DEN))
    z = -(x*x) / 4
    term, harmonic = box(1), box(0)
    j0, j0_prime = box(1), box(0)
    h_sum, h_prime = box(0), box(0)
    for i in range(1, N):
        term = term * z / (i*i)
        harmonic += box(1) / i
        derivative = 2 * i * term / x
        j0 += term
        j0_prime += derivative
        h_sum += harmonic * term
        h_prime += harmonic * derivative
    j0 += tail
    j1 = -j0_prime + tail
    h_sum += tail
    h_prime += tail

    w = (x-a) / (x+a)
    w_squared = w*w
    power, log_ratio = w, box(0)
    for i in range(K):
        log_ratio += 2 * power / (2*i+1)
        power *= w_squared
    log_ratio += tail
    j = [j0, j1]
    b = [log_ratio * j0 - h_sum, log_ratio * j1 - j0/x + h_prime]
    for m in range(1, order):
        for values in (j, b):
            values.append(2 * m * values[m] / x - values[m-1])
    return j, b


def verify(h_value="3.27489", singular_shape=False):
    check_tails()
    a, h, T = map(box, ("3.2749", h_value, "12.78090"))
    ja, ba = bessel(a, a, 14)
    # gamma >= 0 follows from the elementary integral bounds on H_n.
    # Since a > 2, positive J_1(a) and B_1(a) imply positive Y_1(a).
    require(ja[1] > 0 and ba[1] > 0, "core positivity and normalization")

    def radial(x):
        jx, bx = bessel(x, a)
        return ja[1]*bx[1] - ba[1]*jx[1]

    roots = []
    for start in ROOT_STARTS:
        lo = box(start)
        hi = lo + box("1e-34")
        require(radial(lo) * radial(hi) < 0, f"radial root bracket at {start}")
        roots.append(Interval(lo.lo, hi.hi))
    b, c, L = roots
    require(0 < h < a < b < c < T < L < box("12.781"), "cell ordering")
    # For u = sqrt(x) Z_1(x), u'' + (1-3/(4x^2))u = 0. Integration
    # between zeros and the Dirichlet Poincare inequality give spacing > pi.
    # This also applies from zero for J_1, where u is O(x^(3/2)).
    # J_1 is positive just to the right of zero and its positive roots are
    # simple. J_1(a)>0 and a<2*pi therefore put a before its first root.
    # The three sign changes and L-a<4*pi leave no room for a fourth root.
    require(a < 2*3 and L-a < 4*3, "Sturm zero-count bounds")
    continuation = b*b/h
    require(c < continuation, "radial order c < b^2/h")
    gap = T - continuation
    require(gap > 0, "continuation inequality b^2/h < T")
    require(gap > box("1.69e-5") and L-T > box("2.86e-5"), "published gap bounds")

    jb, bb = bessel(b, a, 14)
    jL, bL = bessel(L, a, 14)
    for m in range(13):
        require(jL[m].away_from_zero("1e-6"), f"Dirichlet resonance at order {m}")

    def column(m, jr, br):
        return jL[m] * br[m] - bL[m] * jr[m]

    def shape(jr):
        return jr[1]/jL[1] - jr[3]/jL[3]

    for jr, br in ((ja, ba), (jb, bb)):
        col = column(1, jr, br)
        require(-box("1e-17") < col < box("1e-17") and col.lo <= 0 <= col.hi,
                "singular column enclosure")

    dets = []
    for n in range(1, 14):
        corrected = n == 2 and not singular_shape
        left_a = shape(ja) if corrected else column(n-1, ja, ba)
        left_b = shape(jb) if corrected else column(n-1, jb, bb)
        det = left_a * column(n+1, jb, bb) - left_b * column(n+1, ja, ba)
        # pi/2 < 2, so this threshold implies |D_n| > 10^-7 before scaling.
        require(det.away_from_zero((2 if corrected else 4) * box("1e-7")),
                f"degenerate order {n}")
        dets.append(det)
    return roots, gap, L-T, dets


def controls():
    for kwargs, expected in (({"h_value": "3.27"}, "continuation inequality b^2/h < T"),
                             ({"singular_shape": True}, "degenerate order 2")):
        try:
            verify(**kwargs)
        except ArithmeticError as error:
            if str(error) != expected:
                raise
            print(f"Control rejected as expected ({expected})")
        else:
            raise ArithmeticError(f"control unexpectedly passed ({expected})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Verify the finite circular-cell inequalities.")
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    roots, gap, outer_gap, dets = verify()
    for name, root in zip(("b", "c", "L"), roots):
        print(f"{name} in {root.display(34)}")
    print(f"T - b^2/h in {gap.display()}")
    print(f"L - T in {outer_gap.display()}")
    for n, det in enumerate(dets, 1):
        print(f"scaled D_{n:02d} in {det.display()}")
    print("Finite cell rational checks passed")
    if args.controls:
        controls()
