"""Exact certificate for one-wave uniqueness when kR < 23/25 in 2D.

See quantitative-trace.md.  All proof computations use rational intervals;
printed bounds also round upward.  No third-party dependencies.

Run: python3 -I scratchpad/quantitative_m2_cert.py
"""

from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from disk_equator import EULER, I, PI, ln_bounds, usqrt  # noqa: E402
from disk_exterior import K, hankel_box  # noqa: E402


def verify_constants():
    """Check the imported decimal enclosures by rational series."""
    def atan_bounds(z, terms=32):
        value = sum((-1)**j * z**(2*j+1) / (2*j+1)
                    for j in range(terms))
        following = (-1)**terms * z**(2*terms+1) / (2*terms+1)
        return I(min(value, value+following), max(value, value+following))

    # Machin's identity; alternating remainders bound both arctangents.
    pi = 16*atan_bounds(F(1, 5)) - 4*atan_bounds(F(1, 239))
    assert PI[0] <= pi.lo <= pi.hi <= PI[1]

    # Euler--Maclaurin: the remainder has the next term's sign and is
    # smaller than it.  gamma = H_m - log(m) - 1/(2m) + Bernoulli terms.
    m = 64
    harmonic = sum(F(1, j) for j in range(1, m+1))
    correction = F(1, 12*m**2) - F(1, 120*m**4) \
        + F(1, 252*m**6) - F(1, 240*m**8)
    gamma = I(harmonic-F(1, 2*m)+correction) - I(*ln_bounds(F(m))) \
        + I(0, F(1, 132*m**10))
    assert EULER[0] <= gamma.lo <= gamma.hi <= EULER[1]


def verify_spectral_radius(P):
    """Prove P < j_{1,1}, without a tabulated Bessel zero.

    J_1(t)/(t/2) is bounded below by its degree-7 alternating partial
    sum in y=t^2/4.  Positive Bernstein coefficients prove positivity
    throughout 0 <= y <= P^2/4, not merely at the endpoint.
    """
    assert 0 < P <= 4
    degree = 7
    upper = P*P/4
    # Terms decrease from index 1 onward for y <= 4.  The remainder
    # after index 7 is positive by the alternating series theorem.
    coefficients = [F((-1)**j, factorial(j)*factorial(j+1))
                    for j in range(degree+1)]
    bernstein = [sum(coefficients[j]*upper**j*F(comb(i, j), comb(degree, j))
                     for j in range(i+1)) for i in range(degree+1)]
    assert min(bernstein) > 0, "could not prove P < j_{1,1}"
    return min(bernstein)


def enclose_bound(x=F(23, 25), lam=F(3, 2), P=F(19, 5)):
    """Enclose the completed-square bound, including all infinite tails.

    Returns a rational upper bound even when it is >= 1; callers must
    separately check the strict inequality before claiming uniqueness.
    The restriction x <= 1 makes all high-order weight bounds elementary.
    """
    x, lam, P = F(x), F(lam), F(P)
    assert 0 < x <= 1 and lam >= 0 and x < P <= 4
    spectral_margin = verify_spectral_radius(P)
    Jx, Yx = hankel_box(x, x)
    Jp, Yp = hankel_box(P, P)
    pi = I(*PI)
    sums = [I(0), I(0), I(0)]
    for n in range(K+1):
        assert Jx[n].lo > 0
        denominator = lam*Jx[n] - Yx[n]
        assert denominator.lo > 0, "nonpositive trace weight"
        q = Jx[n]/denominator
        hp2 = Jp[n].sq() + Yp[n].sq()
        hp_upper = usqrt(hp2.hi)
        weight = 1 if n == 0 else 2
        sums[0] += weight*q
        sums[1] += weight*q*hp_upper
        sums[2] += weight*q*hp2

    # q_n = 2/(pi |H_n(x)|^2 b_n), b_n >= n-x for n>=1.
    # Nicholson + the recurrence yield, for n>=K,
    #   1/|H_{n+1}(x)| <= a/|H_n(x)|,
    #   |H_{n+1}(P)|/|H_{n+1}(x)| <= r |H_n(P)|/|H_n(x)|.
    # Both ratios decrease as n increases.
    a = 1/(2*K/x - 1)
    r = (2*K/P + 1)*a
    assert 0 < a < 1 and 0 < r < 1
    hx2_lower = (Jx[K].sq() + Yx[K].sq()).lo
    hp2_upper = (Jp[K].sq() + Yp[K].sq()).hi
    assert hx2_lower > 0
    hp_upper = usqrt(hp2_upper)
    base = 4/(PI[0]*(K+1-x)*hx2_lower)
    ratios = [a*a, a*r, r*r]
    factors = [F(1), hp_upper, hp2_upper]
    tails = [base*factor*ratio/(1-ratio)
             for factor, ratio in zip(factors, ratios)]
    upper = [total.hi+tail for total, tail in zip(sums, tails)]
    bound = usqrt(1+lam*lam)/2 * (usqrt(upper[0]*upper[2])+upper[1])
    return dict(x=x, lam=lam, P=P, bound=bound, sums=upper, tails=tails,
                spectral_margin=spectral_margin)


def certify():
    verify_constants()
    result = enclose_bound()
    assert result["bound"] < F(999, 1000)
    return result


def certify_paper_table():
    """Check the simpler two-sum pressure bound used in the short paper."""
    rows = [
        (F("0.51"), F(1), F(2), F("0.989"), F("0.320"), F("0.80")),
        (F("0.92"), F("1.5"), F("3.8"), F("1.341778"), F("0.228809"), F("0.999")),
    ]
    for radius, lam, outer, t0_upper, t2_upper, claimed in rows:
        result = enclose_bound(radius, lam, outer)
        t0, _, t2 = result["sums"]
        assert t0 < t0_upper and t2 < t2_upper
        assert (1 + lam**2) * t0_upper * t2_upper < claimed**2
        print(f"  Paper table: a={radius}, R={outer}, "
              f"|scattered pressure| < {upward_decimal(claimed, 3)}")


def upward_decimal(value, places=12):
    """Print a nonnegative rational upper bound without rounding it down."""
    assert value >= 0
    scale = 10**places
    numerator = value.numerator*scale
    rounded = (numerator+value.denominator-1)//value.denominator
    return f"{rounded//scale}.{rounded % scale:0{places}d}"


if __name__ == "__main__":
    result = certify()
    print("2D soft one-wave certificate: kR < 23/25, lambda = 3/2, k rho = 19/5")
    for j, (total, tail) in enumerate(zip(result["sums"], result["tails"])):
        print(f"  T{j} <= {upward_decimal(total)}  (orders > {K}: <= {upward_decimal(tail, 18)})")
    print(f"  scattered-field bound <= {upward_decimal(result['bound'])} < 999/1000 < 1")
    print("  CERTIFIED: P < j_{1,1}; all soft rivals identified by one wave")
    certify_paper_table()
