"""Check the simultaneous phase-volume test using exact rational arithmetic."""

from fractions import Fraction as F
from math import factorial


def positive_projection(phase, clock):
    """Angles are measured in turns. Points on the dividing line are excluded."""
    displacement = (phase - clock + F(1, 4)) % 1
    return 0 < displacement < F(1, 2)


def maximum_coverage(clocks):
    """The overlap of open semicircles can attain its maximum between endpoints."""
    boundaries = sorted({(t + shift) % 1 for t, _ in clocks
                         for shift in (-F(1, 4), F(1, 4))})
    ends = boundaries[1:] + [boundaries[0] + 1]
    mids = [(a + b) / 2 for a, b in zip(boundaries, ends)]
    return max(sum(w for t, w in clocks if positive_projection(p, t)) for p in mids)


def check_distribution():
    clocks = [(F(j, 3), 1) for j in range(3)]
    half_width = F(1, 100)
    # Any clock is at most 1/6 turn from one center, whose entire interval
    # therefore lies in its positive semicircle. At a selected clock the
    # other two intervals lie entirely in its negative semicircle.
    assert F(1, 6) + half_width < F(1, 4) < F(1, 3) - half_width
    unknown_volume = F(13, 20)
    interval_mass = F(1, 2)
    total_visible = 3 * interval_mass
    # All volumes have been divided by the volume of one resonant ball.
    one = unknown_volume + interval_mass
    two = maximum_coverage([(F(0), 1), (F(1, 2), 1)]) * unknown_volume + total_visible
    three = maximum_coverage(clocks) * unknown_volume + 3 * interval_mass
    assert one > 1 and two > 2 and three < 3
    for label, cost, target in (("single, lower bound", one, 1),
                                ("opposite pair", two, 2), ("three clocks", three, 3)):
        print(f"{label}: {cost} compared with {target}")


def check_planar_constants():
    # J0 strictly decreases up to x: the alternating J1 series gives
    # J1(t) >= t/2-t^3/16 > 0 for 0<t<=x. After term 1 the absolute
    # terms of J0 decrease, so an odd partial sum gives a lower bound.
    x = F(24048255, 10000000)
    assert x*x < 8
    assert sum((-x*x/4)**n / factorial(n)**2 for n in range(12)) > 0
    pi_lower = F(314159, 100000)
    for radius, rounded_down in [(F(2367, 1000), F(567, 1000)),
                                 (F(238, 100), F(372, 1000))]:
        area = pi_lower * (x*x - radius*radius)
        assert area > rounded_down
        print(f"radius {radius}: one visible sign occupies more than {rounded_down}/k^2")
    double = pi_lower * (2*x*x - F(238, 100)**2)
    assert double > F(1854, 100)
    print("even whole-chamber winding: one visible sign occupies more than 18.54/k^2 at 2.38")


if __name__ == "__main__":
    check_distribution()
    check_planar_constants()
