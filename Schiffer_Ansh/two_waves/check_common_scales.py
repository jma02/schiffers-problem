"""Deterministic consistency checks. The asymptotic estimates are in the note."""
from math import exp, log
from fractions import Fraction as F


def radius_shift():
    # Unit level bins with a jump of arbitrary location. Keep the shift in
    # the old radius, and allow an upward jump in the new function.
    beta = 2/3
    gamma = 0.75
    count = 0
    for m in range(19, 140):
        old_cap = m + 1 + gamma/2*(m+1)**beta
        high = m + gamma*m**beta
        assert old_cap < high
        width = 2*exp(-m/4)
        for fraction in (0.0, 0.2, 0.5, 0.99):
            old = m + fraction
            shift = 2*exp(-old/4)
            for slope in (0, 0.2, 1, 10):
                def next_level(x):
                    return m + slope*x + (2*gamma*old**beta if x >= 0 else 0)
                exceptions = []
                for j in range(-128, 129):
                    x = width*j/64
                    if (next_level(x+shift) > old+gamma*old**beta and
                            next_level(x) < old+gamma/2*old**beta):
                        exceptions.append(x)
                assert exceptions and min(exceptions) >= -width
                assert max(exceptions) < 0
                count += 1
    print(count, "discontinuous radius comparisons passed")


def exponents():
    for beta in (F(1, 2), F(51, 100), F(2, 3), F(4, 5), F(99, 100)):
        power = (1-beta)/beta
        assert (power < 1) == (beta > F(1, 2))
        for L in (10, 100, 1000, 10000):
            b = float(beta)
            inc = L**b
            diff = (L+inc)**(1-b)-L**(1-b)
            assert 0.49*(1-b) < diff < 1.01*(1-b)
    print("Cutoff exponents and increments passed")


def example():
    logs = [2**j*log(2) for j in range(1, 34)]
    costs = [x**(2/3) for x in logs]
    assert all(abs(b/a - 2**(2/3)) < 1e-13 for a, b in zip(costs, costs[1:]))
    assert all((x-2*z) > x/2 for x, z in zip(logs[7:], costs[7:]))
    assert all(z < x/100 for x, z in zip(logs[-4:], costs[-4:]))
    print("Example tail, logarithmic area, and coefficient checks passed")


if __name__ == "__main__":
    radius_shift()
    exponents()
    example()
