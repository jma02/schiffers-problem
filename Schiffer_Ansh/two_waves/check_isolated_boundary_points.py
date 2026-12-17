"""Illustrate the interval bound and flat profile. No numerical PDE assumption."""
from math import ceil, exp, pi, sin

# For the profile exp(-1/u^2) each derivative equals exp(-1/u^2)
# times a polynomial in 1/u. Test the recursion including the first two.
coeff = {0:1}
for j in range(1, 21):
    next_coeff = {}
    for n, c in coeff.items():
        next_coeff[n+3] = next_coeff.get(n+3, 0) + 2*c
        if n:
            next_coeff[n+1] = next_coeff.get(n+1, 0) - n*c
    coeff = {n:c for n, c in next_coeff.items() if c}
    assert max(coeff) == 3*j and coeff[3*j] == 2**j
    if j == 2:
        assert coeff == {6:4, 4:-6}

# Hypothetical arc lengths in arbitrary units, not proved thresholds.
for speed, length in [(1.1, 0.2), (4.0, 1.0), (1.5, 0.004)]:
    N = max(3, ceil(4*pi*speed/length))
    step = 2*pi/N
    # Allow each marker to move independently by up to step/8.
    assert speed*(step+2*step/8) < length
    mid = step/2
    assert abs(exp(-1/sin(N*mid/2)**2)-exp(-1)) < 1e-14
    print("speed bound",speed,"example length",length,"marker count",N)
print("Flat profile recursion and spacing inequalities passed.")
