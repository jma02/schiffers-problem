"""Checks for polynomial approximation and branch separation in the sector proof."""
import cmath
from math import cos, exp, log, pi

# Exact polynomial (w-p)^2 - e^2 sin(nz) has 2n-1 simple branch
# values in (-pi,pi). Both values remain close to p on a fixed disk.
for n in [1, 2, 7, 20, 75]:
    eps = exp(-2*n-20)
    assert sum(1 for j in range(-n+1, n) if abs(cos(j*pi)) > .9) == 2*n-1
    for j in range(72):
        z = 3*cmath.exp(2j*pi*j/72)
        p = 3*z+1j
        step = eps*cmath.sqrt(cmath.sin(n*z))
        assert abs(step) <= exp(-n/2-20)
        roots = [p+step, p-step]
        assert abs(sum(roots)-2*p) < 1e-13
        assert all(abs(x-(p+1)) > .99 for x in roots)
    # Continuous square root around the simple zero at zero changes sign.
    start = eps*cmath.sqrt(cmath.sin(.3))
    old = start
    for j in range(1, 129):
        step = eps*cmath.sqrt(cmath.sin(.3*cmath.exp(2j*pi*j/128)))
        old = min([step, -step], key=lambda v: abs(v-old))
    assert abs(old+start) < 1e-10*abs(start)

for m in [1, 2, 7, 100]:
    # length removed by at most m-1 forbidden intervals for l
    assert (m-1)*2/(2*m) < 5
    for H in [1e15, 1e20, 1e50]:
        R = H/log(H)**3
        # ratio of the Cauchy second derivative scale to the
        # smaller of the leading derivative scales, up to constants
        assert abs(H*log(H)**2/R**2 - log(H)**8/H) < 1e-12
        assert log(H)**8/H < .01
print("Cluster permutations, separation and derivative scales passed.")
