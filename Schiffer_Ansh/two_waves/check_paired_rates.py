"""Area and complex translation checks for the rate gap."""
from fractions import Fraction as F
from math import atan2, exp, log, pi, sqrt
import cmath

# Ratio (1+c)/(1-c) equals 5 at c=2/3. The scaled displacement
# D/K divided by zero-free width 1/sqrt(D) has exponent 3c/2 - 1.
for j in range(1, 120):
    c = F(j, 120)
    ratio = (1+c)/(1-c)
    assert (ratio < 5) == (3*c/2 < 1)
    assert (ratio == 5) == (j == 80)
    if j < 80:
        a = (2*c+F(2, 3))/3
        b = (a+F(2, 3))/2
        assert c < a < b < F(2, 3) and 1-a > b/2

# Map the disk onto the right half-plane with the origin going to M.
# Integrating log|(w+M)/(w-M)| in the imaginary direction gives
# pi*(Re w+M - |Re w-M|), hence the area density min(Re w,M).
def primitive(y, a):
    return y*log(y*y+a*a)-2*y+2*a*atan2(y, a)


for M in [.25, 3., 12.]:
    for x in [.5, 4., 20., 55.]:
        L = 10000.
        density = (primitive(L, x+M)-primitive(L, abs(x-M)))/(2*pi)
        assert 0 < min(x, M)-density < 1.01*2*x*M/(pi*L)

# Exact complex Gaussian with a linear log amplitude. Translate the contour
# before numerical integration even when the real contour oscillates rapidly.
n = 3000
for angle in [-.09, 0, .08]:
    K = 1e10
    T = K*cmath.exp(1j*angle)
    D = K**.62
    shift = 1j*D/T
    assert abs(shift) < 1/sqrt(D)
    phase = lambda t: -T*t*t/2+1j*D*t
    def integrand(y):
        return cmath.exp(phase(shift+y/sqrt(K))-phase(shift))
    val = sum(integrand(-12+(j+.5)*24/n) for j in range(n))
    val *= (24/n)*cmath.sqrt(T/(2*pi*K))
    assert abs(val-1) < 1e-10
print("119 rate comparisons, 12 Green density and 3 complex Gaussian tests passed.")
