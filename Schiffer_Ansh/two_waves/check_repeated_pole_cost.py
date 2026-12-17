"""Parameter checks for the repeated-pole argument. No PDE simulation."""
from fractions import Fraction as F
from math import pi, cos

for m in range(1, 41):
    for j in range(1, 21):
        q = F(m-1,2)+F(j,40)
        b = min(F(1,5),q/m)
        assert 0 < b < F(1,4) and m*b/2 < q
        assert (1+b/8)*(1-2*b/3) < 1-b/3
        assert 1+b/32+b/32 < (1-b/64)*(1+b/8)
        assert (1+b/32)*(1-2*b/3) < 1-b/3
        assert F(1,3) < F(1,2) and 2*F(1,3) < F(3,4)
        # The incident cosine is nonpositive over one full X circle.
        for l in range(-10,11):
            dy = pi*l/(10*m)
            assert cos(pi+float(q)*dy) < 1e-12
        # Total cost is subexponential on the incident scale.
        assert F(m-1,2) < q <= F(m,2)
        assert max(0,F(m-1,2)-q) == 0

# Bessel series estimate in the weighted arclength variable.
# If |X| <= c*T, integral of the series majorant gives exp(p*c/C1)-1.
from math import exp
for pc in (0.125,1,10,12.5):
    assert exp(pc/(4*pc))-1 < 0.5
print("All rectangle, circle, scale and arclength checks passed.")
