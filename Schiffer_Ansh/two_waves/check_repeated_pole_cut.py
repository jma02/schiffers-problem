"""Check the entire-trace transform and the gap in the growth scales."""
from fractions import Fraction as F
from math import factorial

# Put e=0 and expand (9) in powers of 1/(-w). The coefficient of
# (-w)^(-n-1) on the right for J(-d*Y)'s l-th term equals
# (-1)^n * l/(l+n) * (p*d)^l * Y^(n+l)/(l!)^2, plus l=n=0.
# The direct side uses (Y-w)^(-j-1) and the X derivative of J.
from math import comb
for n in range(18):
    for l in range(20):
        direct = sum((-1)**(n-j)*comb(n,j)*F(factorial(j),
                     factorial(l)*factorial(j+l)) for j in range(n+1))
        via_integral = ((-1)**n*F(l, (l+n)*factorial(l)**2)
                        if n+l else F(1))
        assert direct == via_integral
        # Only the boundary differential from (5) remains after cancellation.
        if n+l:
            assert (n+l)*direct == (-1)**n*F(l, factorial(l)**2)

for m in range(2,70):
    logN = F(m,2)-F(1,4)
    assert logN-F(m-1,2) == F(1,4)
    assert 2*logN-m == -F(1,2)
print("Kernel, differential and truncation exponents verified.")
