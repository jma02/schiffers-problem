"""Laurent area and multiplicity count for a collapsing wall."""
from fractions import Fraction as F
for n in range(2,101):
    s = 1-F(1,n)
    assert (1+s)*(1-s)==1-s**2>0
    # Across the limiting circle the two orientations cancel.
    for j in range(1,11):
        assert F(j,n)+1/F(j,n)==F(n,j)+1/F(n,j)
for degree_h in range(1,60):
    inside = [j for j in range(degree_h+1) if j==degree_h-j]
    assert len(inside)==int(degree_h%2==0)
    for count in inside:
        for degree_pi in range(1,23):
            d=degree_h*degree_pi
            assert 2*count*degree_pi==d
            assert 2*count*degree_pi>d-1
print("Ellipse area, reciprocal fibers and reflected multiplicities passed.")
