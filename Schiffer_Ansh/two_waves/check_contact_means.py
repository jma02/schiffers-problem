"""Finite checks of contact_means. The analytic estimates are in the proof."""
from fractions import Fraction as F
import math

def pos(x):
    return max(0,x)

# t and u nonzero. H matches h0(t) up to a bounded error.
# a=-log|t|, b=-log|u|. Verify the two ways of writing the
# bound for Q and the final inequality whenever h>0.
n=0
for i in range(-50,121):
    for j in range(-40,131):
        a,b=F(i,4),F(j,4)
        h,v=pos(a),pos(b)
        q=max(h,v)-b
        assert q==pos(-b)+pos(h-v)
        assert q-2*h==pos(-b)-h-min(h,v)
        if h>0:
            assert q-h==pos(-b)-h+pos(h-v)
        if float(h-v)>math.log(2):
            err= -b-math.log(2)-(q-2*h)
            assert abs(err+math.log(2)-float(h))<1.e-12
        n+=1

# The compact potential estimate uses concavity and zero slope at 2S.
for S in range(1,40):
    def barrier(v):
        v=min(v,2*S)
        return 2*S*v-v*v/2
    for j in range(1,6*S):
        v=F(j,2)
        d2=barrier(v+F(1,2))-2*barrier(v)+barrier(v-F(1,2))
        assert d2<=0 and 0<=barrier(v)<=2*S*S
        if v<2*S:
            assert d2==-F(1,4)

# Logarithms of the inner radius times sqrt(K), of the ratio
# between the matching lower bound and a K^o(1) remainder, and of
# the gain over a hypothetical density d < 2.
for d in [0,.4,.97,1,1.5,1.92,1.999]:
    rho=min(.25,(2-d)/2)
    for R in [1.e8,1.e10,1.e12]:
        assert (rho-.5)*R<0
        assert rho*R-math.sqrt(R)>0
        assert (2-rho-d)*R>0
print(n,"height comparisons, Green majorant and shrinking radius tests passed.")
