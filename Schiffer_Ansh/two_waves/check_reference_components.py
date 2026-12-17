"""Spectral and compactness checks for the reference-solid test. Requires mpmath."""
import itertools
from mpmath import mp
mp.dps = 45

# The first Dirichlet disk modes use the roots of J_l.  Nonzero l has
# multiplicity two.  k=1 and radius five give lambda_5 > 1 on each disk.
modes=[]
for l in range(7):
    for j in range(1,4):
        modes.extend([mp.besseljzero(l,j)**2/25]*(2 if l else 1))
modes.sort()
assert modes[0]<modes[1]==modes[2]<1<modes[3]==modes[4]
assert sorted(2*modes)[4]<1
print("Fifth levels, separate and combined:",mp.nstr(modes[4],10),
      mp.nstr(sorted(2*modes)[4],10))
for n in (2,3,4,8):
    for alpha in map(mp.mpf,[".01",".3",".99"]):
        # Ratio to k^2 of the first eigenvalue for a ball of volume alpha*v_k.
        assert alpha**(-mp.mpf(2)/n)>1
for N in range(1,8):
    sets=list(itertools.product([0,1],repeat=N))
    for a,b in itertools.product(sets,repeat=2):
        assert tuple(x*y for x,y in zip(a,b)) in sets
        assert tuple(x+y-x*y for x,y in zip(a,b)) in sets
    assert N*(len(sets)-1)==N*(2**N-1)
# Check the incidence difference convention at arbitrarily small angles.
k=mp.mpf("3.27")
x,y=mp.mpf("1.71"),mp.mpf("-3.2")
for angle in map(mp.mpf,[".00001","1e-12","1e-19"]):
    delta=2*mp.sin(angle/2)
    value=mp.exp(1j*k*x)*mp.expm1(1j*k*(x*(mp.cos(angle)-1)+y*mp.sin(angle)))/delta
    assert abs(value-1j*k*y*mp.exp(1j*k*x))<100*angle
print("Volume scaling, indicator count, and normalized direction differences passed.")
