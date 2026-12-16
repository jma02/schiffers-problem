"""Finite checks for the local comparison at the first change of gradient."""
from math import cos, log, pi, sin

for p in (6, 10, 22, 37):
    h=2.**-p
    s=1.
    x=s-2*h
    for j in range(144):
        y=s+h*complex(cos(j*pi/72),sin(j*pi/72))
        if abs(y)<s: continue
        kernel=((y-x).real)/abs(y-x)**2
        assert kernel>=1/(9*h)
        lhs=(abs(y)**2-x*x)/(2*x*abs(y-x)**2)-1/(2*x)
        assert abs(kernel-lhs)<2e-4*kernel
print("radial mass estimate checked")

def gradient(x, atoms):
    return sum(m/(x-y) for y,m in atoms)

for p in (7,10,20,30,40):
    h=2.**-p
    # At scale R the reference positive mass is R. The residual mass
    # is R^2(1+|log R|), allowed by the local comparison.
    radii=[2.**-j for j in range(3,100)]
    atoms=[(r*(1+.2j),r*r*(1+abs(log(r)))) for r in radii]
    near=[a for a in atoms if abs(a[0])<4*h]
    far=[a for a in atoms if abs(a[0])>=4*h]
    for x in (0.,-h):
        assert abs(gradient(x,near))<20*h*(1+abs(log(h)))
    assert abs(gradient(0,far)-gradient(-h,far))<8*h*(1+log(h)**2)
    # Fixed nonzero source away from the stopping point.
    extra=[(2+3j,5.)]
    assert abs(gradient(0,extra))>1
    assert abs(gradient(0,extra)-gradient(-h,extra))<h
print("near and far derivative sums checked with nonvanishing total mass")
