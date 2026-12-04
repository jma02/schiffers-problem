from flint import arb
import math,cmath

x=arb('7.015586669815619')
coeff=[(1 if n==0 else 2)*1j**n/complex(float(x.bessel_j(n)),float(x.bessel_y(n))) for n in range(36)]
last=None; lift=0
for j in range(49):
    theta=math.pi*j/48
    v=sum(c*math.cos(n*theta) for n,c in enumerate(coeff))
    if last is None:
        lift=cmath.phase(v)
    else:
        lift+=cmath.phase(v/last)
    print(j,round(abs(v),3),round(lift/math.pi,3))
    last=v
