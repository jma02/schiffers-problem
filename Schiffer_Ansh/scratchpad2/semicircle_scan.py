from math import cos, pi
from itertools import combinations
from flint import arb

k=arb("7.015586669815619")
h=[complex(float(k.bessel_j(n)),float(k.bessel_y(n))) for n in range(40)]
values=[sum((1 if n==0 else 2)*1j**n/y*cos(n*i*pi/24)
            for n,y in enumerate(h)) for i in range(25)]
for interval in [range(1,12),range(13,24)]:
    samples=[]
    for ids in combinations(interval,3):
        vals=[values[i] for i in ids]
        dets=[(vals[i].conjugate()*vals[(i+1)%3]).imag for i in range(3)]
        quality=min(dets) if min(dets)>0 else -max(dets)
        if quality >0:
            samples.append((quality,ids,dets,vals))
    print(max(samples))
