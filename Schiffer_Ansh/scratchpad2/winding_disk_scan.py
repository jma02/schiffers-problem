"""Exploratory disk angular sign counts. Uses python-flint for Bessel seeds."""
from math import cos, pi, sin
from flint import arb

for k in (4, 5.2, 5.35, 5.45, 5.6, 6, 6.3, 6.45, 6.8, 7, 7.2, 8):
    x = arb(k)
    coeff = [(1 if n == 0 else 2) * 1j**n /
             complex(float(x.bessel_j(n)), float(x.bessel_y(n))) for n in range(36)]
    vals = [sum(c*cos(n*j*pi/240) for n,c in enumerate(coeff)) for j in range(241)]
    best = (0, None, ())
    for phi in range(90):
        phase = complex(cos(phi*pi/90), sin(phi*pi/90))
        v = [(phase*z).real for z in vals]
        groups = []
        for j,value in enumerate(v):
            if not groups or groups[-1][-1][1] * value <= 0:
                groups.append([])
            groups[-1].append((j,value))
        bests=[max(group,key=lambda t:abs(t[1])) for group in groups]
        score=(len(groups), min(abs(z) for j,z in bests))
        if score > best:
            best=(*score,(phi,[(j,round(z,3)) for j,z in bests]))
    print(k,best)
