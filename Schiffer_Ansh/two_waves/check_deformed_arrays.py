"""Exact certificate of a measure with growth exponent 1001/1000."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

# x, y, radius, all in hundredths. Three outer disks and one inner.
disks = [(0,0,100),(202,0,100),(101,175,100),(101,58,15)]
ids = range(4)
for i,j in product(ids,repeat=2):
    if i == j:
        continue
    x,y,r = disks[i]
    a,b,t = disks[j]
    assert (x-a)**2+(y-b)**2 > (r+t)**2

def reflect(i, disk):
    x,y,r = disk
    a,b,t = disks[i]
    den = (x-a)**2+(y-b)**2-r*r
    assert den>0
    scale = F(t*t,den)
    return a+scale*(x-a), b+scale*(y-b), r*scale

def lower(w,j):
    # Bound |I_{w[0]}'| from below on the image of K_j under the
    # three intervening inversions. Derivative means length scaling.
    disk = disks[j]
    for i in reversed(w[1:]):
        disk = reflect(i,disk)
    x,y,r = disk
    a,b,t = disks[w[0]]
    dist2 = (x-a)**2+(y-b)**2
    scale = 10**8
    upper = F(isqrt(int(dist2*scale**2))+1,scale)
    assert upper**2 >= dist2
    return int(10**9*t**2/(upper+r)**2)

rows = {}
for w in product(ids, repeat=4):
    if any(i==j for i,j in zip(w,w[1:])):
        continue
    rows[w] = {w[1:]+(j,):lower(w,j) for j in ids if j!=w[-1]}
assert len(rows)==108
assert min(m for row in rows.values() for m in row.values()) >= 10**5
assert max(m for row in rows.values() for m in row.values()) < 10**9

def apply(h):
    return {w:sum(v*h[u] for u,v in row.items()) for w,row in rows.items()}

h = {w:1 for w in rows}
for i in range(8):
    h = apply(h)
g = apply(h)
ratio = min(F(g[w],10**9*h[w]) for w in rows)
assert ratio > F(103,100)
assert F(99,100)**1000 < F(1,10000)
assert F(99,100)*ratio > 1
print(len(rows),"states,",sum(len(row) for row in rows.values()),"transitions")
print("minimum ratio exceeds 1.03, approximate value",float(ratio))
print("length exponent 1001/1000 certified")
