"""Interval certificates for angular averaging at the 1,20 crossing.
Requires python-flint. All floating-point choices are checked with balls.
"""
from pathlib import Path
import runpy
from flint import arb, acb, ctx

data = runpy.run_path(str(Path(__file__).with_name("check_center_value.py")))
ctx.prec = 256
a, b = data["a"], data["b"]
p = b*b/a
q = arb("34.4709723309652721260480392736")
assert abs(p-q) < arb("1e-18")
H = data["H"]
for l in (1, 20):
    assert abs(data["gap"](l, a, p)) > arb(".001")

# Enclose all Hankel values by recentering on q. On 34<r<35
# the Bessel system for (H,H') has infinity norm < 7 for l<=80.
def enclose(l):
    v = H(l, q)
    assert abs(data["dH"](l, q)) < 4*abs(v)
    error = arb(0, arb("1e-15")*abs(v).upper())
    return v+acb(error, error)


h = [enclose(l) for l in range(81)]
g = [acb(0, 1)**l*h[0]/h[l] for l in range(81)]
assert abs(h[80]/h[79]) > 4 and 160/p-1/4 > 4
assert abs(g[80]) < arb("1e-18")
# The two-sided tail past 80 has size <= 2*|g[80]|/3.
tail = arb("1e-18")
assert 2*sum(abs(x) for x in g[40:])+tail < arb(".42")
for m in range(18, 40):
    # Kill the first alias by taking the determinant with g[m].
    assert abs(g[m].imag) > abs(g[m])*(tail+2*sum(abs(x) for x in g[2*m::m]))
print("Verified all single-wave orders m >= 18")


M = 128
grid = [[(arb(i*l)/M).cos_pi() for l in range(1, 14)]
        for i in range(M+1)]
approx = [[float(v) for v in row] for row in grid]


def cheb(x, d):
    v = [arb(1), x]
    for _ in range(2, d+1):
        v.append(2*x*v[-1]-v[-2])
    return v[1:]


def certify(m, left, right, depth=0):
    d = 80//m
    x = (left+right)/2
    T = cheb(x, d)
    coef = [2*g[m*l] for l in range(1, d+1)]
    # Suggest the normal of a containing half-plane using ordinary floats.
    z = [complex(c)*float(v) for c, v in zip(coef, T)]
    import math
    args = []
    for row in approx:
        w = 1+sum(t*y for t, y in zip(z, row))
        args.append(math.atan2(w.imag, w.real))
    args.sort()
    ends = args[1:]+[args[0]+2*math.pi]
    _, phi = max((b-a, (b+a)/2+math.pi) for a, b in zip(args, ends))
    A, B = arb(round(1000000*math.cos(phi))), arb(round(1000000*math.sin(phi)))
    # From here the verification uses only rigorous enclosures.
    row = [A*w.real+B*w.imag for w in coef]
    e = sum(abs(v)*(l+1)**2 for l, v in enumerate(row))
    # sup |T_l'| <= l^2 controls x, linear interpolation controls angle.
    err = (abs(A)+abs(B))*tail + e*((right-left)/2+arb.pi()**2/(8*M*M))
    vals = [v*t for v, t in zip(row, T)]
    if all(A+sum(t*y for t, y in zip(vals, cos)) > err for cos in grid):
        return 1
    if depth >= 16:
        raise AssertionError((m, left, right))
    return certify(m, left, x, depth+1)+certify(m, x, right, depth+1)


for m, lo, hi in [(6,0,4), (7,0,1), (8,0,6), (9,0,55),
                  (10,0,6), (11,0,18), (12,100,100), (13,0,75),
                  (14,100,100), (15,0,70), (16,100,100),
                  (17,0,1), (17,25,95)]:
    count = certify(m, arb(lo)/100, arb(hi)/100)
    print(m, lo, hi, "certified subintervals:", count)
