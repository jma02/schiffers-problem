"""Arb enclosures for the Laurent oval's critical triangle and its size tests."""

import sys
from pathlib import Path

if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    for parent in Path(__file__).resolve().parents:
        bundled = parent / '.publication' / 'beam-validation-deps'
        if bundled.is_dir():
            sys.path.insert(0, str(bundled))
            break
    from flint import acb, arb, ctx

ctx.prec = 160
I = acb(0, 1)
a, b, c = [arb(modulus) * (I * arb(phase)).exp() for modulus, phase in
           [('.32', '.22'), ('.16', '.85'), ('.045', '-.41')]]
centers = [('.67425549', '.07812340'), ('-.13517693', '-.55883019'),
           ('-.53182386', '.17121089'), ('-.00725471', '.30949591')]
rad = arb('0.00000003')


def det(u, v):
    return (u.conjugate() * v).imag


roots = []
values = []
for x, y in centers:
    z = acb(arb(x), arb(y))
    p = 2*z**4 - a*z**2 - 2*b*z - 3*c
    dp = 8*z**3 - 2*a*z - 2*b
    higher = rad**2 * abs(12*z**2 - a) + 8*rad**3 * abs(z) + 2*rad**4
    assert abs(p) + higher < rad*abs(dp)
    root = acb(arb(arb(x), rad), arb(arb(y), rad))
    assert all(abs(root - previous) > rad for previous in roots)
    roots.append(root)
    values.append(2*root + a/root + b/root**2 + c/root**3)

for i in range(3):
    j, l = (i + 1) % 3, (i + 2) % 3
    x, y = values[i] - values[j], values[i] - values[l]
    cross = det(x, y)
    assert abs(cross) > 6
    # The fourth value lies strictly inside all three triangle sides.
    assert det(values[j] - values[i], values[3] - values[i]) / cross > 0
    root = roots[i]
    B, C = b/root**2, c/root**3
    directions = [2*root, 4*root+B+2*C, 2*root+B+3*C]
    coordinates = [(det(q, y)/cross, det(x, q)/cross) for q in directions]
    assert all(u > 0 and v > 0 for u, v in coordinates)
    print('Vertex', i+1, 'at', values[i], 'wedge coefficients', coordinates)

sides = [abs(values[(i+1) % 3] - values[i]) for i in range(3)]
longest = sides[2]
assert longest > sides[0] and longest > sides[1] and longest > arb('3.93749')
area = abs(det(values[1]-values[0], values[2]-values[0]))/2
width = 2*area/longest
mean = sum(sides)/arb.pi()
assert area > arb('3.36462') and width > arb('1.70901') and mean > arb('2.94342')

capacity_test = arb('1.003')
radius = arb('1.057')
sigma_min = arb('3.93749')/(4*capacity_test)
x = 1/radius**2
tail = ((1-sigma_min**2)*(x.atanh()-x)).sqrt()
upper_width = 2*capacity_test*(radius**2-sigma_min**2/radius**2
                              + 2*(radius+1/radius)*tail+tail**2)
assert upper_width < arb('1.698')
print('Hull area, narrowest width, mean width:', area, width, mean)
print('Width upper bound at capacity <= 1.003:', upper_width)
