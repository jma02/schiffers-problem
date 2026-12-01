"""Prove material clearance along the saved polygon and its outward radial tail.

Run python scratchpad/unconditional-round/80-path-clearance.py. Only mpmath is
required. All geometric calculations use its outward-rounded interval context.
The decimal JSON coefficients specify the frozen design in the continuum.
"""

import json
from pathlib import Path

from mpmath import iv


iv.dps = 40
I = iv.mpf
ONE = I(1)
ZERO = I(0)
DEG = iv.pi / 180
INPUT = Path(__file__).resolve().parents[1] / "counterexample_direct_far_candidate.json"
WITHIN_CHART = iv.exp(-iv.ln(2) / 80)
CLEARANCE = I("0.25")
FREE_RADIUS = I("1.75")


def unit(x):
    return I([max(ZERO, min(ONE, x.a)), max(ZERO, min(ONE, x.b))])


def blend(radius, lower, upper):
    x = unit((radius - I(lower)) / (I(upper) - I(lower)))

    def value(t):
        return t**4 * (35 + t * (-84 + t * (70 - 20*t)))

    # Derivative 140 t^3(1-t)^3 is nonnegative.
    return I([value(x.a).a, value(x.b).b])


def inner_cut(radius, inner):
    y = unit((radius - inner) / (I("1.858") - inner))

    def value(t):
        left = 1 - t / I("0.9")
        s = unit((t - I("0.8")) / I("0.2"))
        right = (1-s)**5 * (5*s**3 + 5*s**2 + 3*s + 1) / 9
        if t < I("0.8"):
            return left
        if t > I("0.8"):
            return right
        return I([min(left.a, right.a), max(left.b, right.b)])

    # The right polynomial is decreasing and joins the decreasing linear part.
    return I([value(y.b).a, value(y.a).b])


def point_box(chart_parameter, sector, sx, sy, swap, inner, coefficients):
    # coord(t,idx) of counterexample_product_gap_control.py uses the boundary
    # x^80 + y^80 = 1. In each octant parameterize by the smaller coordinate
    # magnitude. The endpoints glue at x=y=2^(-1/80); every raw-parameter
    # point is covered, including the long flat portions near the radial tips.
    u = WITHIN_CHART * chart_parameter
    v = (1 - u**80)**(ONE/80)
    x, y = (sx*v, sy*u) if swap else (sx*u, sy*v)
    radius = (21+inner)/2 + (21-inner)/2*x
    near = blend(radius, "2.085", "3.61")
    middle = blend(radius, "4.04", "7")
    far = blend(radius, "10.84", "17.8")

    # The three circular gaps are specified by sheet_layout/sheet_apertures
    # in counterexample_implicit_oval_passages.py, including the pi rotation.
    axis = (40 + 180*sector)*DEG + 140*DEG/9*near
    axis += ((45 + 180*sector)*DEG - axis)*far
    half = (40 + 100*sector)*DEG - I("0.44") + I("0.33")*near - I("0.14")*middle
    end_half = (I("40.5") + 99*sector)*DEG - I("0.052")
    half += (end_half-half)*far

    h = unit((radius-I("2.085")) / I("1.525"))
    bump = (4*h*(1-h))**4
    gate = inner_cut(radius, inner)
    tau, spread, nose = coefficients[-3:]
    angle = axis + half*y + bump*(tau+spread*y) + gate*nose*y
    series = coefficients[0]
    for j in range(1, 7):
        series += coefficients[j]*iv.cos(j*angle) + coefficients[6+j]*iv.sin(j*angle)
    mid = (I("-0.36") + I("0.071"))/2
    span = (I("0.071") - I("-0.36"))/2
    exponential = iv.exp(2*series/span) * (1-mid/span)/(1+mid/span)
    displacement = mid + span*(exponential-1)/(exponential+1)
    radius += gate*displacement
    return (radius*iv.cos(angle), radius*iv.sin(angle)), radius


def segment(a, b):
    dx, dy = b[0]-a[0], b[1]-a[1]
    length = iv.sqrt(dx**2 + dy**2)
    return a, dx/length, dy/length, length


def separated(box, edge):
    a, tx, ty, length = edge
    x, y = box[0]-a[0], box[1]-a[1]
    across = tx*y - ty*x
    along = tx*x + ty*y
    return (abs(across) > CLEARANCE or -along > CLEARANCE or
            along-length > CLEARANCE)


def main():
    saved = json.loads(INPUT.read_text(), parse_float=str)
    assert saved["degree"] == 6
    inner = I(saved["inner"])
    assert saved["inner"] == "1.771267921197018"
    coefficients = [I(s) for s in saved["x"][:-1]]
    assert len(coefficients) == 16
    vertices = [(ZERO, ZERO), (I("-0.4"), I(4)), (I("-0.1"), I(11)),
                (I("1.5"), I(18)), (I(2), iv.sqrt(572))]
    edges = [segment(a,b) for a,b in zip(vertices,vertices[1:])]
    counts = []
    for sector in range(2):
        accepted = 0
        max_depth = 0
        for sx in (-1, 1):
            for sy in (-1, 1):
                for swap in (False, True):
                    pending = [(0,0)]
                    while pending:
                        depth,index = pending.pop()
                        # Dyadic endpoints are exactly representable.
                        cell = I([index, index+1])/2**depth
                        box, radius = point_box(cell, sector, sx, sy, swap, inner, coefficients)
                        if radius > FREE_RADIUS and all(separated(box, edge) for edge in edges):
                            accepted += 1
                            max_depth = max(max_depth, depth)
                        elif depth < 32:
                            pending.extend(((depth+1, 2*index), (depth+1, 2*index+1)))
                        else:
                            raise RuntimeError(f"Unresolved chart cell {(sector,sx,sy,swap,depth,index)}")
        counts.append(accepted)
        print(f"Sector {sector+1}: {accepted} certified cells, maximum depth {max_depth}")

    # Outside radius 1.858 the radial deformation is zero. On its support it
    # is bounded above by 0.071 because 0<=gate<=1 and tanh is bounded by 1.
    assert I("1.858") + I("0.071") < 21
    # Both Jordan solids are contained in the closed radius-21 disk, as are
    # their boundaries. The last vertex has radius sqrt(4+572)=24. Its radial
    # continuation stays at least 3 away. The whole joined path is consequently
    # in the unbounded fluid: it reaches infinity without hitting either wall.
    print(f"All four closed segments have material clearance > {float(CLEARANCE):g} ({sum(counts)} cells).")
    print("The radial tail from radius 24 to infinity has material clearance >= 3.")
    # The origin lies on this exterior path. The entire connected disk is
    # therefore exterior, since it contains no point of either boundary.
    print(f"The closed disk of radius {float(FREE_RADIUS):g} is in the native fluid.")


if __name__ == "__main__":
    main()
