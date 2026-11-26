"""Controls for counting filled hulls and testing tangential Dirichlet departure."""

from itertools import combinations
from math import acos, cos, hypot, pi, sin, sqrt


def oval_field(x, y):
    s, t = x/2, sqrt(3)*y/2
    return (cos(x) + 2*cos(s)*cos(t), -sin(x) - sin(s)*cos(t),
            -sqrt(3)*cos(s)*sin(t))


def verify_ovals(count):
    s_max = acos((sqrt(3)-1)/2)
    residual, minimum_gradient = 0., float("inf")
    for i in range(count):
        for j in range(257):
            s = s_max*(2*j/256 - 1)
            c = cos(s)
            t = acos(max(-1., min(1., 1/(2*c)-c)))
            for sign in (-1, 1):
                value, dx, dy = oval_field(4*pi*i+2*s, sign*2*t/sqrt(3))
                residual = max(residual, abs(value))
                minimum_gradient = min(minimum_gradient, hypot(dx, dy))
    assert residual < 2e-14 and minimum_gradient > .5
    print(f"{count} translated soft ovals: wall residual {residual:.2e}, "
          f"minimum sampled normal-gradient magnitude {minimum_gradient:.6f}")


def union_of(masks):
    total = 0
    for mask in masks:
        total |= mask
    return total


def partition(members):
    hull = union_of(members)
    pool, selected, lower = list(members), [], []
    while pool:
        ref = pool.pop()
        selected.append(ref)
        keep, groups = [], {}
        for other in pool:
            pair = ref | other
            if pair == hull:
                keep.append(other)
            else:
                groups.setdefault(pair, []).append(other)
        assert len(groups) <= 2**hull.bit_count()-1
        for pair, group in groups.items():
            assert union_of(group) & ~pair == 0 and pair.bit_count() < hull.bit_count()
            lower.extend(group)
        pool = keep
    assert all(a | b == hull for a, b in combinations(selected, 2))
    assert len(selected) <= hull.bit_count()+1
    assert sorted(selected + lower) == sorted(members)


def verify_families(count):
    # Each bit selects an entire disjoint nodal oval, so the filled hull is OR.
    obstacles = range(1, 2**count)
    tested = 0
    for size in range(1, len(obstacles)+1):
        for family in combinations(obstacles, size):
            partition(family)
            tested += 1
    full = 2**count-1
    extremal = [full ^ (1 << i) for i in range(count)] + [full]
    assert all(a | b == full for a, b in combinations(extremal, 2))
    print(f"All {tested} nonempty subfamilies checked; {len(extremal)} distinct "
          f"members share the same pair hull using {count} entire missing ovals.")


def contact_control(order=5):
    # The regular cylindrical wave equals Im((x+iy)^m) times this radial series.
    quotients = []
    for x in (.2, .1, .05, .025):
        height = x**4
        term = radial = 1.
        for j in range(1, 10):
            term *= -(x*x+height*height)/(4*j*(order+j))
            radial += term
        value = (complex(x, height)**order).imag*radial
        quotients.append(value / (height*x**(order-1)))
    print(f"Order {order} Dirichlet contact, scaled height quotients: "
          f"{', '.join(f'{v:.7f}' for v in quotients)}")
    assert abs(quotients[-1]-order) < .0002 and abs(quotients[0]-order) > .005
    assert abs((complex(cos(pi/order), sin(pi/order))**order).imag) < 1e-14
    # y*(y-x^4) does have two tangent zero sheets, but its Laplacian at 0 is 2.


if __name__ == "__main__":
    verify_ovals(4)
    verify_families(4)
    contact_control()
