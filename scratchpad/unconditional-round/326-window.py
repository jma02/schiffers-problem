"""Bound the Dirichlet count at one with any six consecutive loop edges open."""
from collections import Counter
from fractions import Fraction as F
from heapq import heapify, heappop, heappush
from importlib import import_module
from itertools import combinations
from math import ceil, floor, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
cut = import_module("178-cut-cells")
H = F(1, 7)
UNIT = 1 << 20
SCALE = 1 << 64
WINDOW = 6


def outer_facets():
    # Exact rational forms of (33/32) * 315-list-two.proposed_facets().
    upper = [
        (1, 0, F(1109442015, 134217728)),
        (F(1, 4), 1, F(369814005, 67108864)),
        (F(-3, 16), 1, F(338256237, 67108864)),
        (F(1, 8), 1, F(21753765, 4194304)),
        (F(-3, 8), 1, F(706967745, 134217728)),
        (-1, 1, F(1005023943, 134217728)),
        (F(-3, 2), 1, F(665665209, 67108864)),
    ]
    return cut.reflected(upper)


def loop():
    cx, cy, radius = F(3, 8), F(5, 4), F(379, 100)
    inside = {(i, j) for i in range(-42, 42) for j in range(-42, 42)
              if ((i + F(1, 2)) * H - cx)**2 + ((j + F(1, 2)) * H - cy)**2 <= radius**2}
    sides = {}
    for i, j in inside:
        for other, start, end in (
            ((i + 1, j), (i + 1, j), (i + 1, j + 1)),
            ((i - 1, j), (i, j + 1), (i, j)),
            ((i, j + 1), (i + 1, j + 1), (i, j + 1)),
            ((i, j - 1), (i, j), (i + 1, j)),
        ):
            if other not in inside:
                assert start not in sides
                sides[start] = end, tuple(sorted(((i, j), other)))
    start = min(sides)
    point, vertices, edges = start, [], []
    while point not in vertices:
        vertices.append(point)
        point, edge = sides[point]
        edges.append(edge)
    assert point == start and len(vertices) == len(sides) == 212
    return vertices, edges


def box_distance_squared(edge, other):
    gaps = []
    for axis in (0, 1):
        low, high = sorted(x[axis] for x in edge)
        lo, hi = sorted(x[axis] for x in other)
        gaps.append(max(0, low - hi, lo - high))
    return sum(g*g for g in gaps)


def check_geometry(vertices, facets):
    size = len(vertices)
    pairs = list(zip(vertices, vertices[1:] + vertices[:1]))
    origin = ((0, 0), (0, 0))
    assert H**2 * min(box_distance_squared(e, origin) for e in pairs) == F(289, 49)
    outside = [s for s, (x, y) in enumerate(vertices)
               if any(H * (a*x + b*y) > c for a, b, c in facets)]
    assert outside == [159, 160, 161, 165]
    for s in range(size):
        assert any((j - s) % size not in range(1, WINDOW) for j in outside)
    minimum = min(box_distance_squared(pairs[i], pairs[j])
                  for i, j in combinations(range(size), 2)
                  if min(j-i, size-(j-i)) >= WINDOW-1)
    assert minimum == 8


def cell_moments(facets):
    cuts = [(F(a), F(b), F(c)/H) for a, b, c in facets]
    integers = []
    for a, b, c in cuts:
        d = lcm(a.denominator, b.denominator, c.denominator)
        integers.append((int(d*a), int(d*b), int(d*c)))
    full = (F(1), F(1, 2), F(1, 2))
    moments = {}
    for i, j in cut.grid.covering_cells(facets, H):
        entirely_in = all(a*i + b*j + max(a, 0) + max(b, 0) <= c for a, b, c in integers)
        value = full if entirely_in else cut.cell_moments(i, j, cuts)
        if value[0]:
            moments[i, j] = value
    return moments


def closed_system(moments, edges):
    nodes = {p: i for i, p in enumerate(sorted(moments))}
    edge_ids = {edge: i for i, edge in enumerate(edges)}
    # At most order**2 unit errors per original row along every elimination path.
    safety = len(nodes)**2 + 1
    shift = ceil(SCALE * H**2/(1-H**2/9)) + safety
    matrix = {i: {i: -shift} for i in nodes.values()}
    changes = {}
    empty = (F(0), F(0), F(0))
    for x, y in nodes:
        for axis, (dx, dy) in enumerate(((1, 0), (0, 1)), 1):
            prev = x-dx, y-dy
            for left in ([(x, y)] if prev in nodes else [prev, (x, y)]):
                right = left[0]+dx, left[1]+dy
                a, b = moments.get(left, empty), moments.get(right, empty)
                alpha, beta = a[axis], b[0]-b[axis]
                weight = (SCALE//UNIT)*floor(UNIT/(alpha+beta))
                i, j = nodes.get(left), nodes.get(right)
                number = edge_ids.get((left, right))
                if i is not None and j is not None and number is not None:
                    wi = (SCALE//UNIT)*floor(UNIT/alpha)
                    wj = (SCALE//UNIT)*floor(UNIT/beta)
                    matrix[i][i] += wi
                    matrix[j][j] += wj
                    changes[number] = i, j, wi-weight, wj-weight, weight
                else:
                    if i is not None:
                        matrix[i][i] += weight
                    if j is not None:
                        matrix[j][j] += weight
                    if i is not None and j is not None:
                        matrix[i][j] = matrix[j][i] = -weight
    return matrix, changes


def eliminate(matrix, locked):
    heap = [(len(row), i) for i, row in matrix.items() if i not in locked]
    heapify(heap)
    negative = 0
    while heap:
        degree, i = heappop(heap)
        if i not in matrix or len(matrix[i]) != degree:
            continue
        row = matrix.pop(i)
        pivot = row.pop(i)
        assert pivot
        negative += int(pivot < 0)
        neighbors = list(row.items())
        for j, value in neighbors:
            del matrix[j][i]
        for pos, (j, value) in enumerate(neighbors):
            target = matrix[j]
            for k, w in neighbors[pos:]:
                new = target.get(k, 0) - value*w//pivot
                target[k] = new
                if j != k:
                    matrix[k][j] = new
        for j, value in neighbors:
            if j not in locked:
                heappush(heap, (len(matrix[j]), j))
    return negative


def verified_counts(matrix, changes, size):
    histogram = Counter()
    def run(state, starts, negatives):
        live = {(s+t) % size for s in starts for t in range(WINDOW)}
        locked = {node for j in live if j in changes for node in changes[j][:2]}
        negatives += eliminate(state, locked)
        if len(starts) == 1:
            for j in live:
                if j in changes:
                    i, k, a, b, w = changes[j]
                    state[i][i] -= a
                    state[k][k] -= b
                    state[i][k] = state[k][i] = state[i].get(k, 0) - w
            negatives += eliminate(state, set())
            assert negatives <= 2, (starts[0], negatives)
            histogram[negatives] += 1
            return
        middle = len(starts)//2
        run({i: row.copy() for i, row in state.items()}, starts[:middle], negatives)
        run(state, starts[middle:], negatives)
    run(matrix, list(range(size)), 0)
    return histogram


if __name__ == "__main__":
    verts, edges = loop()
    facets = outer_facets()
    check_geometry(verts, facets)
    moments = cell_moments(facets)
    assert len(moments) == 5974
    matrix, changes = closed_system(moments, edges)
    counts = verified_counts(matrix, changes, len(edges))
    assert counts == {2: 212}
    print("5974 cells; all 212 six-edge windows give count at most two.")
    print("Loop clearance from origin 17/7; separated loop points at least sqrt(8)/7 apart.")
