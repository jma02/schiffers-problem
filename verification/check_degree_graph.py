#!/usr/bin/env python3
"""Check the degree-sensitive graph bounds and the weighted count recurrence.

Uses exact integers and the Python standard library. Graphs of each order up
to eight are enumerated up to isomorphism, including disconnected graphs and
isolated vertices. The optional argument sets the maximum chamber budget.
"""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache


def members(mask):
    """Yield the indices of the set bits."""
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def edges(graph):
    for x, neighbors in enumerate(graph):
        for y in members(neighbors & ((1 << x) - 1)):
            yield x, y


def graph_from_edges(n, pairs):
    graph = [0] * n
    for x, y in pairs:
        graph[x] |= 1 << y
        graph[y] |= 1 << x
    return tuple(graph)


def graph_statistics(graph):
    """Return (number of edges, maximum degree, minimum cover budget T)."""
    pairs = list(edges(graph))
    degree = max((bin(mask).count("1") for mask in graph), default=0)
    full = (1 << len(graph)) - 1

    @lru_cache(maxsize=None)
    def cover_size(mask):
        # A cover of the induced graph must contain an endpoint of its first edge.
        for x in members(mask):
            neighbors = mask & graph[x]
            if neighbors:
                y_bit = neighbors & -neighbors
                return 1 + min(cover_size(mask ^ (1 << x)), cover_size(mask ^ y_bit))
        return 0

    budget = 0
    for x, y in pairs:
        if graph[x] & graph[y]:
            raise AssertionError(f"Triangle on edge {(x, y)} of {pairs}")
        # The open neighborhoods already contain both endpoints of this edge.
        forced = graph[x] | graph[y]
        budget = max(budget, bin(forced).count("1") + cover_size(full ^ forced))
    return len(pairs), degree, budget


def vertex_colors(graph):
    degrees = [bin(mask).count("1") for mask in graph]
    return tuple((degrees[x], tuple(sorted(degrees[y] for y in members(mask))))
                 for x, mask in enumerate(graph))


def isomorphic(left, right, left_colors, right_colors):
    """Search all color-preserving bijections, testing adjacency as we go."""
    sizes = Counter(left_colors)
    order = sorted(range(len(left)), key=lambda x: (sizes[left_colors[x]], -left_colors[x][0]))
    candidates = [sum(1 << y for y, color in enumerate(right_colors) if color == left_colors[x])
                  for x in order]

    def match(i, used, images):
        if i == len(order):
            return True
        for y in members(candidates[i] & ~used):
            if right[y] & used == images[i]:
                # images[j] records the images of all mapped neighbors of order[j].
                updated = images.copy()
                for j in range(i + 1, len(order)):
                    if left[order[i]] & (1 << order[j]):
                        updated[j] |= 1 << y
                if match(i + 1, used | (1 << y), updated):
                    return True
        return False

    return match(0, 0, [0] * len(order))


def extend_graphs(previous):
    """Removing one vertex leaves a previous graph and an independent neighbor set."""
    classes = defaultdict(list)
    for parent in previous:
        n = len(parent)
        for mask in range(1 << n):
            if any(parent[x] & mask for x in members(mask)):
                continue
            graph = tuple(row | (((mask >> x) & 1) << n)
                          for x, row in enumerate(parent)) + (mask,)
            colors = vertex_colors(graph)
            bucket = classes[tuple(sorted(colors))]
            if not any(isomorphic(graph, old, colors, old_colors) for old, old_colors in bucket):
                bucket.append((graph, colors))
                yield graph


def check_graph(graph):
    e, degree, minimum = graph_statistics(graph)
    # Increasing an admissible T weakens either conclusion. Test the first
    # admissible T in each theorem's domain, even if the actual minimum is smaller.
    budget = max(6, minimum)
    if 4 * e > budget**2 and 4 * (degree + 1) > 3 * budget:
        raise AssertionError(f"Degree cap failed: {e=}, {degree=}, T={budget}, {list(edges(graph))}")
    k = max(2, minimum - degree - 1)
    if e > degree * (k + 1) + k * (k - 1):
        raise AssertionError(f"Stronger bound failed: {e=}, {degree=}, {minimum=}, {k=}, {list(edges(graph))}")
    return e, degree, minimum


def enumerate_graphs():
    # Cross-check order-by-order counts against the unlabeled triangle-free
    # graph counts, including the empty graph (OEIS A006785).
    expected = [1, 1, 2, 3, 7, 14, 38, 107, 410]
    graphs = [()]
    counts = []
    violations = 0
    for n, wanted in enumerate(expected):
        if n:
            graphs = list(extend_graphs(graphs))
        if len(graphs) != wanted:
            raise AssertionError(f"Order {n}: generated {len(graphs)} graphs, expected {wanted}")
        for graph in graphs:
            e, _, budget = check_graph(graph)
            violations += budget >= 6 and 4 * e > budget**2
        counts.append(len(graphs))
    if not violations:
        raise AssertionError("Enumeration did not exercise the degree implication")
    print(f"Both degree bounds passed for {sum(counts)} triangle-free graphs up to isomorphism. "
          f"Counts at n=0..8: {counts}. "
          f"{violations} exceed the quarter bound at minimum T >= 6.")


def cycle_blowup(sizes):
    groups = []
    n = 0
    for size in sizes:
        groups.append(range(n, n + size))
        n += size
    return graph_from_edges(n, ((x, y) for i, group in enumerate(groups)
                                for x in group for y in groups[(i + 1) % len(groups)]))


def check_examples():
    def expect(graph, target):
        observed = check_graph(graph)
        if observed != target:
            raise AssertionError(f"Expected (e, degree, T) = {target}, got {observed} for {list(edges(graph))}")

    for a in range(1, 7):
        for b in range(1, 7):
            bipartite = graph_from_edges(a + b, ((x, a + y) for x in range(a) for y in range(b)))
            stars = graph_from_edges(a * (b + 1), ((i, a + i * b + j)
                                                    for i in range(a) for j in range(b)))
            expect(bipartite, (a * b, max(a, b), a + b))
            expect(stars, (a * b, b, a + b))
            if (4 * a * b == (a + b)**2) != (a == b):
                raise AssertionError(f"Quarter equality for a={a}, b={b}")
    for s in range(1, 7):
        expect(cycle_blowup([s] * 5), (5 * s**2, 2 * s, 4 * s))
    example = cycle_blowup([2, 1, 1, 1, 1])
    expect(example, (7, 3, 5))
    e, degree, budget = graph_statistics(example)
    if not (4 * e > budget**2 and 4 * (degree + 1) > 3 * budget):
        raise AssertionError("The doubled-vertex cycle should violate the degree implication at T=5")
    print("Disjoint stars and complete bipartite graphs attain quarter equality when balanced. "
          "Balanced C5 blow-ups give e/T²=5/16. A doubled-vertex C5 gives (e, Δ, T)=(7, 3, 5).")


def check_recurrence(limit):
    """Maximize each weighted constructor using the free child's computed bound."""
    weighted = []
    connected = []
    penalized = 0

    def child_bound(n, weight):
        # Every child has connected count at most connected[n]. Its weighted
        # value above w=n is bounded by the line with that slope through w=n.
        if weight > n:
            return weighted[n][n] + (weight - n) * connected[n]
        return weighted[n][weight]

    for h in range(limit + 1):
        crossings = [(h + 1 - 2 * t, t) for t in range(2, (h + 1) // 2 + 1)]
        smooth = [(h - 1 - t, t) for t in range(h)]
        cap = max([h + 1] + [connected[n] + t for n, t in crossings]
                  + [connected[n] + 1 for n, _ in smooth])
        if cap > h + 1:
            raise AssertionError(f"Connected count {cap} exceeds h+1 at {h=}")
        connected.append(cap)

        row = []
        for w in range(h + 1):
            total = h + w + 2
            quarter = total**2 // 4
            best = max(t * (total - t) for t in range(h + 2))
            for n, t in smooth:
                best = max(best, child_bound(n, w + t) + w + t + 1)
            for n, t in crossings:
                child = child_bound(n, w)
                raw = child + t * (total - t - 1)
                if total >= 8 and raw > quarter:
                    # A violating integral Y must satisfy the additional owner charge.
                    owner_cap = child + t * (3 * total // 4 - 1)
                    new = min(raw, max(quarter, owner_cap))
                    penalized += new < raw
                    raw = new
                best = max(best, raw)
            if best > quarter:
                raise AssertionError(f"Weighted bound failed at {h=}, {w=}: {best} > {quarter}")
            row.append(best)
        weighted.append(row)
    # For every admissible (x,y), x <= h+1. The increment of
    # (h+w+2)^2 - 4(y+w*x) in w is 2(h+w+2)+1-4x >= 1 for w>=h.
    # Hence the w=h test also certifies every larger weight.
    if limit >= 10 and not penalized:
        raise AssertionError("No crossing used the graph-degree penalty")
    print(f"Weighted terminal, crossing and smooth bounds through h={limit} "
          f"for all w >= 0; {penalized} crossing bounds tightened on the finite grid.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("max_h", type=int, nargs="?", default=150)
    args = parser.parse_args()
    if args.max_h < 0:
        parser.error("maximum chamber budget must be nonnegative")
    check_examples()
    enumerate_graphs()
    check_recurrence(args.max_h)
