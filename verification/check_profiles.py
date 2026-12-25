#!/usr/bin/env python3
"""Exhaustively check the chamber-budget count recurrence with exact integers.

Use --count H S to evaluate the bound for one chamber budget and cutoff.
Otherwise run with a nonnegative maximum budget (default 100). For every
budget h through that maximum the program compares the full recurrence F_s(h)
with its two terminal choices, one continuation, and the stopping rule
for every cutoff s >= 2.
Cutoffs through maximum + 2 are checked explicitly. Larger cutoffs give full
binomial sums in every reward and zero coefficients in both deficit bounds.
The check also covers the unreduced one-component case and the exact
two- and three-component formulas. This is a finite check of the combinatorics.
"""

import argparse
from math import comb


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def partial_sum(n, s):
    if s >= n:
        return 1 << n
    return sum(comb(n, j) for j in range(s + 1))


def stop_count(h, b):
    """Optimal count for the numerical comparison with cutoff at least two.

    b(n) is B(n,s-1). Continue with a two-owner crossing exactly while
    one such step improves on stopping and choosing the best terminal.
    """
    def terminal(n):
        if n < 2:
            return n + 1
        return max(2*b(n - 1), 3*b(n - 2))

    total = 0
    while h >= 5 and terminal(h - 3) > b(h - 2):
        total += 2*b(h - 2)
        h -= 3
    return total + terminal(h)


def bound(h, s):
    """Upper bound on the number of nonempty matches with at most s pieces."""
    if h < 0 or s < 0:
        raise ValueError("budget and cutoff must be nonnegative")
    if s == 0:
        return 0
    if s == 1:
        return h + 1
    if s >= h:
        return 1 << h
    return stop_count(h, lambda n: partial_sum(n, s - 1))


def check(h, s, name, observed, expected):
    if observed != expected:
        raise ValueError(
            f"h={h}, s={s}, {name}: observed {observed}, expected {expected}"
        )


def verify(limit):
    reward = [1] * (limit + 1)  # B(n,0)
    for s in range(1, limit + 3):
        full = []
        reduced = []
        for h in range(limit + 1):
            terminal = max(t * reward[h + 1 - t] for t in range(1, h + 2))
            best = terminal
            for t in range(2, (h + 1) // 2 + 1):
                best = max(best, t * reward[h - t] + full[h - 2 * t + 1])
            full.append(best)

            if s == 1:
                check(h, s, "one component", best, h + 1)
                continue
            value = 1 if h == 0 else 2 * reward[h - 1]
            if h >= 2:
                value = max(value, 3 * reward[h - 2])
            if h >= 3:
                value = max(value, 2 * reward[h - 2] + reduced[h - 3])
            reduced.append(value)
            check(h, s, "reduced recurrence", value, best)
            check(h, s, "stopping rule", stop_count(h, reward.__getitem__), best)

            if s >= h:
                check(h, s, "saturated cutoff", best, 2**h)
            if s == 2:
                exact = (h * h + h + 7) // 3 if h >= 2 else h + 1
                check(h, s, "two components", best, exact)
            if s == 3:
                correction = (63, 68, 58)[h % 3]
                exact = ((h**3 + 3*h + correction) // 9 if h >= 5
                         else (1, 2, 4, 8, 14)[h])
                check(h, s, "three components", best, exact)
            binomial_sum = reward[h] + choose(h, s)
            numerator = choose(h + 1, s) - 4 * choose(h, s - 2)
            deficit = max(choose(h - 3, s - 2), (numerator + 2) // 3)
            upper_bound = binomial_sum - deficit
            if best > upper_bound:
                raise ValueError(f"h={h}, s={s}: F={best} exceeds {upper_bound}")
        reward = [partial + choose(n, s) for n, partial in enumerate(reward)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("max_h", type=int, nargs="?", default=100)
    parser.add_argument("--count", type=int, nargs=2, metavar=("H", "S"))
    args = parser.parse_args()
    if args.count is not None:
        h, s = args.count
        if min(h, s) < 0:
            parser.error("budget and cutoff must be nonnegative")
        print(f"h={h}, s={s}, binary bound {partial_sum(h, s)}, profile bound {bound(h, s)}")
    elif args.max_h < 0:
        parser.error("max_h must be nonnegative")
    else:
        verify(args.max_h)
        print(f"All recurrence, deficit, and control checks passed through h={args.max_h}.")
