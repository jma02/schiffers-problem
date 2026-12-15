"""Finite checks for directions-across-convex-arrangements.md.

The topology and continuation arguments are proved in the note.
No numerical approximation of scattering data enters these checks.
"""
from itertools import combinations, permutations


def verify_involutions():
    base = {0, 1}
    seen = set()
    for g in permutations(range(6)):
        if any(g[g[i]] != i for i in range(6)):
            continue
        image = {g[i] for i in base}
        directions = base | image
        fixed = sum(g[i] == i for i in directions)
        cycles = (len(directions) - fixed) // 2
        even, odd = 2 * (fixed + cycles), 2 * cycles
        if image == base:
            expected = (4, 0) if fixed else (2, 2)
        elif len(image & base) == 1:
            expected = (4, 2)
        else:
            expected = (4, 4)
        assert (even, odd) == expected
        seen.add(expected)
    assert len(seen) == 4


def verify_shared_fields():
    pairs = list(map(set, combinations(range(6), 2)))
    for left in pairs:
        for right in pairs:
            for h in range(4, 11):
                for rank in (4, 6, 8):
                    if rank > h or rank < 2 * len(left | right):
                        continue
                    kernel_complex = (8 - rank) // 2
                    assert kernel_complex <= len(left & right)
                    if h <= 7:
                        assert len(left & right) >= kernel_complex >= 1
                    if h <= 5:
                        assert left == right and kernel_complex == 2
                    if h <= 7 and left != right:
                        assert kernel_complex == len(left & right) == 1


def verify_spanning():
    for n in range(3, 31):
        for s in (n - 1, n):
            for h in range(4, 2 * s + 2):
                reached = {4}
                for count in range(2, s + 1):
                    reached = {d + r for d in reached for r in (2, 4)
                               if d + r <= h}
                    assert all(d >= 2 * count + 2 for d in reached)
                assert not reached
            # At the next integer the dimension argument alone can saturate.
            assert 4 + 2 * (s - 1) == 2 * s + 2


if __name__ == "__main__":
    verify_involutions()
    verify_shared_fields()
    verify_spanning()
    print("Passed: involutions, two-experiment kernels, spanning thresholds.")
