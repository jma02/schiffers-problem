"""Checks for equal-residue-at-zero.md, using standard Python and mpmath."""
from itertools import combinations
from cmath import exp
from math import pi
import mpmath as mp


def count(n):
    # Angles on the full circle are integers modulo 2n. An unoriented
    # line has a unique representative among 0,...,n-1.
    def group(j):
        return frozenset({j % (2*n), (-j) % (2*n)})

    checks = 0
    for size in (2, 3):
        for lines in combinations(range(n), size):
            if size == 2 and (0 in lines or sum(lines) == n):
                continue
            signs = {v+l for v in lines for l in [0,n]}
            groups = {group(i) for i in signs}
            assert len(groups) >= 3
            nonreal = [u for u in lines if u]
            assert len(nonreal) >= 2
            for s in range(2*n):
                retained = [g for g in groups if s not in g]
                assert len(retained) >= 2
                assert any(len(g)==2 for g in retained)
                if s % n == 0:
                    for u in nonreal:
                        distance = min(u, n-u)
                        assert any(max(v,n-v)>distance for v in nonreal)
                    continue
                # The cosine projection is strictly ordered by this
                # angular distance on [0,pi].
                def dist(t):
                    return min((t-s) % (2*n), (s-t) % (2*n))
                values = [tuple(dist(v) for v in g) for g in retained]
                assert all(len(set(V))==len(V) for V in values)
                smallest = min(min(V) for V in values)
                assert 0 < smallest < n
                if len(retained)==len(groups):
                    assert any(smallest not in V for V in values)
                else:
                    assert len(group(s)) == 2
                checks += 1
            a, b = [exp(1j*pi*u/n) for u in nonreal[:2]]
            assert abs(1/(a*a-1)-1/(b*b-1)) > 1.e-9
    return checks


def pole():
    mp.mp.dps = 36
    for b in [-2, -.5, 0, .5, 2]:
        A = abs(b)+mp.mpf('2.25')
        def f(x):
            return (mp.exp((A+1j*x)**2/2)/(A+b+1j*x)).real
        left = mp.quad(f, [0,1,2,4,8,16])/mp.pi
        right = mp.quad(lambda t: mp.exp(-b*t-t*t/2),
                        [0, 1, 2, 4, 8, 16, mp.inf])/mp.sqrt(2*mp.pi)
        assert right > 0 and abs(left-right) < mp.mpf('1e-25')
    print("All five pole integrals passed.")


if __name__ == "__main__":
    print(sum(count(n) for n in (8, 9, 12, 15)), "off-diagonal grid tests passed.")
    pole()
