"""Finite checks for doubling with sound-soft material in the disks.

The combinatorial tests use scalar traces only. They do not simulate
a counterexample or verify the compactness and PDE arguments.
"""
from itertools import product
from math import log, pi
import numpy as np


def large_pairs():
    # Multiplicity two at each ordered pair saturates the elementary
    # pigeonhole count. A third occurrence forces the K_3,3 obstruction.
    for n in range(1, 9):
        pairs = list(product(range(n), repeat=2))
        marks = 2*pairs
        assert max(marks.count(p) for p in pairs) == 2
        marks.append(pairs[-1])
        assert len(marks) == 2*n*n+1
        assert max(marks.count(p) for p in pairs) >= 3
    for n in (1, 2):
        pairs = list(product(range(n), repeat=2))
        for marks in product(pairs, repeat=2*n*n+1):
            assert max(marks.count(p) for p in pairs) >= 3
    assert 9 > 2*6-4
    print("Pair repetition and bipartite edge count passed")


def level_selection():
    tau = 0.37
    m = 19
    angles = np.linspace(0., 2*pi, 32769)
    # Nonmonotone traces with unequal growth, all starting at one.
    for count in (4, 16, 64):
        levels = log(8/tau)+np.arange(count)*log(80/tau)
        lo, hi = levels+log(tau/4), levels+log(10)
        lengths = np.zeros(count)
        total = 0.
        for j in range(m):
            r = 1+j/20
            u = ((hi[-1]+3)*np.sin(angles/2)**2
                 *(1.2+.2*np.cos((j+1)*angles)))
            initial = np.maximum.accumulate(u)
            i, k = np.searchsorted(initial, lo), np.searchsorted(initial, hi)
            assert k[-1] < len(angles) and np.all(k[:-1] <= i[1:])
            lengths += r*(angles[k]-angles[i])
            total += 2*pi*r
        assert lengths.sum() <= total+1e-10
        assert lengths.min() <= total/count+1e-10
    print("Common first-hit level and marked lengths passed")


def circular_energy():
    # Use log radius. Angular derivative energy has no radial weight
    # in these coordinates, including after a change of scale.
    x = 2*pi*np.arange(1024)/1024
    f = np.sin(x)**2*(1+.31*np.cos(5*x))
    df = (np.sin(2*x)*(1+.31*np.cos(5*x))
          -1.55*np.sin(x)**2*np.sin(5*x))
    energy = 2*pi*np.mean(df**2)
    assert min(f) == 0 and max(f)**2 <= 2*pi*energy
    for length in (1., 4., 10., 100.):
        amp = (1+.2*np.sin(np.arange(200)*pi/100))/np.sqrt(length)
        E = length*np.mean(amp**2)*energy
        assert min(amp)*max(f) <= np.sqrt(2*pi*E/length)
        for eta in (.1, .3, .9):
            bad = length*np.mean(amp*max(f) >= eta/4)
            assert bad <= 32*pi*E/eta**2
    assert 2*pi/log(3./2) == 2*pi/log(30./20)
    print("Logarithmic circle bounds and radial comparison passed")


if __name__ == "__main__":
    large_pairs()
    level_selection()
    circular_energy()
