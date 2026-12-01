"""Continue the polygon's last point through the far exterior of the saved host."""

import argparse
import json
from math import ceil, comb

import numpy as np

from path_bounds import (
    ESCAPE_VERTICES, RECORD, chord_minimum, field_at, kernel_derivatives,
    native_solution, scattered_second,
)

RING = 3200.
DIRECTION = ESCAPE_VERTICES[-1] / abs(ESCAPE_VERTICES[-1])


def ray_lower(solution):
    # On these first two intervals the outgoing wave can be larger than one.
    lower = 1.
    for start, end in [(24., 32.), (32., 50.)]:
        second = scattered_second(solution, start*DIRECTION, end*DIRECTION) + solution.k**2
        r = np.linspace(start, end, 1 + ceil((end-start) * np.sqrt(second/.016)))
        u = field_at(solution, r*DIRECTION)
        lower = min(lower, chord_minimum(u) - second*(r[1]-r[0])**2/8)
    near = lower
    outer = 1.
    start = 50.
    while start < RING:
        end = min(start*2, RING)
        second = scattered_second(solution, start*DIRECTION, end*DIRECTION)
        r = np.linspace(start, end, 1 + ceil((end-start) * np.sqrt(second/.8)))
        z = r*DIRECTION
        w = field_at(solution, z)-solution.incident(z)
        outer = min(outer, 1-max(abs(w))-second*(r[1]-r[0])**2/8)
        start = end
    return near, outer


def all_exterior(solution, count=4096):
    z = RING * np.exp(2j*np.pi*np.arange(count)/count)
    w = field_at(solution, z) - solution.incident(z)
    discrete_sum = np.mean(abs(np.fft.fft(w)))
    # Differentiating with respect to observation angle instead rotates the source
    # and its normal. The chain rule groups derivatives of the source by set partitions.
    stirling = [[1], [0,1], [0,1,1], [0,1,3,1], [0,1,7,6,1]]
    fourth = 0.
    for wall, mu in zip(solution.boundaries, solution.densities):
        radius = abs(wall.points)
        g = kernel_derivatives(solution.k, RING-radius, 5)
        mono = sum(s*radius**j*g[j] for j,s in enumerate(stirling[4]))
        dip = sum(comb(4,a)*s*radius**j*g[j+1]
                  for a in range(5) for j,s in enumerate(stirling[a]))
        fourth += np.dot(abs(mu)*wall.weight, solution.k*mono + dip)
    # Sum of absolute true coefficients <= sampled sum + twice the aliased tail.
    tail = 4*fourth/(3*(count//2-1)**3)
    return discrete_sum, tail


def check(data, nodes, adapted):
    solution = native_solution(data, nodes, adapted)
    near, outer = ray_lower(solution)
    sample, tail = all_exterior(solution)
    print(f"{nodes} {'adapted' if adapted else 'balanced'} nodes: "
          f"path lower [24,50] {near:.6f}, [50,{RING:g}] {outer:.6f}; "
          f"circle Fourier sum <= {sample:.6f} + {tail:.6f}; "
          f"all-exterior lower {1-sample-tail:.6f}", flush=True)
    assert min(near, outer, 1-sample-tail) > 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, default=3000)
    parser.add_argument("--adapted", action="store_true")
    args = parser.parse_args()
    data = json.loads(RECORD.read_text())
    check(data, args.nodes, args.adapted)
