"""Check an origin-to-radius-24 path for the saved two-sector host and plane.

Run with one BLAS thread to limit memory use. The pressure bounds apply to the
finite combined layers in floating point. Their refinement measures numerical
agreement. The separate 80-path-clearance.py verifies the continuous geometry.
"""

import argparse
import json
import numpy as np
from path_bounds import ESCAPE_VERTICES, RECORD, check_line, native_solution


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, nargs="+", default=[1800, 2400, 3000])
    parser.add_argument("--samples-per-unit", type=int, default=350)
    args = parser.parse_args()
    if any(n < 4 or n % 2 for n in args.nodes) or args.samples_per_unit <= 0:
        parser.error("Use even wall node counts >=4 and a positive sampling rate.")
    record = json.loads(RECORD.read_text())
    paths = [np.linspace(a, b, int(np.ceil(abs(b-a) * args.samples_per_unit)) + 1)
             for a, b in zip(ESCAPE_VERTICES[:-1], ESCAPE_VERTICES[1:])]
    previous = None
    for n in args.nodes:
        solution = native_solution(record, n)
        results = [check_line(solution, points) for points in paths]
        print(f"{n} nodes per solid, |U(origin)|={abs(results[0][0][0]):.9f}, "
              f"|U(endpoint)|={abs(results[-1][0][-1]):.9f}")
        print("Continuous finite-layer lower bounds", np.round([r[1] for r in results], 8))
        if previous is not None:
            sampled = [max(abs(v1-v0)) for (v1, _, _), (v0, _, _) in zip(results, previous)]
            continuous = max(d + r[2] + p[2] for d, r, p in zip(sampled, results, previous))
            print(f"Successive layers, maximum sampled complex difference {max(sampled):.6g}, "
                  f"continuous upper estimate {continuous:.6g}")
        assert min(r[1] for r in results) > 0
        previous = results


if __name__ == "__main__":
    main()
