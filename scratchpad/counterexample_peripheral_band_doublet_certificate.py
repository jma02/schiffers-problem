"""Exact three-control doublet enclosures for stored 13-owner insertions.

By default only Python's standard library is needed. --generate builds a separate
rational witness with the numerical trial generator; it never changes the wall.
"""

import argparse
import json
import math
from fractions import Fraction as F
from pathlib import Path

from counterexample_peripheral_dipole_certificate import HERE, J, certificate, read

WITNESSES = HERE / "counterexample_peripheral_band_doublet_trials.json"
ROOT_ERROR = F(1, 10**18)
K = F("12.092744389588")


def generate(path, recenter=False):
    import numpy as np
    from counterexample_peripheral_dipole_tune import PeripheralDoublet

    wall = json.loads(path.read_text())[0]["wall"]
    model = PeripheralDoublet(wall, 44)
    if recenter:
        offsets, _, _, vectors = model.solve()
    else:
        offsets = np.zeros(3)
        _, _, vectors = model.fold(offsets)
    # The second column is the +1 chiral fundamental. All printed
    # decimal coefficients below become exact rationals in the independent verifier.
    trial = [
        [int(m), float(v.real), float(v.imag)]
        for m, v in zip(model.m, vectors[:, 1])
        if v != 0
    ]
    return offsets.tolist(), trial


def perimeter_quasimodes(height, e, deriv, rho, d0):
    # rho and d0 bound the nonnegative splitting amplitude and absolute mean.
    r_lo, ds = J - ROOT_ERROR, F(25, 10000)
    assert height + d0 + rho < F(1, 100)
    delta_k = (d0 + rho / 2) / r_lo
    assert delta_k < F(1, 10**9)
    dy = delta_k * (height + d0 + rho)
    y = 3 * rho / 2 + dy
    distance = height + y
    assert (distance + ROOT_ERROR) / J < ds
    # J1''(j)=-J1'(j)/j by the Bessel equation. |J1'''|<=1 globally.
    slope_error = deriv + distance * (F(41, 100) / r_lo + distance)
    trace = (
        e + y * slope_error + F(41, 100) * dy + (rho * F(41, 200)) * distance / F(2, 5)
    )
    trial_mass = F(9, 10) - 7 * trace
    assert trial_mass > 0
    spectral_error = (1 + delta_k) ** 2 * 7 * trace / trial_mass
    return trace, spectral_error, delta_k


def check(name, stored, rho=None, offsets=(0, 0, 0)):
    d0_center, dc_center, ds_center = map(F, offsets)
    squared = dc_center**2 + ds_center**2
    if squared:
        grid = 10**35
        traceless_center = F(math.isqrt(math.floor(grid**2 * squared)) + 1, grid)
    else:
        traceless_center = F(0)
    center_distance = abs(d0_center) + traceless_center
    wall = [F(v) for v in read(name)[0]["wall"]]
    deg = (len(wall) - 1) // 2
    for index, offset in zip((0, 2, deg + 2), (d0_center, dc_center, ds_center)):
        wall[index] += offset
    trial = [(m, F(re), F(im)) for m, re, im in stored]
    s, ds = F(24, 10000), F(25, 10000)
    _, e, deriv = certificate(wall, trial, s, ds)
    height = sum(map(abs, wall))
    if rho is None:
        rho = 40 * e
    # The angular orthogonality trial, area/harmonic lift and min-max disk
    # isolation in the original proof apply throughout this parameter range.
    assert height < F(9, 1000) and e < F(1, 10**12) and 0 < rho
    r_lo, r_hi = J - ROOT_ERROR, J + ROOT_ERROR
    d0 = rho + 30 * e
    assert height + d0 + rho < F(1, 100)
    ell = 1 + 30 * e / (r_hi + F(1, 100))
    shrink = 1 - 30 * e / (r_hi + F(1, 100))
    assert (1 + 9 * e) < ell**2 and (1 - 9 * e) > shrink**2
    trace, spectral_error, _ = perimeter_quasimodes(height, e, deriv, rho, d0)
    gap = (rho / r_hi) * (2 - 2 * d0 / r_lo)
    assert 2 * spectral_error < gap, (
        float(trace / rho),
        float(2 * spectral_error / gap),
    )
    print(
        name,
        "center_displacement/k",
        float(center_distance / K),
        "wall_l1",
        float(height),
        "trace",
        float(e),
        "other_slope",
        float(deriv),
        "rho",
        float(rho),
        "trial_trace/rho",
        float(trace / rho),
        "spectral_radius/rho",
        float(spectral_error / rho),
        "energy_separation/rho",
        float(gap / rho),
        "mean_bound",
        float(d0),
        "physical_Hausdorff_bound",
        float((center_distance + d0 + rho) / K),
    )

    if squared:
        # Evaluate at the reverse offset to the printed wall, without mean tuning.
        radius_lo = traceless_center - F(1, grid)
        mean = -d0_center
        _, error, a = perimeter_quasimodes(
            height, e, deriv, traceless_center, abs(mean)
        )
        if radius_lo / 2 > abs(mean):
            lower_margin = (mean + radius_lo / 2) / r_hi * (2 - a) - error
            upper_margin = 2 * (radius_lo / 2 - mean) / r_hi - error
            if min(lower_margin, upper_margin) > 0:
                # For ||ds||_infty <= eta*(j-.01), dilation sandwiches the new domain.
                eta = min(lower_margin, upper_margin) / 3
                assert (
                    1 - lower_margin < (1 - eta) ** 2
                    and 1 + upper_margin > (1 + eta) ** 2
                )
                exclusion = eta * (r_lo - F(1, 100)) / K
                print(
                    name,
                    "printed_1-lambda2_lower",
                    float(lower_margin),
                    "printed_lambda3-1_lower",
                    float(upper_margin),
                    "physical_radial_exclusion_lower",
                    float(exclusion),
                )
                return True
        if -mean > traceless_center / 2:
            # Both centers exceed one. Isolate two eigenvalues by their separation.
            gap = (radius_lo / r_hi) * (2 - 2 * abs(mean) / r_lo)
            margin = 2 * (-mean - traceless_center / 2) / r_hi - error
            if 2 * error < gap and margin > 0:
                eta = margin / 3
                assert 1 + margin > (1 + eta) ** 2
                assert (F(5, 2) / (r_lo - F(1, 100))) ** 2 < (1 - eta) ** 2
                exclusion = eta * (r_lo - F(1, 100)) / K
                print(
                    name,
                    "printed_lambda2-1_lower",
                    float(margin),
                    "physical_radial_exclusion_lower",
                    float(exclusion),
                )
                return True
    return False


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate", nargs="+", type=Path, metavar="WALL")
    p.add_argument(
        "--precise",
        nargs="+",
        type=Path,
        metavar="WALL",
        help="refine the centered trial using extended precision",
    )
    p.add_argument(
        "--recenter",
        nargs="+",
        type=Path,
        metavar="WALL",
        help="add a second three-control-centered witness",
    )
    p.add_argument(
        "--only", nargs="+", metavar="WALL", help="verify selected stored filenames"
    )
    p.add_argument(
        "--rho",
        type=F,
        help="dimensionless control radius (default: 40 times certified trace)",
    )
    args = p.parse_args()
    if args.generate or args.recenter or args.precise:
        data = json.loads(WITNESSES.read_text()) if WITNESSES.exists() else {}
        for path in args.generate or ():
            _, trial = generate(path)
            if isinstance(data.get(path.name), dict):
                data[path.name]["direct"] = trial
            else:
                data[path.name] = trial
        for path in args.recenter or ():
            direct = data[path.name]
            if isinstance(direct, dict):
                direct = direct["direct"]
            offsets, centered = generate(path, recenter=True)
            data[path.name] = dict(direct=direct, offsets=offsets, centered=centered)
        for path in args.precise or ():
            from counterexample_peripheral_precise_trial import precise_trial

            direct = data[path.name]
            if isinstance(direct, dict):
                direct = direct["direct"]
            offsets, centered = precise_trial(path)
            data[path.name] = dict(direct=direct, offsets=offsets, centered=centered)
        WITNESSES.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    witnesses = read(WITNESSES.name)
    if args.only:
        missing = set(args.only).difference(witnesses)
        if missing:
            p.error(f"unknown witness {', '.join(sorted(missing))}")
    for name, stored in witnesses.items():
        if args.only and name not in args.only:
            continue
        if isinstance(stored, dict):
            check(name, stored["direct"], args.rho)
            excludes = check(name, stored["centered"], args.rho, stored["offsets"])
            if name in (
                "counterexample_peripheral_band16_288.json",
                "counterexample_peripheral_band18_224.json",
                "counterexample_peripheral_band18_320.json",
                "counterexample_peripheral_band18_224_fit40.json",
                "counterexample_peripheral_band20_304_fit40.json",
                "counterexample_peripheral_band20_304.json",
                "counterexample_peripheral_band18_320_fit40.json",
            ):
                assert excludes, (
                    "The printed fitted wall should exclude the prescribed energy"
                )
        else:
            check(name, stored, args.rho)
