"""Check the exact circular constant-mode normalization using convergent real series."""

import math


EULER = 0.5772156649015328606


def j0_y0(z):
    j0 = 1.0
    correction = 0.0
    term = 1.0
    harmonic = 0.0
    for m in range(1, 21):
        term *= -(z*z/4)/(m*m)
        harmonic += 1.0/m
        j0 += term
        correction -= harmonic*term
    y0 = (2/math.pi)*((math.log(z/2)+EULER)*j0+correction)
    return j0, y0


def matched_origin_weight(ell, log_radius):
    # Exterior integrated physical flux is -4i / H0(ka), by the Wronskian.
    # The real point-source charge agrees in its radial mode after testing
    # the interior equation with J0(kr).
    k = 2*math.exp(-EULER-ell)
    j0, y0 = j0_y0(k*math.exp(log_radius))
    return -4*j0*y0/(j0*j0+y0*y0)


def radius_shift(ell, seed):
    target = 2*math.pi/(ell-seed)
    lower, upper = seed, seed+4/(ell-seed)
    assert matched_origin_weight(ell, lower) < target < matched_origin_weight(ell, upper)
    for _ in range(65):
        midpoint = (lower+upper)/2
        if matched_origin_weight(ell, midpoint) < target:
            lower = midpoint
        else:
            upper = midpoint
    return (lower+upper)/2-seed


if __name__ == "__main__":
    seed = 0.3
    expected = math.pi**2/4
    errors = []
    for ell in (10, 20, 40, 80):
        scaled = (ell-seed)*radius_shift(ell, seed)
        errors.append(abs(scaled-expected))
        print(f"ell={ell:2}  scaled log-radius shift={scaled:.9f}")
    assert all(b < a for a, b in zip(errors, errors[1:]))
    assert errors[-1] < 0.001
    print(f"predicted limit {expected:.9f}")
