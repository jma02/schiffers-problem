"""Rational boundary and radial derivative enclosures for the local doublet proof."""

import json
import math
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).parent
J = F("3.8317059702075123156")
DEN = 10**35
L = 14
A = 42
S = F(1, 1000)
S_DER = F(11, 10000)
R = F(1, 5)


def number(x):
    return F(x)


def read(name):
    return json.loads((HERE / name).read_text(), parse_float=Decimal)


def j1_sign(x):
    term = x / 2
    ans = term
    for k in range(1, A):
        term *= -x * x / (4 * k * (k + 1))
        ans += term
    error = 2 * abs(term) * x * x / (4 * A * (A + 1))
    return ans - error, ans + error


def bessel_at_center(n):
    term = (J / 2) ** n / math.factorial(n)
    ans = term
    for k in range(1, A):
        term *= -J * J / (4 * k * (k + n))
        ans += term
    error = 2 * abs(term) * J * J / (4 * A * (A + n)) + F(1, 10**18)
    return ans - error, ans + error


def polynomial(n):
    w = F(1)
    coeff = [F(0)] * (L + 1)
    for a in range(A):
        power = n + 2 * a
        for ell in range(min(L, power) + 1):
            coeff[ell] += w * math.comb(power, ell)
        w *= -J * J / (4 * (a + 1) * (a + n + 1))
    # On the complex circle |x|=1/5, the full and truncated expansions
    # of n! J_n(J(1+x))/(J/2)^n are bounded by this positive majorant.
    # exp(6)<405 and J^2*(1+R)^2/4<6.
    assert (1 + R) ** n * 405 < 2 * 10**6
    tail_major = 2 * abs(w) * (1 + R) ** (n + 2 * A)
    assert J * J * (1 + R) ** 2 / (4 * (A + 1) * (A + 1 + n)) < F(1, 2)
    assert tail_major < F(1, 10**55)
    return coeff


def round_grid(x):
    return int(x * DEN)


def put(poly, key, a, b):
    old = poly.get(key, (0, 0))
    poly[key] = (old[0] + a, old[1] + b)


def mul(a, b):
    new = {}
    for i, (ar, ai) in a.items():
        for j, (br, bi) in b.items():
            put(new, i + j, ar * br - ai * bi, ar * bi + ai * br)
    return {i: (u // DEN, v // DEN) for i, (u, v) in new.items()}


def certificate(wall, trial, radius_bound=S, derivative_radius=S_DER):
    """Return rational uniform bounds at the supplied exact decimal wall and trial."""
    assert len(wall) % 2 == 1 and 0 < radius_bound < derivative_radius < R
    assert len({m for m, _, _ in trial}) == len(trial)
    assert max(abs(m) for m, _, _ in trial) <= 44
    assert [(m, re, im) for m, re, im in trial if abs(m) == 1] == [(1, F(1), F(0))]
    assert sum(abs(re) + abs(im) for _, re, im in trial) < F(11, 10)
    assert j1_sign(J - F(1, 10**18))[0] > 0 and j1_sign(J + F(1, 10**18))[1] < 0
    assert bessel_at_center(3)[0] > F(2, 5)
    a, b = bessel_at_center(0)
    assert max(abs(a), abs(b)) < F(41, 100)
    deg = (len(wall) - 1) // 2
    shape = {0: (round_grid(wall[0] / J), 0)}
    for m in range(1, deg + 1):
        re = round_grid(wall[m] / (2 * J))
        im = round_grid(-wall[deg + m] / (2 * J))
        shape[m] = (re, im)
        shape[-m] = (re, -im)
    height = sum(abs(a) for a in wall)
    assert height / J + 2 * len(shape) / F(DEN) < radius_bound
    terms = [{} for _ in range(L + 1)]
    correction_derivative = F(0)
    for m, re, im in trial:
        b = polynomial(abs(m))
        for ell, v in enumerate(b):
            terms[ell][m] = (round_grid((J / 2) * re * v), round_grid((J / 2) * im * v))
        if abs(m) != 1:
            correction_derivative += (
                (abs(re) + abs(im))
                / 2
                * sum(i * abs(b[i]) * derivative_radius ** (i - 1) for i in range(1, L + 1))
            )
    ans = {}
    for t in terms[::-1]:
        ans = mul(ans, shape)
        for key, (a, b) in t.items():
            put(ans, key, a, b)
    norm = F(sum(abs(a) + abs(b) for a, b in ans.values()), DEN)
    # Cauchy bound on the omitted Taylor terms, including derivative.
    tail = 2 * 10**6 * (radius_bound / R) ** (L + 1) / (1 - radius_bound / R)
    d_ratio = derivative_radius / R
    dtail = 2 * 10**6 / R * (L + 1) * d_ratio**L / (1 - d_ratio)**2
    # The 42-term truncation has analytic norm <1e-55 on |x|=R.
    # The extra factors cover its compositional and differentiated Laurent tails.
    omitted_a = F(1, 10**55)
    correction_derivative += (dtail + omitted_a / R) / (1 - d_ratio)**2
    input_modes = len(trial)
    output_modes = 2 * (max(abs(m) for m, _, _ in trial) + L * deg) + 1
    quant = 2 * (input_modes + output_modes) / F(DEN) / (1 - radius_bound)
    # Cauchy series bound on d/dx of the normalized trial, including j0/2.
    field_weight = J / 2 * sum(abs(re) + abs(im) for _, re, im in trial)
    x_derivative = field_weight * 2 * 10**6 / R / (1 - radius_bound / R)**2
    shape_error = x_derivative * 2 * len(shape) / F(DEN)
    bound = norm + field_weight * (tail + omitted_a / (1 - radius_bound / R)) + quant + shape_error
    assert (height + F(1, 10**18)) / J < derivative_radius
    bound += (1 + correction_derivative) * F(1, 10**18)
    return norm, bound, correction_derivative


def main():
    wall = list(map(number, read("counterexample_peripheral_exact_doublet_candidate.json")[0]["wall"]))
    trial = [(m, number(re), number(im)) for m, re, im in read("counterexample_peripheral_dipole_trial.json")]
    assert sum(map(abs, wall)) < F(35, 10000)
    norm, bound, derivative = certificate(wall, trial)
    print("nominal boundary l1", float(norm), "certified upper bound", float(bound),
          "other-mode radial derivative upper bound", float(derivative))
    assert derivative < F(537, 10**6) and bound < F(7963, 10**19)


if __name__ == "__main__":
    main()
