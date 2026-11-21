"""One-frequency atomic recovery checks, using only Python's standard library."""

import cmath
from fractions import Fraction
from itertools import combinations


def product(a, b):
    return sum(x * y for x, y in zip(a, b))


def direction_jets(t):
    """Return omega, omega' and omega'' for stereographic (t,t²)."""
    divisor = 1 + t**2 + t**4
    derivative = 2 * t + 4 * t**3
    second = 2 + 12 * t**2
    numerators = (2*t, 2*t**2, 1-t**2-t**4)
    firsts = (2, 4*t, -derivative)
    seconds = (0, 4, -second)
    value = tuple(n / divisor for n in numerators)
    first = tuple((n - derivative*x)/divisor for n, x in zip(firsts, value))
    twice = tuple((n - 2*derivative*y - second*x)/divisor
                  for n, x, y in zip(seconds, value, first))
    return value, first, twice


def solve(rows, target):
    table = [list(row) + [v] for row, v in zip(rows, target)]
    for col in range(len(rows)):
        pivot = next(i for i in range(col, len(rows)) if table[i][col])
        table[col], table[pivot] = table[pivot], table[col]
        scale = table[col][col]
        table[col] = [value / scale for value in table[col]]
        for i, row in enumerate(table):
            if i != col:
                factor = row[col]
                table[i] = [a - factor*b for a, b in zip(row, table[col])]
    return tuple(row[-1] for row in table)


def make_trace(point, weight, background):
    def trace(t):
        direction, first, twice = direction_jets(t)
        exponent = -1j * float(product(point, direction))
        r1 = -1j * float(product(point, first))
        r2 = -1j * float(product(point, twice))
        emitted = weight * cmath.exp(exponent)
        return background + emitted, emitted * r1, emitted * (r2 + r1*r1)
    return trace


def recover_constant_plus_atom(trace):
    # This closed-form illustration assumes one atom is at zero.  No other
    # position or either weight is used by the reconstruction.
    parameters = (Fraction(0), Fraction(1), Fraction(1, 2))
    rows, values = [], []
    for t in parameters:
        _, first_angle, _ = direction_jets(t)
        _, derivative, second = trace(t)
        assert abs(derivative) > 1e-10
        rows.append(first_angle)
        values.append(-(second / derivative).imag)
    x = solve(rows, values)
    angle, speed, _ = direction_jets(parameters[0])
    value, derivative, _ = trace(parameters[0])
    wave = cmath.exp(-1j * product(x, angle))
    weight = derivative / (-1j * product(x, speed) * wave)
    return x, weight, value - weight * wave


def switching_measure():
    # Coordinate plane queries cannot see this signed cube.
    steps = ((Fraction(1), 0, 0), (0, Fraction(2), 0), (0, 0, Fraction(3)))
    cloud = {}
    for count in range(4):
        for subset in combinations(steps, count):
            x = tuple(sum(v[j] for v in subset) for j in range(3))
            cloud[x] = (-1)**count
    for omitted in range(3):
        marginal = {}
        for point, weight in cloud.items():
            projected = tuple(x for j, x in enumerate(point) if j != omitted)
            marginal[projected] = marginal.get(projected, 0) + weight
        assert not any(marginal.values())
    angle = direction_jets(Fraction(1, 2))[0]
    curve_value = sum(a * cmath.exp(-1j * float(product(x, angle)))
                      for x, a in cloud.items())
    assert abs(curve_value) > 0.1
    return abs(curve_value)


if __name__ == "__main__":
    synthetic = make_trace((1, 2, 3), -2, 3)
    location, atom, origin = recover_constant_plus_atom(synthetic)
    assert max(abs(x-y) for x, y in zip(location, (1, 2, 3))) < 1e-12
    assert abs(atom+2) < 1e-12 and abs(origin-3) < 1e-12
    print("Recovered point", tuple(round(x, 12) for x in location))
    print("Recovered signed weights", round(atom.real, 12), round(origin.real, 12))
    print("Invisible cube on the new curve", round(switching_measure(), 6))
