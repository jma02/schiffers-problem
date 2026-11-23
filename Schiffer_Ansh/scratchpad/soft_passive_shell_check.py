"""Check the native time-reversal and two-moment loss bounds on concentric spheres."""

from math import cos, factorial, pi, sin


def dimension_product(order):
    return factorial(2 * order + 1) / (2**order * factorial(order))


def hankel_table(x, top):
    # Upwards recurrence is stable for y_l; the regular j_l uses its series.
    y = [-cos(x) / x, -cos(x) / x**2 - sin(x) / x]
    for order in range(1, top):
        y.append((2 * order + 1) * y[-1] / x - y[-2])
    j = []
    for order in range(top + 1):
        term = x**order / dimension_product(order)
        total = term
        for index in range(1, 80):
            term *= -(x * x) / (2 * index * (2 * order + 2 * index + 1))
            total += term
            if abs(term) < 1e-19 * abs(total):
                break
        j.append(total)
    return j, [complex(a, b) for a, b in zip(j, y)]


def sphere_test(k, inner_radius, outer_radius, strength, top=42):
    ji, hi = hankel_table(k * inner_radius, top)
    jo, ho = hankel_table(k * outer_radius, top)
    degrees = range(top + 1)
    multiplicity = [2 * n + 1 for n in degrees]
    incident = [multiplicity[n] * 1j**n for n in degrees]
    fk = [1j * m * j / (k * h) for m, j, h in zip(multiplicity, ji, hi)]
    fd = [1j * m * j / (k * h) for m, j, h in zip(multiplicity, jo, ho)]
    delta = [a - b for a, b in zip(fk, fd)]
    exterior_mode = [jo[n] - ji[n] * ho[n] / hi[n] for n in degrees]
    h = [a * b for a, b in zip(incident, exterior_mode)]
    trace_layer = [1j * k * outer_radius**2 * a * b for a, b in zip(ho, exterior_mode)]
    y = [a / (1 - 1j * strength * m) for a, m in zip(h, trace_layer)]
    reversed_incident = [
        (incident[n] - 2j * k * 1j**n * fk[n].conjugate()) * (-1)**n for n in degrees
    ]
    boundary_derivative = [-1j / (k * outer_radius**2 * z) for z in ho]
    q = [a * b for a, b in zip(incident, boundary_derivative)]
    q_reverse = [a * b for a, b in zip(reversed_incident, boundary_derivative)]

    def inner(a, b, radius):
        return 4 * pi * radius**2 * sum(x * z.conjugate() / m for x, z, m in zip(a, b, multiplicity))

    def norm_squared(a):
        return inner(a, a, outer_radius).real

    v1 = [a.conjugate() + 1j * strength * z for a, z in zip(q_reverse, h)]
    v2 = [a.conjugate() + 1j * strength * z.conjugate() for a, z in zip(q, h)]
    c1 = 4 * pi * sum(delta) - 2j * k * inner(delta, fk, 1)
    c2 = 4 * pi * sum((-1)**n * delta[n] for n in degrees)
    assert abs(inner(y, v1, outer_radius) - c1) < 1e-10 * max(1, abs(c1))
    assert abs(inner(y, v2, outer_radius) - c2) < 1e-10 * max(1, abs(c2))
    assert abs(c1.imag + k * inner(delta, delta, 1).real) < 1e-10 * max(1, abs(c1))
    alpha = inner(v2, v1, outer_radius) / norm_squared(v1)
    v2_perp = [b - alpha * a for a, b in zip(v1, v2)]
    single = strength * abs(c1)**2 / norm_squared(v1)
    double = single + strength * abs(c2 - alpha.conjugate() * c1)**2 / norm_squared(v2_perp)
    exact = strength * norm_squared(y)
    upper = min(strength * norm_squared(h), norm_squared(q) / strength)
    assert 0 < single < double <= exact <= upper
    return single, double, exact, upper


if __name__ == "__main__":
    print("k, inner radius, outer radius, strength | one moment, two moments, true loss, upper bound")
    for inputs in ((1, 0.4, 1, 0.6), (2.5, 0.8, 1.7, 2), (3.1, 0.75, 2, 5)):
        answers = sphere_test(*inputs)
        refined = sphere_test(*inputs, top=52)
        assert all(abs(a - b) < 1e-10 * max(1, abs(a)) for a, b in zip(answers, refined))
        print(inputs, *(f"{v:.9g}" for v in answers))
