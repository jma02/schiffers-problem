"""Compare the planar lens resonance formula with angular ODE quadrature."""

from cmath import exp
from math import cos, pi, sin


def potential_terms(chart, degree, k):
    """Angular Fourier coefficients of the degree-h term of k² |F'|²."""
    derivative = [(j + 1) * value for j, value in enumerate(chart)]
    potential = [{} for _ in range(degree + 1)]
    for i, a in enumerate(derivative):
        for j, b in enumerate(derivative):
            if i + j <= degree:
                row = potential[i + j]
                row[i - j] = row.get(i - j, 0) + k * k * a * b.conjugate()
    return potential


def evaluate(row, angle):
    return sum(coefficient * exp(1j * mode * angle)
               for mode, coefficient in row.items())


def rational_recurrence(n, p, q, potential):
    angle = p * pi / q
    rows = [{0: -1j}]
    for j in range(1, q + 1):
        forcing = {}
        for h in range(j - 1):
            for mode, value in potential[h].items():
                for other_mode, other_value in rows[j - 2 - h].items():
                    index = mode + other_mode
                    forcing[index] = forcing.get(index, 0) - value * other_value
        row = {index: value / ((j - index) * (2 * n + j + index))
               for index, value in forcing.items()}
        lower = evaluate(row, 0).real
        upper = evaluate(row, angle).real
        if j == q:
            return -(upper - (-1) ** p * lower) / n
        row[j] = complex(-lower, (upper - lower * cos(j * angle)) / sin(j * angle))
        rows.append(row)


def ode_quadrature(n, p, q, potential, count=2400):
    """Shoot Dirichlet ODEs using the integral initial-value solution."""
    angle = p * pi / q
    step = angle / count
    grid = [j * step for j in range(count + 1)]
    values = [[evaluate(row, theta).real for theta in grid] for row in potential]
    fields = [[sin(n * theta) for theta in grid]]
    for j in range(1, q + 1):
        frequency = n + j
        sine = [sin(frequency * theta) for theta in grid]
        cosine = [cos(frequency * theta) for theta in grid]
        source = [-sum(values[h][i] * fields[j - 2 - h][i] for h in range(j - 1))
                  for i in range(count + 1)]
        integral_cos = integral_sin = 0
        particular = [0]
        for i in range(1, count + 1):
            integral_cos += step * (source[i] * cosine[i]
                                    + source[i - 1] * cosine[i - 1]) / 2
            integral_sin += step * (source[i] * sine[i]
                                    + source[i - 1] * sine[i - 1]) / 2
            particular.append((sine[i] * integral_cos - cosine[i] * integral_sin)
                              / frequency)
        if j == q:
            return -particular[-1] / (n * cos(n * angle))
        slope = -particular[-1] / sine[-1]
        fields.append([value + slope * s for value, s in zip(particular, sine)])


def main():
    k = 1.6
    test_cases = [(1, 3), (2, 3), (1, 4), (3, 4), (2, 5), (5, 7)]
    largest_difference = 0
    comparisons = 0
    for p, q in test_cases:
        for chart in ([1] + [0] * (q - 3) + [0.37 - 0.21j],
                      [1] + [complex(0.3**j, (-0.4)**j) for j in range(1, q)]):
            potential = potential_terms(chart, q - 2, k)
            for n in (q, 2 * q, 5 * q):
                algebra = rational_recurrence(n, p, q, potential)
                independent = ode_quadrature(n, p, q, potential)
                difference = abs(algebra - independent)
                largest_difference = max(largest_difference, difference)
                assert difference < 2e-8, (n, p, q, algebra, independent)
                comparisons += 1
                if len(chart) == q - 1:
                    bend = chart[-1]
                    angle = p * pi / q
                    mismatch = (bend * exp(1j * (q - 2) * angle)).imag
                    mismatch -= (-1)**p * bend.imag
                    closed_form = k*k*(q-2)*mismatch / (4*(n+1)*(n+q-1))
                    assert abs(algebra - closed_form) < 1e-14
    print(f"{comparisons} ODE comparisons, maximum absolute error {largest_difference:.3g}")


if __name__ == "__main__":
    main()
