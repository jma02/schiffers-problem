"""Nine receiver magnitudes for the two asymmetric modes, using circle log quadrature."""

import numpy as np


def circle_layer(nodes, radius, mode2, mode4, frequency, direction):
    theta = 2 * np.pi * np.arange(nodes) / nodes
    unit = np.exp(1j * theta)
    wall = radius * unit + mode2 * unit**-2 + mode4 * unit**-4
    derivative = radius - 2 * mode2 * unit**-3 - 4 * mode4 * unit**-5
    distances = np.abs(wall[:, None] - wall[None, :])
    chord = np.abs(unit[:, None] - unit[None, :])
    np.fill_diagonal(chord, 1)
    ratio = distances / chord
    np.fill_diagonal(ratio, np.abs(derivative))

    argument = -0.25 * (frequency * distances) ** 2
    bessel = np.ones_like(argument)
    regular = np.zeros_like(argument)
    term = np.ones_like(argument)
    harmonic = 0.0
    for degree in range(1, 14):
        term *= argument / degree**2
        harmonic += 1 / degree
        bessel += term
        regular += harmonic * term

    modes = np.abs(np.fft.fftfreq(nodes) * nodes)
    multipliers = np.zeros_like(modes)
    multipliers[1:] = 0.5 / modes[1:]
    log_weights = np.fft.ifft(multipliers).real
    indices = np.arange(nodes)
    log_matrix = log_weights[(indices[:, None] - indices[None, :]) % nodes]
    constant = np.log(2 / frequency) - np.euler_gamma + 0.5j * np.pi
    matrix = (
        bessel * log_matrix
        + ((constant - np.log(ratio)) * bessel + regular) / nodes
    ) / (2 * np.pi)
    rhs = np.exp(1j * frequency * np.real(np.conj(direction) * wall))
    charge = np.linalg.solve(matrix, rhs)
    return wall, charge


def log_harmonics(wall, charge, frequency):
    theta = 2 * np.pi * np.arange(9) / 9
    receiver = np.exp(1j * theta)
    phase = -1j * frequency * np.real(receiver.conj()[:, None] * wall[None, :])
    # Dividing out the common physical charge and using log1p avoids subtracting
    # a constant log far amplitude in the tiny outgoing angular harmonics.
    mean = np.mean(charge)
    offset = np.mean(charge[None, :] * np.expm1(phase), axis=1) / mean
    logs = 0.5 * np.log1p(2 * offset.real + np.abs(offset) ** 2)
    return np.array([np.mean(logs * receiver**order) for order in (2, 4)])


def main():
    radius = 1.0
    mode2 = 0.07 + 0.04j
    mode4 = -0.017 + 0.013j
    direction = np.exp(0.58j)
    exact = np.array(
        [
            np.pi * radius**2 * mode2 * direction.conj() / 8,
            -np.pi * radius**4 * (direction.conj() * mode4 - 2 * direction * mode2) / 192,
        ]
    )
    print("Predicted raw second and fourth harmonic coefficients/k^(3,5):", exact)
    print("k       single relative errors r=2,4      twin-relative errors r=2,4       grid difference")
    for frequency in (0.16, 0.08, 0.04, 0.02, 0.01, 0.005):
        values = {}
        for sign in (1, -1):
            for nodes in (77, 99):
                wall, charge = circle_layer(
                    nodes, radius, sign * mode2, sign * mode4, frequency, direction
                )
                values[sign, nodes] = log_harmonics(wall, charge, frequency) / np.array(
                    [frequency**3, frequency**5]
                )
        single = np.abs(values[1, 99] / exact - 1)
        twin = np.abs((values[1, 99] - values[-1, 99]) / (2 * exact) - 1)
        grid_error = np.max(np.abs((values[1, 99] - values[1, 77]) / exact))
        print(
            f"{frequency:<7.3g} {single[0]:9.3g} {single[1]:9.3g}"
            f"                {twin[0]:9.3g} {twin[1]:9.3g}            {grid_error:9.3g}"
        )


if __name__ == "__main__":
    main()
