"""Check the planar intensity orientation formula on a physical sound-soft disk."""

import ctypes
import ctypes.util
import math
import os

import numpy as np


ORDER = 5
INDICES = [(i, j) for i in range(ORDER + 1) for j in range(ORDER + 1 - i)]
J = np.array([[0.0, -1.0], [1.0, 0.0]])


def bessel_functions():
    if os.name == "nt":
        library = ctypes.CDLL("ucrtbase.dll")
        names = ("_jn", "_yn")
    else:
        library = ctypes.CDLL(ctypes.util.find_library("m"))
        names = ("jn", "yn")
    functions = []
    for name in names:
        function = getattr(library, name)
        function.argtypes = (ctypes.c_int, ctypes.c_double)
        function.restype = ctypes.c_double
        functions.append(function)
    return functions


def constant(value):
    result = np.zeros((ORDER + 1, ORDER + 1), dtype=np.result_type(value, float))
    result[0, 0] = value
    return result


def product(left, right):
    result = constant(left[0, 0] * right[0, 0])
    for i, j in INDICES:
        result[i, j] = sum(
            left[s, t] * right[i - s, j - t]
            for s in range(i + 1) for t in range(j + 1)
        )
    return result


def gradient(jet):
    result = np.zeros((2, ORDER + 1, ORDER + 1))
    for i, j in INDICES:
        if i:
            result[0, i - 1, j] = i * jet[i, j]
        if j:
            result[1, i, j - 1] = j * jet[i, j]
    return result


def log_jet(jet):
    value = jet[0, 0]
    delta = jet / value - constant(1.0)
    result = constant(math.log(value))
    power = constant(1.0)
    for order in range(1, ORDER + 1):
        power = product(power, delta)
        result += (-1) ** (order - 1) * power / order
    return result


def disk_jet(x, y, modes):
    first, second = bessel_functions()
    radius, angle = math.hypot(x, y), math.atan2(y, x)

    def hankel(m, r):
        return complex(first(m, r), second(m, r))

    traces = {}
    for m in range(-modes - ORDER, modes + ORDER + 1):
        traces[m] = hankel(m, radius) * np.exp(1j * m * angle)
    coefficients = {
        m: -(1j ** m) * first(m, 1.0) / hankel(m, 1.0)
        for m in range(-modes, modes + 1)
    }
    field = constant(0j)
    for i, j in INDICES:
        n = i + j
        derivative = (1j ** i) * np.exp(1j * x) if j == 0 else 0j
        for s in range(i + 1):
            for t in range(j + 1):
                plus = s + t
                weight = math.comb(i, s) * math.comb(j, t) * (-1) ** (j - t + plus)
                derivative += weight * sum(
                    coefficient * traces[m + 2 * plus - n]
                    for m, coefficient in coefficients.items()
                ) / (2 ** n * 1j ** j)
        field[i, j] = derivative / math.factorial(i) / math.factorial(j)
    return field


def evaluate(x, y, modes):
    field = disk_jet(x, y, modes)
    intensity = product(field, np.conjugate(field)).real
    log_rho = 0.5 * log_jet(intensity)
    a = gradient(log_rho)
    hessian = np.array([gradient(entry) for entry in a])
    q = constant(1.0) + hessian[0, 0] + hessian[1, 1]
    q += product(a[0], a[0]) + product(a[1], a[1])
    ell = 0.5 * log_jet(q)
    b = gradient(ell)
    rhs = -0.5 * (gradient(b[0])[0] + gradient(b[1])[1])
    rhs -= product(a[0], b[0]) + product(a[1], b[1])
    matrix = hessian.copy()
    for i in range(2):
        for j in range(2):
            matrix[i, j] -= product(a[i], b[j]) + product(b[i], a[j])
            matrix[i, j] -= 2 * product(a[i], a[j])
    value = matrix[:, :, 0, 0]
    eig, vectors = np.linalg.eigh(value)
    fraction = (rhs[0, 0] - eig[0]) / (eig[1] - eig[0])
    assert 0.0 < fraction < 1.0
    candidates = [
        math.sqrt(1 - fraction) * vectors[:, 0] + sign * math.sqrt(fraction) * vectors[:, 1]
        for sign in [1, -1]
    ]
    truth = np.imag(np.array([field[1, 0], field[0, 1]]) / field[0, 0])
    truth /= np.linalg.norm(truth)
    results = []
    for n in candidates:
        angle_gradient = -J @ b[:, 0, 0] - 2 * (a[:, 0, 0] @ n) * (J @ n)
        residual = np.array([n @ matrix[:, :, 1, 0] @ n, n @ matrix[:, :, 0, 1] @ n])
        residual += 2 * ((J @ n) @ value @ n) * angle_gradient
        residual -= np.array([rhs[1, 0], rhs[0, 1]])
        results.append((np.linalg.norm(residual), abs(n @ truth)))
    results.sort()
    return results


if __name__ == "__main__":
    for point in [(1.6, 0.7), (0.8, 1.5), (-1.3, 0.9)]:
        previous = evaluate(*point, 12)
        current = evaluate(*point, 18)
        assert np.allclose(previous, current, atol=1e-7, rtol=1e-7)
        assert current[0][0] < 1e-7 and current[0][1] > 1 - 1e-12
        assert current[1][0] > 1e-6 and current[1][1] < 1 - 1e-8
        print(f"{point}: fifth-jet residuals {current[0][0]:.3g}, {current[1][0]:.6g}; "
              f"orientation agreement {current[0][1]:.12f}, {current[1][1]:.9f}")
