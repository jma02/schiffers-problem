"""Finite-dimensional check of the two singular directions in reversed-column.md."""

import math
import numpy as np


def main():
    size = 16
    theta = 2 * math.pi * np.arange(size) / size
    modes = np.abs(np.fft.fftfreq(size) * size)
    fourier = np.fft.fft(np.eye(size), axis=0, norm="ortho")
    identity = np.eye(size)
    antipode = np.roll(identity, size // 2, axis=0)
    delta = identity[:, 0]
    opposite = antipode @ delta

    def conjugation(vector):
        return antipode @ vector.conjugate()

    def multiplier(values):
        return fourier.conj().T @ np.diag(values) @ fourier

    # Even, nonconstant phases suffice to check the abstract identities.
    root = multiplier(np.exp(0.7j * np.exp(-0.1 * modes**2)))
    first = root @ root
    tail = root @ delta - delta
    data = np.column_stack((delta, opposite, tail, conjugation(tail)))
    functional = np.linalg.pinv(data)[0, :]
    shear = np.outer(tail, functional)
    shear += np.outer(conjugation(tail), functional.conj() @ antipode)
    inverse = identity - shear
    sine = np.sin(theta)
    sine[[0, size // 2]] = 0.0
    heat = multiplier(np.exp(-0.04 * modes**2))
    base = np.diag(sine) @ heat @ np.diag(sine)
    generator = inverse.conj().T @ base @ inverse
    eigenvalues, eigenvectors = np.linalg.eigh(generator)
    phase = np.exp(1j * eigenvalues / (1 + max(eigenvalues)))
    second = root @ (eigenvectors * phase) @ eigenvectors.conj().T @ root
    difference = second - first
    residuals = np.linalg.norm(difference, axis=0)
    singular_values = np.linalg.svd(difference, compute_uv=False)
    errors = {
        "unitarity": np.linalg.norm(second.conj().T @ second - identity),
        "reciprocity": np.linalg.norm(second - antipode @ second.T @ antipode),
        "given incident direction": residuals[0],
        "reversed data": np.linalg.norm(difference @ conjugation(first @ delta)),
    }
    for name, value in errors.items():
        print(f"{name}: {value:.4g}")
    print(f"smallest other column residual: {min(residuals[1:]):.4g}")
    print(f"smallest nonzero singular value: {singular_values[-3]:.4g}")
    assert max(errors.values()) < 1e-12
    assert min(residuals[1:]) > 1e-5
    assert singular_values[-2] < 1e-12 < singular_values[-3]


if __name__ == "__main__":
    main()
