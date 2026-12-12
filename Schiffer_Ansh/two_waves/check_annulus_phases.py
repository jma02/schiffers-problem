"""Check signs, normalizations and unwanted terms in (9) for the first response.

Requires NumPy. This tests the angular and radial sums, not the full
multiple scattering system or the existence of the Brouwer fixed point.
"""
import numpy as np

kappa = np.sqrt(2/np.pi)*np.exp(-1j*np.pi/4)


def normalized_hankel(r, orders):
    # Large-r expansion of sqrt(r) exp(-ir) H_m(r) / kappa for |m| <= 2.
    m = np.abs(orders)
    total = np.ones((len(r), len(m)), dtype=complex)
    term = total.copy()
    for h in range(1, 10):
        term *= 0.5j*(m**2 - (h-0.5)**2)/(h*r[:, None])
        total += term
    return (-1j)**m * total


def check(R, alpha):
    M = 2
    N = 64*R
    m = np.arange(-M, M+1)
    radii = np.arange(R, 2*R)
    beta = 2*np.pi*np.arange(N)/N
    d = np.array([0., alpha])
    direction = np.cos(beta[None, :]-d[:, None])
    # Test orders of both signs, with different complex coefficients.
    target = np.array([[0, 0, 0, 1j, 0], [1, 0, 0, 0, 1-1j]], complex)
    incident = (1j)**np.abs(m)*np.exp(-1j*d[:, None]*m)
    coeff = (target-incident)/(-1j*kappa*(-1j)**np.abs(m))
    b = np.fft.ifft(np.stack([
        np.bincount(m % N, row.real, minlength=N) +
        1j*np.bincount(m % N, row.imag, minlength=N)
        for row in coeff]), axis=1)*N
    # Fejer majorant by discrete convolution on the same grid.
    freq = np.abs(np.fft.fftfreq(N)*N)
    kernel = 2*np.maximum(1-freq/(2*M), 0) + np.maximum(1-freq/M, 0)
    G = 1 + 2*np.fft.ifft(kernel*np.fft.fft(np.abs(b).sum(axis=0))).real
    assert np.min(G-2*np.abs(b).sum(axis=0)) > 0.99
    response = incident.copy()
    isolated = incident.copy()
    mirror = np.zeros_like(incident)
    weights = normalized_hankel(radii, m)
    for r, mult in zip(radii, weights):
        phase = np.exp(1j*r*(1+direction))
        strength = G+2*np.real((b*phase.conjugate()).sum(axis=0))
        assert strength.min() > 0.99
        modes = np.fft.fft(strength*phase, axis=1)[:, m]/N
        response += -1j*kappa*mult*modes/R
        isolated += -1j*kappa*mult*coeff/R
        if alpha == np.pi:
            flip = np.conjugate(coeff[::-1, ::-1])
            mirror += -1j*kappa*mult*np.exp(2j*r)*flip/R
    matched_error = np.max(np.abs(isolated-target))
    mirror_error = np.max(np.abs(mirror))
    other_error = np.max(np.abs(response-isolated-mirror))
    assert matched_error < 6/R
    assert mirror_error < 6/R
    print(R, *(f"{v:.6g}" for v in (matched_error, mirror_error, other_error)))


if __name__ == "__main__":
    for angle in (np.pi, 1.3):
        print(f"angle {angle:.6f}")
        print("R  matched_error  opposite_term  other_terms")
        for size in (32, 64, 128, 256):
            check(size, angle)
