"""Numerical checks for prolate-cost-of-missing-sectors.md. Requires NumPy."""
import numpy as np


def continuous(length, width, fraction=1., displacement=0., n=64):
    # I is centered here since only frequency differences occur.
    t, weights = np.polynomial.legendre.leggauss(n)
    t *= length/2
    root = np.sqrt(weights*length/2)
    diff = t[None, :] - t[:, None]
    kernel = (fraction*width/np.pi * np.sinc(width*diff/np.pi)
              * np.exp(1j*displacement*diff))
    matrix = np.eye(n) - root[:, None]*kernel*root[None, :]
    result = root @ np.linalg.solve(matrix, root)
    assert abs(result.imag) <= 1e-10 * abs(result.real)
    return float(result.real)


def discrete(M, sectors):
    # The centers of the frequency cells are shifted together by half a cell.
    m = np.arange(-2*M, M)
    diff = m[None, :] - m[:, None]
    matrix = np.eye(len(m), dtype=complex)
    targets = []
    for angle, width, fraction, shift in sectors:
        targets.append(np.exp(-1j*angle*m))
        matrix -= (fraction*width/(np.pi*M) * np.sinc(width*diff/(np.pi*M))
                   * np.exp(1j*(angle+shift/M)*diff))
    assert np.max(np.abs(matrix-matrix.conj().T)) < 1e-13
    b = np.array(targets).T
    sol = np.linalg.solve(matrix, b)
    return np.real(np.sum(b.conj()*sol, axis=0))/M


def checks():
    for length in (2, 3, 4):
        assert abs(continuous(length, 0.) - length) < 1e-12
        print("length", length, "one ray with half-width 1 and full radial gap",
              round(continuous(length, 1.), 8))
    for angle in (np.pi, np.pi/5):
        sectors = ((0., .8, .75, .2), (angle, .6, 1., -.1))
        exact = np.array([continuous(3, *sector[1:]) for sector in sectors])
        print("angular separation", angle, "limit", exact)
        for M in (12, 36, 108):
            value = discrete(M, sectors)
            print("M", M, "two diagonal costs", value)
        assert np.max(np.abs(value-exact)) < 0.001
    print("length 2, full radial gap, ratio to exp(2A)/(2A)")
    for A in (2, 4, 6, 8, 10, 12):
        values = np.array([continuous(2, A, n=n) for n in (56, 88)])
        assert abs(values[0]/values[1] - 1) < 2e-5
        ratio = values[1]*2*A*np.exp(-2*A)
        print(A, round(ratio, 6))
    assert 1.01 < ratio < 1.04


if __name__ == "__main__":
    checks()
