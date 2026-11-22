"""One-wave defect at a translated Dirichlet sphere. NumPy and the standard library."""
import argparse
import math
import numpy as np


def spherical_pair(order, x):
    term = 1.0
    for ell in range(order):
        term *= x / (2 * ell + 3)
    regular = term
    for q in range(1, 100):
        term *= -x * x / (2 * q * (2 * order + 2 * q + 1))
        regular += term
        if abs(term) < 1e-20 * abs(regular):
            break
    past = -math.cos(x) / x
    if order == 0:
        return regular, past
    current = past / x - math.sin(x) / x
    for ell in range(1, order):
        past, current = current, (2 * ell + 1) * current / x - past
    return regular, current


class Probe:
    def __init__(self, order=14, quadrature=64):
        self.order = order
        z, weights = np.polynomial.legendre.leggauss(quadrature)
        self.z = z
        self.horizontal = np.sqrt(1 - z*z)
        self.rows = []
        self.indices = []
        self.legendre = np.polynomial.legendre.legvander(z, order)
        diagonal = np.ones_like(z)
        for m in range(order + 1):
            if m:
                diagonal *= -(2*m-1)*self.horizontal
            past = np.zeros_like(z)
            current = diagonal.copy()
            for ell in range(m, order + 1):
                norm = math.sqrt((2*ell+1)*(1+(m != 0))*math.factorial(ell-m)/math.factorial(ell+m))
                self.rows.append(weights * current * norm / 2)
                self.indices.append((ell, m))
                past, current = current, ((2*ell+1)*z*current-(ell+m)*past)/(ell+1-m)
        self.rows = np.array(self.rows)
        self.ell, self.m = np.array(self.indices).T

    def far(self, a):
        partial = []
        for ell in range(self.order+1):
            j, y = spherical_pair(ell, a)
            partial.append(1j * (2*ell+1) * j / complex(j, y))
        return self.legendre @ partial

    def shift(self, transverse, axial):
        x = transverse*self.horizontal
        bessel = []
        for m in range(self.order + 1):
            term = (x/2)**m / math.factorial(m)
            total = term.copy()
            for q in range(1, 30):
                term *= -x*x/(4*q*(m+q))
                total += term
            bessel.append((-1j)**m * total)
        return self.rows * np.array(bessel)[self.m] * np.exp(1j * axial * (1 - self.z))

    def matrix(self, a, transverse, axial, radius):
        far = self.shift(transverse, axial) @ self.far(a)
        return self.from_far(far, radius)

    def from_far(self, far, radius):
        ell, m = self.ell, self.m
        outgoing = (1j)**(ell+1) * far
        incident = (1j)**ell * np.sqrt(2*ell+1) * (m == 0)
        all_j, all_y = np.array([spherical_pair(l, radius)
                                 for l in range(self.order+1)]).T
        j, y = all_j[ell], all_y[ell]
        trace = incident*j + outgoing*(j+1j*y)
        difference = (1j/j)*outgoing
        return np.array([trace.real, trace.imag]) @ np.array([difference.real, difference.imag]).T


def main():
    parser = argparse.ArgumentParser()
    for key, default in [('a', 2.), ('transverse', 1.), ('axial', 0.), ('radius', 5.)]:
        parser.add_argument('--'+key, type=float, default=default)
    parser.add_argument('--scan', action='store_true')
    p = parser.parse_args()
    if not p.scan:
        for order in [10, 14, 17]:
            calc = Probe(order, 100)
            matrix = calc.matrix(p.a, p.transverse, p.axial, p.radius)
            print(order, matrix.tolist(), np.linalg.eigvalsh(matrix).tolist())
        return
    calc = Probe(13, 42)
    radii = [4.51, 4.6, 4.8, 5., 5.25, 5.5, 5.7]
    best = {r: (float('inf'), None) for r in radii}
    sites = {a: calc.far(a) for a in np.arange(.25, 4.51, .25)}
    for transverse in np.arange(.25, 4.26, .25):
        for axial in np.arange(0, 2.26, .5):
            shift = calc.shift(transverse, axial)
            for a, value in sites.items():
                far = np.einsum('ij,j->i', shift, value)
                for r in radii:
                    if a+math.hypot(transverse,axial) >= r:
                        continue
                    mat = calc.from_far(far, r)
                    largest = np.linalg.eigvalsh(mat)[1]
                    if largest < best[r][0]:
                        best[r] = (largest, (a,transverse,axial,mat.tolist()))
    for r, value in best.items():
        print(r, value)


if __name__ == '__main__':
    main()
