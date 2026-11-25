"""Deterministic arithmetic checks for native-nested-pressure-rotation-and-slab.md."""

import cmath
import math


def quadratic(kernel, positions, charges):
    return sum(
        kernel(abs(x - y)) * source * test.conjugate()
        for x, test in zip(positions, charges)
        for y, source in zip(positions, charges)
    )


def check_slab():
    k = 1.0
    smallest_ratio = math.inf
    number = 0
    for h in (0.3, 1.0, 2.8):
        positions = (0.0, 0.2*h, 0.61*h, h)
        t = math.tan(k*h / 2) + 0.3
        for m in (0.3, 1.0, 2.0):
            c0 = (1 + k*k*h**1.5 / (math.pi*math.sqrt(2*m)))**2
            c0 /= 1 - (k*h/math.pi)**2
            c_even = k / (math.cos(k*h/2)**2 * m * (t-math.tan(k*h/2)))
            c_odd = k*h/math.sin(k*h)
            bound = max(1.0, c0 + max(c_even, c_odd))
            for p in (0, 0.3, 0.95, 0.99999, 1.00001, 3):
                beta = math.hypot(p, m)
                def yukawa(u):
                    return math.exp(-beta*u)/(2*beta)

                if p < k:
                    q = math.sqrt(k*k - p*p)
                    def outgoing(u):
                        return 1j*cmath.exp(1j*q*u)/(2*q)

                    even_charge = quadratic(outgoing, (0.0, h), (1, 1))
                    angle = -even_charge.real / even_charge.imag
                    assert abs(angle-math.tan(q*h/2)) < 2e-12
                else:
                    alpha = math.sqrt(p*p - k*k)
                    def outgoing(u):
                        return math.exp(-alpha*u)/(2*alpha)

                for charges in (
                    (1, 0, 0, 1), (1, 0, 0, -1), (1, -2, 1, 0),
                    (1+0.8j, 0.5-2j, -0.13+0.9j, 0.7j),
                ):
                    pressure = quadratic(outgoing, positions, charges)
                    energy = quadratic(yukawa, positions, charges).real
                    ratio = (pressure.real + t*pressure.imag) / energy
                    assert ratio >= 1/bound - 3e-13, (h, m, p, ratio)
                    smallest_ratio = min(smallest_ratio, ratio*bound)
                    number += 1
    return number, smallest_ratio


def outgoing_mode(degree, argument):
    previous = -1j*cmath.exp(1j*argument)/argument
    if degree == 0:
        return previous
    current = -cmath.exp(1j*argument)*(1+1j/argument)/argument
    for order in range(1, degree):
        previous, current = current, (2*order+1)*current/argument - previous
    return current


def check_spheres():
    k = 1.37
    largest_error = 0.0
    number = 0
    for inner, outer in ((1.11, 2.63), (3.17, 3.91), (1.41, 1.41+math.pi/k)):
        for degree in range(7):
            multiplicity = 2*degree + 1
            plane = multiplicity * 1j**degree
            def hankel(radius):
                return outgoing_mode(degree, k*radius)

            def conormal(radius):
                return -1j*plane/(k*radius**2*hankel(radius))

            def far(radius):
                return 1j*multiplicity*hankel(radius).real/(k*hankel(radius))

            def layer(wall, evaluation):
                smaller, larger = sorted((wall, evaluation))
                return 1j*k*wall**2*hankel(smaller).real*hankel(larger)

            def difference(evaluation):
                return (layer(outer, evaluation)*conormal(outer)
                        - layer(inner, evaluation)*conormal(inner))

            weight = 4*math.pi/multiplicity
            delta_far = far(outer)-far(inner)
            data = -4*math.pi*delta_far + 2j*k*weight*delta_far*far(outer).conjugate()
            energy = weight*(
                outer**2*difference(outer)*conormal(outer).conjugate()
                - inner**2*difference(inner)*conormal(inner).conjugate()
            )
            bilinear = weight*(
                outer**2*difference(outer)*conormal(outer)
                - inner**2*difference(inner)*conormal(inner)
            )
            errors = (
                abs(data-energy), abs(difference(inner)),
                abs(data.imag-k*weight*abs(delta_far)**2),
                abs(bilinear+4*math.pi*(-1)**degree*delta_far),
            )
            largest_error = max(largest_error, *errors)
            assert max(errors) < 2e-12, (inner, outer, degree, errors)
            if degree == 0 and abs(k*(outer-inner)-math.pi) < 1e-12:
                assert abs(delta_far) < 1e-14
                assert abs(difference((inner+outer)/2)) > 0.1
            number += 1
    return number, largest_error


if __name__ == "__main__":
    slabs, ratio = check_slab()
    spheres, error = check_spheres()
    print(f"{slabs} slab charges passed, minimum (observed / lower bound) {ratio:.7g}")
    print(f"{spheres} sphere mode checks passed, largest absolute error {error:.3g}")
