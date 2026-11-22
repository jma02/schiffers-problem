"""Check the normalization of a Gaussian single-column test for a 3D unit ball."""

from math import ceil, cos, exp, sin


def sphere_response(k, a=4, intervals=1200):
    """Use partial waves and Simpson quadrature for the axial Gaussian test."""
    b = k * a
    cutoff = ceil(k + 8 * k**(1/3) + 8)
    js = [sin(k)/k, sin(k)/k**2 - cos(k)/k]
    ys = [-cos(k)/k, -cos(k)/k**2 - sin(k)/k]
    for ell in range(1, cutoff):
        multiplier = (2*ell + 1)/k
        js.append(multiplier*js[-1] - js[-2])
        ys.append(multiplier*ys[-1] - ys[-2])
    coeff = [(2*ell + 1)*j/complex(j, y)
             for ell, (j, y) in enumerate(zip(js, ys))]

    end = min(38, 2*b)
    step = end / intervals
    total = 0j
    for i in range(intervals + 1):
        v = i * step
        mu = 1 - v/b
        previous, current = 1., mu
        value = coeff[0] + current*coeff[1]
        for ell in range(1, cutoff):
            following = ((2*ell+1)*mu*current - ell*previous)/(ell+1)
            value += coeff[ell+1]*following
            previous, current = current, following
        weight = 1 if i in (0, intervals) else (4 if i % 2 else 2)
        total += weight*exp(-v)*value
    return total*step/(3*b)


if __name__ == "__main__":
    for frequency in (10, 25, 50, 100, 200):
        intervals = max(1200, 24*frequency)
        first = sphere_response(frequency, intervals=intervals)
        refined = sphere_response(frequency, intervals=2*intervals)
        assert abs(first-refined) < 1e-4
        print(f"k={frequency:3}, k*J/(-8i*pi^2)={refined.real:.7f}{refined.imag:+.7f}i")
