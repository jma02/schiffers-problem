"""Floating-point convergence check of the exact equatorial ring estimates."""
from math import comb, cos, pi, sin, sqrt


def first_dipole_root():
    lo, hi = pi, 1.5*pi
    for _ in range(60):
        x = (lo+hi)/2
        if sin(x)-x*cos(x) > 0:
            lo = x
        else:
            hi = x
    return (lo+hi)/2


def ring_diagnostic(m, z):
    # The common multiplier 1/(k h_m) cancels from the peak/energy ratio.
    stop = m+20
    ys = [-cos(z)/z, -cos(z)/z**2-sin(z)/z]
    for l in range(1, stop):
        ys.append((2*l+1)*ys[-1]/z-ys[-2])

    def regular(l):
        leading = 1.0
        for j in range(l):
            leading *= z/(2*j+3)
        term = total = 1.0
        for j in range(1, 24):
            term *= -z*z/(2*j*(2*l+2*j+1))
            total += term
        return leading*total

    harmonic_peak = []
    weighted_energy = []
    hm = complex(regular(m), ys[m])
    for l in range(m, stop+1, 2):
        eq = 0.0
        for pole_order in range(-l, l+1):
            if (pole_order-m) % (2*m):
                continue
            eq += (comb(l+pole_order, (l+pole_order)//2)
                   * comb(l-pole_order, (l-pole_order)//2) / (4**l))
        eq *= (2*l+1)/(4*pi)
        radial = (-1j)**(l-m)*hm/complex(regular(l), ys[l])
        harmonic_peak.append(radial*eq)
        weighted_energy.append(abs(radial)**2*eq)
    measured = abs(sum(harmonic_peak))/sqrt(sum(weighted_energy))
    leading = sqrt(harmonic_peak[0].real)
    return measured, leading


if __name__ == "__main__":
    root = first_dipole_root()
    print("m    ring ratio     leading degree    ratio/leading")
    previous_error = 1.0
    for m in [8, 16, 32, 64, 128]:
        actual, reference = ring_diagnostic(m, root)
        print(f"{m:3}  {actual:12.8f}  {reference:14.8f}  {actual/reference:14.8f}")
        error = abs(actual/reference-1)
        assert error < previous_error
        previous_error = error
    assert previous_error < 0.001
