"""Elementary checks for mixtures-at-arbitrary-cavity-volume.md."""
from math import atan, pi
from cmath import exp


def clip_algebra():
    a, b = 3+2j, 2-3j
    for p in (1j, 2, 3+4j):
        for q in (-1j, 1, 0.005+0.001j):
            ui, uj = a+p*b, a+q*b
            assert abs((1-q/p)*a+(q/p)*ui-uj) < 1e-12
            level = -q/(p-q)
            assert abs((1-q/p)*level+q/p) < 1e-12


def half_disk():
    # Harmonic measure of the semicircle at i*t via odd reflection.
    for t in [1/4, 1/12, 1/60]:
        terms = sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(60))
        assert abs(terms-atan(t)) < 1e-15
        assert 4*terms/pi < 2*t


def angles():
    # Simple angular roots including the two tangent directions.
    for order in range(1, 80):
        for j in range(order+1):
            angle = j*pi/order
            value = exp(1j*order*angle)
            assert abs(value.imag) < 1e-12
            assert abs(order*value.real) > order/2


if __name__ == "__main__":
    clip_algebra()
    half_disk()
    angles()
    print("Clipping algebra, half-disk comparison and angular roots passed.")
