"""Check the grid, annulus, and cut-circle constants. Uses the standard library."""
from math import pi, sin, cos, prod, isclose
from fractions import Fraction
for n in (2, 3, 5, 9):
    for band in (.15, 1, 8.3, 600):
        t = .9*pi*n**.5/band
        assert n*pi*pi/t**2 > band**2
    # The unit cube tiled up to a small shrink in every cell.
    for gridsize in [10, 21, 129]:
        gap=Fraction(1,gridsize)
        remaining=(1-gap)**n
        assert 0 < 1-remaining <= n*gap
        assert prod([gridsize]*n)*((1-gap)/gridsize)**n==remaining
for s in (.02,1,19):
    # Dirichlet ground state on the circle unrolled at its zero.
    samples=[(j+.5)*2*pi/1000 for j in range(1000)]
    mass=sum(sin(theta/2)**2 for theta in samples)
    energy=sum((cos(theta/2)/(2*s))**2 for theta in samples)
    assert isclose(mass/energy,4*s*s,rel_tol=1e-12)
    area=pi*(s*s-(s/2)**2)
    assert isclose(4*s*s/area,16/(3*pi))
print("Grid eigenvalue, filled volume, circle constant and mean estimates passed.")
