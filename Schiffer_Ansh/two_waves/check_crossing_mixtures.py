"""Deterministic algebra checks for mixtures-with-crossing-walls.md."""
from cmath import exp
from itertools import product
from math import pi, sqrt


def test_phase():
    tau = exp(0.37j)
    tests = 0
    for i, theta, phase in product(range(-4, 5), range(-8, 9), range(11)):
        t = tau * exp(1j * i * pi/48) / 2
        u = (1 + phase/20)*exp(1j*phase*0.7)
        c = exp(1j*theta*pi/48)*u
        assert (c.conjugate()*tau*u/t).real > 0
        for j in range(4, 9):
            s = tau*exp(1j*2**(-j))/2**j
            a = -s*u/(t-s)
            b = (u-a)/t
            assert abs(a+s*b) < 1e-14
            assert (c.conjugate()*a).real < 0
            tests += 1
    for x, y in product(range(-12, 13), repeat=2):
        val = complex(x, y)
        inside = all((val*exp(sign*1j*pi/6)).real >= -1.e-13
                     for sign in (-1, 1))
        assert inside == (abs(y) <= sqrt(3)*x)
    print("wall signs", tests, "sector tests", 25**2)


def test_form():
    # J is Hermitian, linear in its first argument, on pairs of complex numbers.
    def form(u, v):
        return u[0]*v[0].conjugate() - u[1]*v[1].conjugate()

    u = (1, 1)
    for m, j in product(range(1, 16), range(1, 13)):
        t = (1+0.2j)/m
        x = (1, exp(1j*j/7))
        v = tuple((a-b)/t for a, b in zip(x, u))
        assert abs(form(x, x)) < 1.e-14
        assert abs(abs(t)**2*form(v, v) + 2*form(u, x).real) < 1.e-13
        assert abs(form(u, v)*t.conjugate() - form(u, x)) < 1.e-13
    for k in range(1, 17):
        z = complex(k, 1-k)
        for x, y in [(z, 0), (0, z), (z, z), (0, 0)]:
            result = x*max(1-2*abs(y)/abs(x), 0) if x else 0
            assert result == (x if y == 0 else 0)
    print("Hermitian form", 15*12, "extractions", 16*4)


def test_rays():
    normals = list(product(range(-1, 2), repeat=3))
    normals.remove((0, 0, 0))

    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))

    def cross(u, v):
        return tuple(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))

    for a, b, c in product(normals, repeat=3):
        v = cross(a, b)
        if not any(v):
            v = next(cross(a, z) for z in normals if any(cross(a, z)))
        if dot(v, c) < 0:
            v = tuple(-q for q in v)
        assert any(v) and dot(v, a) == dot(v, b) == 0 and dot(v, c) >= 0
    print("triples of normals", len(normals)**3)


if __name__ == "__main__":
    test_phase()
    test_form()
    test_rays()
