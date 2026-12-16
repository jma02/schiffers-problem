"""Exact checks for poles-at-the-ends-of-reflection-chains.md."""
from fractions import Fraction as F


def check_lines():
    a = F(1, 2)
    z = F(10)
    poles = {z, 1/z, a*a*z}
    h = {2*j: a**(2*j)*z for j in range(-6, 7)}
    v = {2*j+1: a**(-2*j)/z for j in range(-6, 7)}
    line = {**h, **v}
    marks = [i for i in sorted(line) if line[i] in poles]
    assert marks == [0, 1, 2]
    for i, label in h.items():
        assert label*v[i+1] == 1
        if i-1 in v:
            assert label*v[i-1] == a*a
    # Monotonicity excludes all further marks.
    assert h[-12] > max(poles) and h[12] < min(poles)
    assert v[-11] < min(poles) and v[13] > max(poles)
    assert {line[marks[0]], line[marks[-1]]} == {p for p in poles if p > 1}
    # The two copies cannot lie on the same line, since 10 isn't a power of 2.
    assert 2**3 < z < 2**4
    print("Marked positions", [(i, str(line[i])) for i in marks])


def check_bounds():
    pairs = [(F(10), F(899, 100)), (F(1, 10), F(39, 100)), (F(5, 2), F(149, 100))]
    assert F(100) / F(1101, 100)**2 > F(4, 5)

    def cost(d):
        return F(d, 10**(d+2)) * sum(r**d / s**(d+1) for r, s in pairs)

    assert max(r/s for r, s in pairs) < 2
    assert F(3, 2)*F(2, 10) < 1
    assert cost(2) < F(1, 1000)
    for d in range(2, 101, 2):
        assert cost(d+1) < cost(d)
        eps = F(1, 10**(d+2))
        # Substituting t=r exp(sign*w) gives leading denominator sign*r*w.
        coeffs = [eps*(r/(sign*r))**d for (r, _), sign in zip(pairs, [1, -1, 1])]
        assert coeffs[0]*coeffs[1] == coeffs[1]*coeffs[2] == eps**2
        assert 3*eps != -10
    print("Collar perturbation bound at D=2", float(cost(2)))


def check_inversion():
    # A symmetric rational function may keep two progressions in each fiber.
    c = F(1, 100)

    def symmetric(t):
        return t+c/t

    def asymmetric(t):
        return t+2*c/t

    for j in range(1, 70):
        u = 4**j * F(3)
        v = c/u
        assert u != v and symmetric(u) == symmetric(v)
        assert asymmetric(u) != asymmetric(v)


if __name__ == "__main__":
    check_lines()
    check_bounds()
    check_inversion()
    print("Reflection, coefficient, collar and inversion checks passed.")
