"""Exact angular current and defect on a local Neumann collar control."""

from fractions import Fraction as Q


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def control():
    angles = [(Q(1), Q(0)), (Q(-1), Q(0)), (Q(0), Q(1)),
              (Q(5, 13), Q(12, 13)), (Q(3, 5), Q(-4, 5))]
    wall = [(Q(1), Q(0)), (Q(0), Q(1)), (Q(3, 5), Q(4, 5)),
            (Q(-5, 13), Q(12, 13))]
    exceptions = []
    for a, b in angles:
        assert a * a + b * b == 1
        samples = []
        for c, s in wall:
            assert c * c + s * s == 1
            cos2, sin2 = 2 * c * c - 1, 2 * c * s
            f = (c, a * s + b * sin2)
            ft = (-s, a * c + 2 * b * cos2)
            ftt = (-c, -a * s - 4 * b * sin2)
            current = det(f, ft)
            defect = current - det(ft, ftt)
            assert current == a + 2 * b * c**3
            assert defect == -6 * b * c * s**2
            samples.append(defect)
        if not any(samples):
            exceptions.append((a, b))
    assert exceptions == [(Q(1), Q(0)), (Q(-1), Q(0))]
    print("mixed first- and second-harmonic collar: exactly two exceptional angles")
    print("angular current m = 1 and angular derivative supremum = sqrt(5)")


if __name__ == "__main__":
    control()
