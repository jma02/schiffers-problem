"""Numerical and exact checks for rational-exteriors-with-multiple-poles.md."""
import cmath
import math
from fractions import Fraction

pi = math.pi


def chart_checks():
    # In an extra pole chart B(p+e^-V0)=e^(m V0)(1+.2e^-V0-.3e^(-2 V0)).
    for m in (1, 2, 3, 7, 12, 63):
        for turn in range(-4, 5):
            V0 = 4.25+1j*(.52+turn*2*pi/m)
            V = m*V0
            q = cmath.exp(-V0)
            factor = 1+.2*q-.3*q*q
            error = cmath.log(factor)
            derivative = (-.2*q+.6*q*q)/(m*factor)
            assert abs(error)+abs(derivative) < math.exp(-V.real/m)
            v = V+error
            assert abs(cmath.exp(v)*q**m-factor) < 2.e-12
            if m > 1:
                assert abs(q-cmath.exp(-V0-2j*pi/m)) > 1.e-5
            for index in range(-6, 7):
                L = math.log(1.37)+1j*pi
                h = 30+1j*pi*index
                z = 2*(h-math.log(2))-L-v
                x = (v-z+L)/2
                assert abs(z-(h-x-math.log(2))) < 1.e-12
                assert abs(v-(h+x-math.log(2)-L)) < 1.e-12
                assert abs(z.imag+(x-1j*pi*index).imag) < 1.e-12
                assert abs(v.imag-(x+1j*pi*index-L).imag) < 1.e-12


def margins():
    for m in range(1, 90):
        for j in range(1, 40):
            c = Fraction(j, 40)
            a = (1+2*c)/3
            b = (2+c)/3
            eta = min(1-a, Fraction(1, m))/2
            kappa = min(eta, 1-b)/2
            assert 0 < c < a < b < 1
            assert 0 < kappa < min(1-b, eta)
            assert eta < min(1-a, (1+c/2)/m)


def examples():
    poles = [(.5, 2, .01), (.2j, 3, .018), (-.31, 5, .002)]
    bound = sum(m*abs(c)/(1-abs(p))**(m+1) for p, m, c in poles)
    assert bound < 1
    def polar(z):
        return sum(c/(z-p)**m for p, m, c in poles)
    points = [r*cmath.exp(2j*pi*k/37) for r in [1, 1.4, 2.3] for k in range(37)]
    for i, z in enumerate(points):
        for w in points[i+1:]:
            assert abs((polar(z)-polar(w))/(z-w)) < bound
        assert abs(sum(-m*c/(z-p)**(m+1) for p, m, c in poles)) < bound
    return bound


if __name__ == "__main__":
    chart_checks()
    margins()
    print("Logarithm, turn and contraction checks passed.")
    print("Example divided difference bound:", examples())
