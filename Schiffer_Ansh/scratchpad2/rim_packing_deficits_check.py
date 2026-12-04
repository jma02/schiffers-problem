"""Exact angular inequality for disks with unequal radii in a disk of radius 1.001."""

from fractions import Fraction


def check():
    # Physical lengths use the common denominator 100000*2500, deficits use
    # 1/2500, and trial angles use 1/(1000*2500).
    steps = 2500
    stop = 500
    outer = 100100 * steps
    outer_center_min = 33055 * 2000
    angle_den = 1000 * steps
    cos_den = 720 * angle_den**6
    cos_lower = []
    for i in range(2 * stop):
        num = 1029 * steps - 1210 * i
        assert 0 < num < 2 * angle_den
        cos_lower.append(cos_den - 360 * num**2 * angle_den**4
                         + 30 * num**4 * angle_den**2 - num**6)
    for i in range(stop):
        u = 33055 * (steps-i-1)
        for j in range(i, stop):
            v = 33055 * (steps-j-1)
            c = cos_lower[i+j]
            # Convexity in each radial coordinate places its maximum at a corner.
            for x in (outer_center_min, outer-u):
                for y in (outer_center_min, outer-v):
                    assert ((u+v)**2 - x*x - y*y)*cos_den + 2*x*y*c > 0
    a = Fraction(33055, 100000)
    assert a*Fraction('7.275') < Fraction('2.4048')
    assert (8*Fraction('1.029')-2*Fraction(22, 7))/(2*Fraction('1.21')) > Fraction('.8')
    gain = a*a*Fraction('.008')/250
    assert gain > Fraction(349, 10**8)
    print(f"Passed {stop*(stop+1)//2} deficit pairs and four corners each.")
    print(f"Area gain divided by pi exceeds {float(gain):.11g}, hence 3.49e-6.")


if __name__ == '__main__':
    check()
