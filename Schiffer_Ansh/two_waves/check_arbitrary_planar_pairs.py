"""Finite calculation checks for finite-pairs-for-arbitrary-planar-obstacles.md."""
import math
import cmath


def sectors():
    # The phase of the high-order term can be arbitrary. The open
    # sector is wider than the spacings of its zeros. Check both signs.
    for m in range(1, 15):
        for h in (m+1, m+3, 2*m+1):
            for j in range(2*m):
                left = (math.pi/2+j*math.pi)/m
                angles = [left+math.pi*(r+0.5)/(500*m) for r in range(500)]
                for phase in (0, 0.01, math.pi/2, -0.17, 2*math.pi):
                    vals = [math.cos(h*theta+phase) for theta in angles]
                    assert min(vals) < 0 < max(vals)
    print("both signs inside the least-order sectors checked")


def constraint():
    # Model increments i*(s,s^2) on the real line w=s. At fixed s
    # the variation column is Im(xi)*(s^2/2,s^3/3). A tangential
    # shift subtracts lambda*(1,2*s) and cannot kill both rows.
    for s in (0.02, 0.4, -0.12):
        for azimuth in range(9):
            rot = cmath.exp(2j*math.pi*azimuth/9)
            for xi in (1/rot, 1j/rot, (1+1j)/rot):
                g = (xi*rot).imag
                a, b = g*s*s/2, g*s**3/3
                assert abs(2*s*a-b-2*g*s**3/3) < 1e-14
                assert (abs(2*s*a-b) < 1e-14) == (abs(g) < 1e-14)
    print("transverse constraint and tangent direction checked")


def stream():
    # Model S=z*conj(z)+W(z), W(z)=z^n. Check the exact differential
    # converting the rotated physical gradient to dS plus bounded forms.
    for n in (1, 2, 8, 31):
        for z in (0.7+0.1j, -0.85j, 0.1-0.96j):
            for dz in (1, 1j, -0.7-0.23j):
                py = z
                C = 2*z.conjugate()
                dw = n*z**(n-1)*dz
                ds = z.conjugate()*dz+py*dz.conjugate()+dw
                val = (ds-py*dz.conjugate()+py.conjugate()*dz).imag
                assert abs(val-(C*dz+dw).imag) < 1e-13
    print("rotated differential checked")


if __name__ == "__main__":
    sectors()
    constraint()
    stream()
