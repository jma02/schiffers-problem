"""Checks for the inward continuation estimates. Standard library only."""
from math import exp, sqrt, sin, cos, sinh, isclose


def phase():
    count = 0
    for angle in (0., .4, -.8, 1.12):
        p, c = sin(angle), cos(angle)
        for kappa in (.4, 1.8):
            for t in (0., 1e-5, .01, .15):
                for y, z in ((.2, 0), (-.1, .13), (.02, -.014)):
                    h = kappa*y*y/2
                    R = sqrt((t*p-y)**2+(t*c+h)**2+z*z)
                    dY = p*y+c*h
                    q = dY+R-t
                    F = y*y+h*h+z*z-dY**2+2*q*dY+4*t*c*h-q*(q+2*t)
                    assert abs(F) < 2e-15 and q > 0
                    assert isclose(2*(q+t-dY), 2*R, rel_tol=1e-12)
                    count += 1
            for t in (0., .01, .2):
                ratio = c/sqrt(c*c+2*t*kappa*c)
                assert abs(ratio-1/sqrt(1+2*t*kappa/c)) < 1e-14
                assert ratio < 1 or t == 0
    print("Lifted phase and density checks:", count)


def green():
    # Unit interval, operator -d^2/dt^2+h^2. Test the weighted kernel
    # and the derivative at the right end with growing weight exp(h*t/2).
    count = 0
    for h in (.01, 1., 3., 15., 120.):
        for i in range(31):
            x = i/30
            for j in range(31):
                y = j/30
                G = sinh(h*min(x, y))*sinh(h*(1-max(x, y)))/(h*sinh(h))
                assert G*exp(h*(x-y)/2) <= exp(-h*abs(x-y)/2)/(2*h)*(1+1e-12)
                deriv = sinh(h*y)/sinh(h)
                assert deriv*exp(h*(1-y)/2) <= 2*exp(-h*(1-y)/2)
                count += 1
    print("Weighted Green kernel tests:", count)


def scales():
    for x in (.01, .1, 1., 3., 8., 17.):
        assert abs(sin(x)) <= x
        assert 1+x <= 2*exp(x)
        assert sinh(x) <= x*exp(x)
    for logk in (24, 36, 54, 80):
        k = exp(logk)
        for B in (.25, 1., 4.):
            t = B*(logk/k)**(2/3)
            D = 4096
            g = k*sqrt(D*t)
            assert isclose(g*t/logk, sqrt(D)*B**1.5, rel_tol=1e-12)
            gap = .75*g*g/(sqrt(k*k+g*g)+sqrt(k*k+g*g/4))
            assert gap > .25*D*k*t
            assert k*t/g <= k**(-.25)
            M = 64
            H = k*sqrt(M*t)
            assert isclose(k*k*t/H**2, 1/M, rel_tol=1e-12)
    print("Transition scales: 12 parameter sets passed")


if __name__ == "__main__":
    phase()
    green()
    scales()
