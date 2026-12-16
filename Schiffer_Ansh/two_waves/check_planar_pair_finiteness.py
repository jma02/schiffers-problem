"""Finite checks for finitely-many-prescribed-pairs-in-the-plane.md."""
import cmath
from math import factorial, pi


def check_variation():
    # Initial history P = exp(a*x-p*y/a), zero free anchor.
    # N-P has first-coordinate edge t**m and horizontal edge zero.
    p, a = .83, .57-.23j
    for m in (1, 2, 4, 7):
        def terms(z, t):
            return [(-p*z)**n*t**(m+n)*factorial(m) /
                    (factorial(n)*factorial(m+n)) for n in range(24)]

        def initial(z):
            return cmath.exp(a*z-p*z.conjugate()/a)

        def field(z, t):
            return (initial(z)+sum(terms(z, t))).real

        for z in (.61+.3j, -.43-.15j):
            c = a*initial(z)+(-p*initial(z)/a).conjugate()
            for t in (.22+.65j, -.57j):
                integral = sum(t*b/(m+n+1) for n, b in enumerate(terms(z, t)))
                for xi in (1, 1j, .41-.83j):
                    h = 2.e-5
                    num = (field(z+h*xi, t)-field(z-h*xi, t))/(2*h)
                    assert abs(num-((c-p*integral)*xi).real) < 2.e-9
    print("physical and holomorphic variations agree")


def check_flux():
    # Slit y=0, u=abs(y), cut [-b,b]+i*h in the upper half square.
    # Integrate grad(theta).grad(u) in x first, then integrate in y.
    # The measure term contains the jump at y=0 and both outer edges.
    for b, h in ((.43, .31), (.62, .13), (.2, .62)):
        def theta(x, y):
            return cmath.phase(complex(x+b, y-h)/complex(x-b, y-h))

        def inner(y):
            return (1 if y > 0 else -1)*cmath.log(
                complex(1+b, y-h)/complex(1-b, y-h)).real*2

        def measure(x):
            return 2*theta(x, 0)-theta(x, 1)-theta(x, -1)

        def quad(f, x, y, n=12000):
            step = (y-x)/n
            return step*sum(f(x+step*(j+.5)) for j in range(n))

        lhs = quad(measure, -1, 1)+quad(inner, -1, 0)+quad(inner, 0, 1)
        assert abs(lhs/(2*pi)-2*b) < 1.e-7
        assert abs(quad(measure, -1, 1)-lhs) > 1.e-3
    print("angle cut and signed measure reproduce flux for three slit tests")


def check_determinant():
    # grad(v) = i*grad(u)+e with |e| <= |grad(u)|/4+1.
    for power in range(-8, 10):
        for j in range(19):
            u = 2.**power*cmath.exp(2j*pi*j/19)
            for m in range(23):
                v = 1j*u+(abs(u)/4+1)*cmath.exp(2j*pi*m/23)
                assert abs(u)**2+abs(v)**2 <= 8*(u.conjugate()*v).imag+16
    print("determinant estimate checked on 7866 gradient pairs")


def check_critical_arc():
    # Imaginary data i*s**m on the free arc t(s)=s+i*b*s**2.
    # Project the integrated variation in the two coordinate directions
    # against the tangent of the first two rows. Curvature removes the kernel.
    for m in (1, 2, 4, 8):
        for b in (0., .37):
            rows = []
            for s in (.4, .7):
                def projected(xi):
                    def change(n):
                        return (xi.imag*s**(n+1)/(n+1)
                                + 2*b*xi.real*s**(n+2)/(n+2))
                    return change(m+1)-(m+1)*s*change(m)/m

                rows.append((projected(1), projected(1j)))
            (r, t), (x, y) = rows
            assert t*y > 0
            if b:
                assert abs(r*y-t*x) > 1.e-13
            else:
                assert r == x == 0
    print("straight and curved branches, including critical centers, distinguished")


if __name__ == "__main__":
    check_variation()
    check_flux()
    check_determinant()
    check_critical_arc()
