"""Finite checks for common-harmonic-arc-at-limiting-pairs.md."""
import math


def check_zero_orders():
    # F1=Re(w), F2=Re((-i*w)^m). On F1=0 the motion V is d/dt,
    # w=i*t. The (m-1)-st derivative is a second independent equation.
    for m in range(2, 13):
        g = math.factorial(m)*(-1j)**m
        assert abs((g*(1j)**m).real) == math.factorial(m)
        row2 = ((g*(1j)**(m-1)).real, (g*(1j)**m).real)
        assert row2[0] == 0 and row2[1] != 0
        # Both first derivatives zero: use the (m-1)-st complex derivative
        # of A(w)=w^m. Its two real columns have determinant (m!)^2.
        col1, col2 = complex(math.factorial(m)), 1j*math.factorial(m)
        assert (col1.conjugate()*col2).imag == math.factorial(m)**2
        # F1=Re(w), F2=Re(w^(2m+1)) share an entire vertical arc.
        assert all(((1j*j/8)**(2*m+1)).real == 0 for j in range(-8, 9))
    print("isolated and nonisolated examples checked through order 12")


def check_characteristic():
    # Goursat solution with edge w^m at x=0 and zero on w=0.
    # N(x,w) = sum_j (-p)^j x^j w^(m+j) m!/(j!(m+j)!).
    p = 0.73
    for m in range(1, 10):
        for x in (0.33-0.1j, -1+0.5j):
            for w in (0.4j, -0.6+0.2j):
                series = [(-p*x)**j*w**(m+j)*math.factorial(m) /
                          (math.factorial(j)*math.factorial(m+j))
                          for j in range(24)]
                Nxy = sum(j*(m+j)*term/(x*w) for j, term in enumerate(series))
                assert abs(Nxy+p*sum(series)) < 1e-13
                # Derivative along the second edge minus the original
                # derivative equals -p times the integral in x.
                inc = sum((m+j)*term/w for j, term in enumerate(series) if j)
                integral = sum(x*term/(j+1) for j, term in enumerate(series))
                assert abs(inc+p*integral) < 1e-13
                assert abs(series[0]-w**m) < 1e-14
    print("two-edge identity and leading order checked")


if __name__ == "__main__":
    check_zero_orders()
    check_characteristic()
