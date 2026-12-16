"""Model checks for atomic-approaches-to-extra-poles.md. Standard library."""
from cmath import sqrt, exp, pi


def inverse(z):
    # Solve z=p+(1+i)sqrt(p) on the large positive branch.
    c = 1+1j
    return ((sqrt(c*c+4*z)-c)/2)**2


def check_log_lift(q):
    # log(T) = q*p and -log(y) = p+(1+i)sqrt(p).
    # The initial lifted angle of y has modulus sqrt(p) along p>0.
    errors = []
    for p in (100., 400., 1600., 6400.):
        z0 = p+(1+1j)*sqrt(p)
        assert abs(inverse(z0)-p) < 1e-9
        err = 0.
        for j in range(-10, 111):
            t = 2*pi*j/100
            z = z0+1j*t
            w = inverse(z)
            assert abs(w+(1+1j)*sqrt(w)-z) < 1e-9
            err = max(err, abs(exp(q*(w-p))-exp(1j*q*t)))
        errors.append(err)
    assert all(a > b for a, b in zip(errors, errors[1:]))


def check_turn(q):
    # Divide exp(T) by the maximum on the turn, with T=R exp(i q theta).
    prev = 10.
    n = 8192
    for r in (100., 400., 1600., 6400.):
        integral = sum(exp(r*(exp(2j*pi*q*(j+0.5)/n).real-1)).real
                       for j in range(n))*2*pi/n
        change = abs(1-exp(r*(exp(2j*pi*q)-1)))
        assert change > 0.999 and integral < 0.56*prev
        prev = integral


if __name__ == "__main__":
    for q in (0.5, 0.43, 1/3, 0.2, 0.1, 0.07):
        check_log_lift(q)
        check_turn(q)
    print("24 lifted sectors with unbounded initial angles and 24 full turns passed")
