"""Exact checks for countable-nonanalytic-points.md. Only the standard library."""

from fractions import Fraction as Q
from math import comb


def primitive(c):
    return [Q(0)] + [Q(a, i+1) for i, a in enumerate(c)]


def evaluate(c, x):
    return sum(a*x**i for i, a in enumerate(c))


def moment(c, m, lo, hi, L):
    d = primitive([0]*m + list(c))
    return (evaluate(d, hi) - evaluate(d, lo))/L**m


def first_derivative(c, at, value, p):
    # Return field_z with derivative -p*field in the second argument.
    w = [-p*a for a in primitive(c)]
    w[0] += value - evaluate(w, at)
    return w


def verify_moments():
    count = 0
    for s, start, b in [(Q(-2, 3), Q(1, 5), Q(5, 4)),
                        (Q(3, 5), Q(-1, 5), Q(-3, 2))]:
        L, p, value = Q(5), Q(7, 4), Q(-2, 3)
        for degree in range(1, 9):
            # Independent fields meeting at the fixed path endpoint.
            Y = [Q(0)] + [Q((-1)**i, i+2) for i in range(degree)]
            Y[0] -= evaluate(Y, b)
            P = [Q(0)] + [Q(i+2, i+1) for i in range(degree+1)]
            P[0] += evaluate(Y, start)-evaluate(P, start)
            Yz = first_derivative(Y, b, value, p)
            Pz = first_derivative(P, start, evaluate(Yz, start), p)

            def two_paths(Y0, P0, m):
                return moment(Y0, m, start, b, L)-moment(P0, m, start, s, L)

            for left, right, left_z, right_z in [(Y, Y, Yz, Yz), (Y, P, Yz, Pz)]:
                i0 = two_paths(left, right, 0)
                assert evaluate(right_z, s) == value + p*i0
                for m in range(14):
                    direct = two_paths(left_z, right_z, m)
                    expected = value*moment([1], m, s, b, L)
                    expected += p*L/(m+1)*(two_paths(left, right, m+1)
                                           -(s/L)**(m+1)*i0)
                    assert direct == expected
                    count += 1
    return count


def verify_velocities():
    count = 0
    for k in range(1, 24):
        p, gap = Q(k, 5), Q(((-1)**k)*(k+1), k+3)
        R, c, cw = Q(k+3, 8), Q(2*k-1, 9), Q(-1, k+1)
        J1, J2, D1 = Q(2-k, 4), Q(1, k+1), Q(k+1, 2)

        def velocity(beta, r, j):
            return -p*(-beta*r*gap + p*j)

        beta1 = p*J1/(gap*R)
        assert velocity(beta1, R, J1) == 0
        beta2 = -p*p*(J2-c*J1)/(cw*D1)
        assert velocity(beta2, c*R, J2)-c*velocity(beta2, R, J1)-cw*beta2*D1 == 0
        count += 2
    return count


def rms_squared(coeff, radius):
    return sum(a*b*radius**(i+j)/Q(i+j+1) for i, a in enumerate(coeff)
               for j, b in enumerate(coeff) if (i+j) % 2 == 0)


def verify_scales():
    count = 0
    for k in range(15):
        for sign in [-1, 1]:
            poly = [Q(comb(k, j)*sign**(k-j)) for j in range(k+1)]
            for r in [Q(1), Q(1, 2), Q(1, 23), Q(1, 100)]:
                # The translated monomial has nonzero limiting value at zero.
                assert rms_squared(poly, r) >= 1
                scaled = [a*r**i for i, a in enumerate(poly)]
                assert rms_squared(scaled, Q(1)) == rms_squared(poly, r)
                count += 1
        for l in range(k):
            v = [Q(((-1)**i)*(1+i), i+3) for i in range(k+1)]
            half = [a/2**i for i, a in enumerate(v)]

            def ratio_squared(u):
                return sum(a*a for a in u[l+1:])/sum(a*a for a in u[:l+1])

            assert 4*ratio_squared(half) <= ratio_squared(v)
            count += 1
    return count


if __name__ == "__main__":
    print(verify_moments(), "moment identities")
    print(verify_velocities(), "graph velocities")
    print(verify_scales(), "rescaling and coefficient tests")
