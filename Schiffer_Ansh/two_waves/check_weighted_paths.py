"""Deterministic finite checks for the weighted path estimate. Python 3."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, fsum, expm1


def norm2(x, y):
    return x*x + y*y


def square():
    # y' = a + i b, velocity = (u,w), prescribed direction = (s,t).
    tests = 0
    for a, b, u, w, s, t in product([Q(-2, 3), Q(0), Q(5, 4)], repeat=6):
        g2 = 1 + norm2(a, b)
        dx, dy = (a*s + b*t)/g2, (a*t - b*s)/g2
        lhs = (norm2(a*u - b*w - s, b*u + a*w - t) + norm2(u, w))/4
        rhs = g2*norm2(u - dx, w - dy)/4 + norm2(s, t)/(4*g2)
        assert lhs == rhs
        tests += 1
    print("Completed square, including critical points", tests)


def profile():
    # eta(u)=(1+u/2)^(-2) gives H=4/(D+2), lambda=4/(H-q)-D-2.
    for D in [1, 10, 100, 1000]:
        H = Q(4, D+2)
        for n in range(101):
            lam = Q(n*n, 7)
            q = H - 4/(D+lam+2)
            assert 0 <= q < H and 4/(H-q) - D - 2 == lam
            r = 4/(D+lam+2)**2
            dr = -8/(D+lam+2)**3
            assert r*4/(H-q)**2 == 1
            # (G'(q))^2 divided by Phi(q)/r.
            assert (dr/r - 1)**2/4 <= 1
    print("Profile inversion, derivative and cutoff", 404)


def hardy():
    # G(h)=h^a (1-h^b) on (0,1), zero beyond, integrable at zero.
    # Integrate G^2/h^2, |G'|^2 and 2GG'/h exactly.
    largest = 0
    for d in [1, 2, 5, 10, 20, 100, 1000, 10000]:
        for b in range(1, 17):
            a = Q(1, 2) + Q(1, d)
            terms = [(a, 1), (a+b, -1)]
            lhs = rhs = cross = 0
            for (i, ci), (j, cj) in product(terms, repeat=2):
                term = ci*cj/(i+j-1)
                lhs += term
                rhs += i*j*term
                cross += 2*j*term
            assert lhs == cross and 0 < lhs <= 4*rhs
            largest = max(largest, lhs/rhs)
    print("Hardy integral ratio, maximum in test family", float(largest))


def example():
    def coef(m):
        return 1/(m*log(m)**2)

    for N in [16, 32, 64, 128, 256, 512, 1024, 2048]:
        # At h=2^(-N) the derivative summands decay doubly exponentially
        # in the offset m-N. Only the partial sum is tested here.
        derivative = fsum(coef(m)*2.0**(m-N)*exp(-2.0**(m-N))
                          for m in range(2, N+11))
        assert 0 < derivative < 4*coef(N)
        # Truncate the radial decrease to [N, N^2]. Use a lower sum
        # by integration past N+10 to keep the calculation short.
        partial = fsum(-expm1(-2.0**(m-N))*coef(m)
                       for m in range(N, N+11))
        lower = partial + (1-exp(-1))*(1/log(N+11) - 1/log(N*N+1))
        assert lower > (1-exp(-1))/(2*log(N))
        print("N, scaled derivative, scaled lower bound on decrease",
              N, round(derivative/coef(N), 6), round(lower*log(N), 6))


if __name__ == "__main__":
    square()
    profile()
    hardy()
    example()
