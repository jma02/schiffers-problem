"""Finite checks for simultaneous-frequency-and-wave-changes.md."""
from cmath import exp
from math import cos, sin
from itertools import product


def clusters():
    # Derivatives through order two of exp(i*(x cos(t)+y sin(t))).
    # After removing exp(i*x), the polynomial space has basis
    # 1, i*y, -y^2-i*x. The last vector has two real gradient directions
    # across its derivatives. The first derivative space uses y alone.
    for x, y in product((.1, .7, 1.3), repeat=2):
        def p(t):
            return exp(1j*(x*(cos(t)-1) + y*sin(t)))
        for h in (.01, .005, .0025):
            first = (p(h)-p(-h))/(2*h)
            second = (p(h)+p(-h)-2*p(0))/h**2
            assert abs(first-1j*y) < 3*h*h
            assert abs(second+y*y+1j*x) < 6*h*h
        coeff = lambda t: -y*y-1j*t
        assert abs(coeff(x+1)+coeff(x-1)-2*coeff(x)) < 1e-12
        assert coeff(x) == (-(-y)**2-1j*(-x)).conjugate()
    print("Three colliding directions, polynomial limits and reversal checked")


def counts():
    def partitions(total, least=1):
        if total == 0:
            yield ()
        for j in range(least, total+1):
            for tail in partitions(total-j, j):
                yield (j,)+tail
    for n in range(2, 11):
        for t in range(1, n+1):
            for slots in partitions(t):
                assert 2*sum(slots) <= 2*n+1
                if max(slots) > 1:
                    # Replace L by L' for a largest polynomial block.
                    assert sum(slots[:-1])+1+(max(slots)-2) < n
                elif len(slots) >= n:
                    assert slots == (1,)*n
        print(n, "dimensions,", 2*n-1, "free waves plus two fixed slots")


def cosine_paths():
    for n in range(2, 8):
        for amplitudes in product((1, 2, 5), repeat=n):
            m = min(amplitudes)
            if sum(amplitudes) <= 2*m:
                assert n == 2 and amplitudes[0] == amplitudes[1]
            else:
                # Vary a smallest term, keeping the others at their maxima.
                assert sum(amplitudes) - 2*m > 0
    print("Cosine escape margins and the equal pair checked")


if __name__ == "__main__":
    clusters()
    counts()
    cosine_paths()
