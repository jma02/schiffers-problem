"""Finite exact identities from disk-arrays-with-nowhere-analytic-components.md.

No PDE or convergence assertion is deduced from these computations.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def convolution():
    # J_u(s,h) = sum_{j>=1} (-ph)^j s^(j-1)/(j! (j-1)!).
    # Convolving each term against s^k gives below the degree k+j coefficient.
    for c in (Q(1, 6), Q(-5, 2), Q(7)):
        for k in range(7):
            for n in range(18):
                terms = [c**j * (-c)**(n-j)*factorial(k)
                         / (factorial(j)*factorial(n-j)*factorial(k+n))
                         for j in range(n+1)]
                assert sum(terms) == (n == 0)
                if n:
                    # Laplace integral of the order n kernel term.
                    mu = Q(4, 3)
                    lhs = c**n / (factorial(n)*factorial(n-1))
                    lhs *= factorial(n-1)/mu**n
                    assert lhs == (c/mu)**n / factorial(n)
    print("Convolution inverse and exponential multiplier coefficients passed")


def reduce_word(word):
    out = []
    for i in word:
        if out and i == out[-1]:
            out.pop()
        else:
            out.append(i)
    return out


def transfer(word):
    # Ordered pairs of endpoint coordinates determine the two L operators.
    # Check exact reduction in the free group (no numerical matrix rounding).
    coords = [tuple(reduce_word(word[j:])) for j in range(len(word)+1)]
    ops = []
    for left, right in zip(coords, coords[1:]):
        for key, sign in (((left, right), -1), ((right, left), 1)):
            if ops and ops[-1] == (key, -sign):
                ops.pop()
            else:
                ops.append((key, sign))
    return (-1)**len(word), ops


def cancellation():
    count = 0
    for n in range(10):
        for word in product(range(3), repeat=n):
            reduced = reduce_word(word)
            sign, ops = transfer(word)
            assert (sign, ops) == transfer(reduced)
            assert len(ops) == 2*len(reduced)
            assert sum(key[0] == () for key, power in ops) == bool(reduced)
            count += 1
    print(count, "paths passed the noncommuting transfer tests")


def endpoint():
    # Real centers and unit radii suffice to test the symbolic signs.
    centers = (-5, 0, 4)
    count = 0
    for n in range(8):
        for word in product(centers, repeat=n):
            h, t = Q(7, 3), Q(8, 5)
            base = Q(11, 4)
            x, dx = [Q(13, 2)], [Q(1)]
            for c in word:
                dx.append(-dx[-1]/(x[-1]-c)**2)
                x.append(c + 1/(x[-1]-c))
            y = [v-base for v in x]
            # Track F_j dot modulo q dot and the derivative of its q-dot
            # coefficient, in units A_1 h-dot and p A_1 h-dot respectively.
            lead, coeff = -1, base-h
            for j in range(n):
                next_lead = -lead
                bdot = -(y[j+1]*dx[j]*lead+y[j]*dx[j+1]*next_lead)
                lead, coeff = next_lead, -coeff-bdot
            sigma = (-1)**n
            assert lead == -sigma
            # F_n dot = -A_2 T-dot - p m' q-dot I_W.
            obtained = -coeff + sigma*dx[-1]*(base-t)
            explicit = sigma*(h-base + dx[-1]*(base-t) -
                              sum(y[j+1]*dx[j]-y[j]*dx[j+1] for j in range(n)))
            assert obtained == explicit
            count += 1
    print(count, "chains passed the endpoint coefficient test")


if __name__ == "__main__":
    convolution()
    cancellation()
    endpoint()
