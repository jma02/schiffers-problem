"""Exact checks for the four-solution right-angle theorem. Requires SymPy.

n is the even order of the leading harmonic, p and q are even increments.
Every comparison clears symbolic denominators. There is no sampling of the
unbounded orders in the four main checks.
"""
from itertools import permutations
from sympy import S, cancel, symbols, together

n, p, q = symbols("n p q", even=True, positive=True)


def trace(word):
    rows = [(n, 0, S.One), (0, n, -S.One)]
    for r, s in word:
        new = []
        for a, b, value in rows:
            a, b = a + r, b + s
            value = value / (a * b)
            new.append((a, b, value))
            # Subtract the pure harmonic of the appropriate parity.
            # A sum with both exponents odd is left untouched.
            if a % 2:
                if not b % 2:
                    new.append((a + b, 0, -value))
            elif b % 2:
                new.append((0, a + b, -value))
            else:
                new.append((a + b, 0, -value / 2))
                new.append((0, a + b, -value / 2))
        rows = new
    return sum((value for a, b, value in rows if a % 2 and b % 2), S.Zero)


def check(left, right, expected):
    # Repeated increments contribute once per distinct ordering.
    actual = sum(trace(zip(a, b))
                 for a in set(permutations(left))
                 for b in set(permutations(right)))
    assert cancel(together(actual - expected)) == 0
    print("verified", left, right)


if __name__ == "__main__":
    check([p+1], [1], n*p/((n+1)*(p+1)*(n+p+1)))
    check([p, 1], [q, 1],
          n*(p-q)/((n+1)*(n+p+1)*(n+q+1)*(n+p+q+1)))
    check([p, p, 1], [1, 1, 1],
          -2*n*(p-2)*(p-1) /
          (3*(n+1)*(n+3)*(n+p+1)*(n+p+3)*(n+2*p+1)*(n+2*p+3)))
    check([2, q, 1], [1, 1, 1],
          n*(q-4)*(q-2) /
          (3*(n+1)*(n+3)*(n+5)*(n+q+1)*(n+q+3)*(n+q+5)))
