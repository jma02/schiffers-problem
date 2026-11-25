"""Taylor-jet check of the leading soft-array Wronskian in odd dimensions."""

import cmath
import math


def multiply(a, b):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(len(a))]


def reciprocal(a):
    out = [1 / a[0]]
    for i in range(1, len(a)):
        out.append(-sum(a[j] * out[i - j] for j in range(1, i + 1)) / a[0])
    return out


def square_root(a):
    out = [cmath.sqrt(a[0])]
    for i in range(1, len(a)):
        out.append((a[i] - sum(out[j] * out[i-j] for j in range(1, i))) / (2 * out[0]))
    return out


def exponential(a):
    out = [cmath.exp(a[0])]
    for i in range(1, len(a)):
        out.append(sum(j * a[j] * out[i-j] for j in range(1, i + 1)) / i)
    return out


def radial_polynomial(n, k):
    """Outgoing G_n(r) = exp(ikr) P_n(1/r) for odd n >= 3."""
    coeff = [0, 1/(4*math.pi)]
    for _ in range(3, n, 2):
        next_coeff = [0j] * (len(coeff) + 2)
        for power, term in enumerate(coeff):
            next_coeff[power+1] -= 1j*k*term/(2*math.pi)
            next_coeff[power+2] += power*term/(2*math.pi)
        coeff = next_coeff
    return coeff


def radial_transverse_jet(n, k, s0, center_s, offset):
    size = n - 1
    shift = [s0-center_s, 1] + [0]*(size-2)
    squared = multiply(shift, shift)
    squared[0] += offset**2
    radius = square_root(squared)
    inverse = reciprocal(radius)
    radial_factor = [0] * size
    for coeff in reversed(radial_polynomial(n+2, k)):
        radial_factor = multiply(radial_factor, inverse)
        radial_factor[0] += coeff
    phase = exponential([1j*k*(r-t) for r,t in zip(radius,shift)])
    jet = multiply(phase, radial_factor)
    return [-2*math.pi*z.real*math.factorial(i) for i,z in enumerate(jet)]


def normalized_determinant(matrix):
    a = [[value/math.sqrt(sum(z*z for z in row)) for value in row] for row in matrix]
    det = 1.
    for j in range(len(a)):
        pivot = max(range(j,len(a)), key=lambda i:abs(a[i][j]))
        if a[pivot][j] == 0:
            return 0.
        if pivot != j:
            a[j],a[pivot] = a[pivot],a[j]
            det *= -1
        det *= a[j][j]
        for i in range(j+1,len(a)):
            scale = a[i][j]/a[j][j]
            for l in range(j+1,len(a)):
                a[i][l] -= scale*a[j][l]
    return det


for n in (3,5,7):
    centers = [0.8*j+0.07*j*j for j in range(n-1)]
    trials = [0.14*j-0.25 for j in range(40)]
    def witness(s):
        cols = [radial_transverse_jet(n,1.3,s,c,1.+0.06*j) for j,c in enumerate(centers)]
        return abs(normalized_determinant(list(zip(*cols))))
    strongest = max(trials,key=witness)
    measured = witness(strongest)
    print(f"n={n}, s={strongest:.2f}, normalized |Wronskian|={measured:.5e}")
    assert measured > 1e-9
