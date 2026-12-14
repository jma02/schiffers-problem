"""Deterministic checks for arithmetic-of-two-circular-arcs.md, Python >=3.8."""
from cmath import exp
from itertools import combinations
from math import cos, cosh, pi, sin, sinh, tanh
from check_circular_crossing import defect, order, prime, gcd, require


def polynomial(q, w, z, p, derivative=False):
    A = []
    for j in range(1, q):
        b = j*(q-j)
        coefficient = (2*j-q)*(pow(w, -j, p)-1)
        if derivative:
            coefficient *= -b*pow(1+b*z, -2, p)
        else:
            coefficient *= pow(1+b*z, -1, p)
        A.append(coefficient % p)
    return A


def eval_poly(A, x, p):
    return sum(c*pow(x, i, p) for i, c in enumerate(A)) % p


def verify(q):
    # The prime is only used for examples. The argument in the note is analytic.
    for p in range(160*q+1, 1000*q, 2*q):
        try:
            prime(p)
        except ArithmeticError:
            continue
        for g in range(2, 24):
            x = pow(g, (p-1)//(2*q), p)
            if not order(x, 2*q, p):
                continue
            w = x*x % p
            S = [-w % p, 0, 1] if q % 2 == 0 else [(-x) % p, 1]
            ns = [q, 2*q, 3*q]
            zz = [0]+[pow(n*(n+q), -1, p) for n in ns]
            rows = [polynomial(q, w, z, p) for z in zz]
            if any(gcd(a, b, p) != S for a, b in combinations(rows, 2)):
                continue
            if gcd(rows[0], polynomial(q, w, 0, p, True), p) != S:
                continue
            for a in rows:
                require(len(gcd(a, [j*c for j, c in enumerate(a)][1:], p)) == 1)
            if q <= 16:
                for n, A in zip(ns, rows[1:]):
                    for u in (1, 2, x):
                        d = defect(q, q, n, u, w, p)
                        require((d[0]*(n+q) - u*eval_poly(A, u, p)) % p == 0)
                        if u == x:
                            require(not any(d))
            return
    raise ArithmeticError(q)


def integral_check(q):
    theta = pi/q
    for phi in (1.94*theta, 2.75*theta, pi-0.11):
        Z = exp(1j*phi)
        for u in (0.08, 0.31, 1.4):
            t = exp(-u).real
            D = sum(sin(j*theta)*(t**j-t**(q-j))*Z**j for j in range(1, q))
            W = sin(theta)*(1/t-t)*(1+t**q)/abs(1/(t*Z)+t*Z-2*cos(theta))**2
            f = (cosh(u)*cos(phi)-cos(theta))/sinh(u)*tanh(q*u/2)
            rhs = W*(sin(phi)*cos(q*phi/2)-f*sin(q*phi/2))
            require(abs(exp(-1j*q*phi/2)*D/(2j)-rhs) < 2.e-11)


if __name__ == "__main__":
    for q in range(3, 65):
        verify(q)
        integral_check(q)
    print("Checked 3 <= q <= 64, including 558 evaluations of (8).")
