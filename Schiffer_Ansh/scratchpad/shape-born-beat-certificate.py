"""Recover the phase difference of two corrugations using one plane's low angular data."""

from itertools import combinations
from math import comb, factorial
from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    dependency = parent / ".publication" / "beam-validation-deps"
    if dependency.is_dir():
        sys.path.insert(0, str(dependency))
        break
from flint import acb, arb, arb_mat, ctx

ctx.prec = 256
M, N, P = 16, 48, 6
eps = arb(".001")
ii = acb(0, 1)
one = arb(1)
shift = M * eps**2
displacement = 2 * eps + shift
orders = list(range(-N, N + 1))
branches = [M, M + 1, -M, -M - 1]


def modes(radius):
    top = N + P * (M + 1) + P + 3
    j = [radius.bessel_j(n) for n in range(top)]
    y = [radius.bessel_y(0), radius.bessel_y(1)]
    for n in range(1, top - 1):
        y.append(2 * n / radius * y[-1] - y[-2])
    return j, [acb(p, r) for p, r in zip(j, y)]


def derivative(values, n, degree):
    return sum((-1)**p * comb(degree, p) *
               (-1 if n - degree + 2*p < 0 and (n-degree) % 2 else 1) *
               values[abs(n - degree + 2*p)] for p in range(degree+1)) / 2**degree


def spread(values):
    size = max(values) + M + 1
    return {n: shift * values.get(n, 0) +
            eps / 2 * sum(values.get(n-p, 0) for p in branches)
            for n in range(-size, size+1)}


def main():
    j, hankel = modes(one)
    jr, hr = modes(arb(1, displacement.upper()))
    q = {n: -2 * ii * ii**(abs(n) % 4) / (arb.pi() * hankel[abs(n)]) for n in orders}
    dn = [derivative(hankel, n, 1) / hankel[n] for n in range(len(hankel)-1)]
    # Bound the shape Taylor coefficients on each mode separately. Odd-order
    # low rows are very small because the two ripple orders differ by one.
    first = spread({n: abs(v) for n, v in q.items()})
    second = spread({n: (abs(dn[abs(n)]) + one/2) * v for n, v in first.items()})
    coefficients_by_order = [None, first, second]
    def radial_derivative_bound(row, t, regular, outgoing):
        if row is None:
            return {n: abs(derivative(regular, abs(n), t) -
                           j[abs(n)]/hankel[abs(n)]*derivative(outgoing, abs(n), t))
                    for n in orders}
        return {n: v*abs(derivative(outgoing, abs(n), t)/hankel[abs(n)]) for n,v in row.items()}
    for p in range(3, P+1):
        new = {}
        for earlier, row in enumerate(coefficients_by_order):
            t = p-earlier
            upper = radial_derivative_bound(row, t, j, hankel)
            for _ in range(t):
                upper = spread(upper)
            for n, v in upper.items():
                new[n] = new.get(n, 0) + v/factorial(t)
        coefficients_by_order.append(new)
    # Bound the actual wall residual through the entire radial annulus.
    residual = 2*((1+displacement)/2)**(N+1)/arb.fac_ui(N+1)/(1-(1+displacement)/(2*(N+2)))
    for earlier, row in enumerate(coefficients_by_order):
        t = P+1-earlier
        residual += displacement**t/factorial(t)*sum(radial_derivative_bound(row, t, jr, hr).values())
    radius = 1 + displacement
    speed = (radius**2 + ((2*M+1)*eps)**2).sqrt()
    support = (1-displacement)**2 / speed
    native_gain = (2*arb.pi()*speed/support) * (one/4+4*radius**2).sqrt()/2
    print("Wall residual and physical outgoing coefficient errors",
          residual.upper(), (native_gain*residual).upper())

    rows, errors, names = [], [], []
    for n in [-1, 0, 1]:
        # Model H_n (b_n-b_n^0) / eps^2 = constant + row * [s/eps^2, cos(phi), sin(phi)].
        # A common carrier phase cancels in the opposite-sideband contributions.
        psi = {p: (1 if p > 0 else -1) for p in branches}
        alpha = {p: psi[p] if abs(p) == M+1 else 0 for p in branches}
        coefficients = {i: acb(0) for i in [-1, 0, 1]}
        budget = native_gain*residual*abs(hankel[abs(n)])/eps**2
        budget += sum(row[n] for row in coefficients_by_order[3:])/eps**2
        budget += sum(abs(q[n-p]) for p in branches)/(2*eps)
        budget += (shift/eps)**2 * abs(q[n] * (dn[abs(n)] + one/2))
        for p in branches:
            budget += shift/(2*eps) * abs(q[n-p] * (dn[abs(n)] + dn[abs(n-p)] + 1))
            for t in branches:
                value = q[n-p-t] * (dn[abs(n-p)]+one/2) / 4
                if psi[p]+psi[t]:
                    budget += abs(value)
                else:
                    coefficients[alpha[p]+alpha[t]] += value
        data_row = [-q[n], coefficients[1]+coefficients[-1],
                    ii*(coefficients[1]-coefficients[-1])]
        for attr in ["real", "imag"]:
            rows.append([getattr(v, attr) for v in data_row])
            names.append((n, attr))
            errors.append(budget)
        print("Subtract calibrated constant at native weighted row", n, coefficients[0])
    # Choose the best certified three-real-reading submatrix among the six real rows.
    best = None
    for choice in combinations(range(len(rows)), 3):
        matrix = arb_mat([rows[i] for i in choice])
        if matrix.det().contains(0):
            continue
        inv = matrix.inv()
        bounds = [sum(abs(inv[i, j]) * errors[v] for j, v in enumerate(choice))
                  for i in range(3)]
        loss = (bounds[1]**2 + bounds[2]**2).sqrt()
        if best is None or loss < best[0]:
            best = (loss, choice, bounds)
    loss, choice, bounds = best
    inverse = arb_mat([rows[i] for i in choice]).inv()
    noise = arb("1e-8")
    inflated = [bounds[i] + sum(abs(inverse[i,j])*abs(hankel[abs(names[v][0])])
                                for j,v in enumerate(choice))*noise/eps**2 for i in range(3)]
    noisy_angle = (inflated[1]**2 + inflated[2]**2).sqrt().asin()*180/arb.pi()
    print("Selected (native order, real/imag) of H_n times data", [names[v] for v in choice])
    print("Shift / eps^2 error and complex relative-phase chord error", bounds[0].upper(), loss.upper())
    print("Angle in degrees allowing absolute complex coefficient error 1e-8", noisy_angle.upper())
    assert loss < arb(".035")
    assert noisy_angle < 2


if __name__ == "__main__":
    main()
