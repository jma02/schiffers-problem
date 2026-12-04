"""Verify the two curved-wall Cauchy jets using exact Taylor arithmetic."""
from fractions import Fraction


N = 11
# |1 + i(s+it)^2|^2
POTENTIAL = {(0, 0): 1, (1, 1): -4, (4, 0): 1, (2, 2): 2, (0, 4): 1}


def reduced_field(p):
    """Taylor polynomials of the solution with u_t=p*s^(p-1) after division by t."""
    u = {(p - 1, 1): Fraction(p)}
    for j in range(N - 1):
        for i in range(N - j - 1):
            source = sum(v * u.get((i - a, j - b), 0)
                         for (a, b), v in POTENTIAL.items())
            source += (i + 2) * (i + 1) * u.get((i + 2, j), 0)
            if source:
                u[i, j + 2] = -Fraction(source, (j + 1) * (j + 2))
    return {(i, j - 1): value for (i, j), value in u.items()}


def on_graph(poly, h):
    """Substitute s=h(t) into a bivariate polynomial up to order N-1."""
    powers = [[Fraction(1)] + [Fraction(0)] * (N - 1)]
    for _ in range(max(i for i, _ in poly)):
        prev = powers[-1]
        powers.append([sum(prev[a] * h[m - a] for a in range(m + 1))
                       for m in range(N)])
    return [sum(value * powers[i][m - j] for (i, j), value in poly.items()
                if j <= m) for m in range(N)]


u2, u4 = reduced_field(2), reduced_field(4)
h = [Fraction(0)] * N
for order in range(1, N):
    h[order] = -on_graph(u2, h)[order] / u2[1, 0]
assert not any(on_graph(u2, h))
assert not any(h[:5]) and h[5] == Fraction(1, 45) and h[6] == 0
g = on_graph(u4, h)
assert not any(g[:7]) and g[7] == Fraction(-16, 315) and g[8] == 0
print(f"s(t) starts with {h[5]} t^5")
print(f"u4(s(t),t)/t starts with {g[7]} t^7")
print("Residual Brouwer degree -1; projective meridian degree -2.")
