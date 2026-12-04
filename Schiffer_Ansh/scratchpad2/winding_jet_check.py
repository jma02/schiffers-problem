"""Exact planar Helmholtz collar jets, with a curved conformal chart."""

from fractions import Fraction as Q


def solve(potential, normal_data, degree=8):
    # f(x,0)=0. Compute f_{j+2}(x) from f_j''(x)+(Vf)_j(x).
    coefficients = {(i, 1): Q(value) for i, value in normal_data.items()}
    for j in range(degree - 1):
        for i in range(degree - j - 1):
            forcing = sum(
                value * coefficients.get((i - p, j - q), 0)
                for (p, q), value in potential.items()
            )
            curvature = (i + 2) * (i + 1) * coefficients.get((i + 2, j), 0)
            coefficients[i, j + 2] = -Q(forcing + curvature, (j + 2) * (j + 1))
    return coefficients


def run(potential, f_data, g_data):
    f = solve(potential, f_data)
    g = solve(potential, g_data)
    assert all(f.get((0, j), 0) == 0 for j in range(6))
    assert all(g.get((0, j), 0) == 0 for j in range(8))
    assert f[0, 6] == -Q(1, 15)
    assert g[0, 8] == Q(1, 35)
    assert g[1, 3] == -1
    graph_jet = -f[0, 6] / f[1, 1]
    residual = g[0, 8] + g[1, 3] * graph_jet
    assert residual == -Q(4, 105)
    print(f"F=0 graph x={graph_jet} y^5+...; G along graph={residual} y^7+...")


if __name__ == '__main__':
    # z=w+i*w^3 gives V=1-12xy+9(x^2+y^2)^2 at k=1.
    run({(0, 0): 1, (1, 1): -12, (4, 0): 9, (2, 2): 18, (0, 4): 9},
        {1: 1}, {3: 1})
    # Independent even low jets, higher asymmetric terms and odd conormal jets.
    run({(0, 0): 1, (0, 1): 3, (0, 2): 5, (1, 1): -12, (1, 2): 10},
        {1: 1, 3: -2, 5: 8, 7: -5}, {3: 1, 5: -7, 7: 2, 8: 4})
