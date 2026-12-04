"""Certify one two-disk Herglotz scattering fiber at k=1 with python-flint."""
from flint import arb, ctx


def radial_jet(order, inner, outer):
    """Bessel Dirichlet determinant and its two radius derivatives."""
    def values(x):
        j, y = x.bessel_j(order), x.bessel_y(order)
        return j, y, (x.bessel_j(order - 1) - x.bessel_j(order + 1)) / 2, (
            x.bessel_y(order - 1) - x.bessel_y(order + 1)
        ) / 2

    j, y, jp, yp = values(inner)
    J, Y, Jp, Yp = values(outer)
    return j * Y - y * J, jp * Y - yp * J, j * Yp - y * Jp


def verify():
    ctx.prec = 160
    center = arb("2.387187876642421"), arb("8.775607931886427")
    radius = arb("1e-12")
    box = tuple(x + arb(0, radius) for x in center)
    point_rows = [radial_jet(order, *center) for order in (1, 5)]
    box_rows = [radial_jet(order, *box) for order in (1, 5)]
    first, second = point_rows
    det = first[1] * second[2] - first[2] * second[1]
    inverse = (
        (second[2] / det, -first[2] / det),
        (-second[1] / det, first[1] / det),
    )
    for i, row in enumerate(inverse):
        correction = sum(row[j] * point_rows[j][0] for j in range(2))
        contraction = sum(
            abs(int(i == col) - sum(row[j] * box_rows[j][col + 1] for j in range(2)))
            for col in range(2)
        )
        assert contraction < arb("0.01")
        assert abs(correction) + radius * contraction < radius
        print(i, "center correction", correction.str(8),
              "Jacobian row error", contraction.str(8))
    print("The unique root in the certified box has radii", *(v.str(16) for v in box))


if __name__ == "__main__":
    verify()
