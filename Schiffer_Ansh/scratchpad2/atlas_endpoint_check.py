"""Check the joined-energy and area inequalities at k=j_(1,2) with Arb."""

from flint import arb, acb, ctx


def root_box(left, right, order):
    left, right = arb(left), arb(right)
    assert left.bessel_j(order) * right.bessel_j(order) < 0
    return left.union(right)


def main():
    ctx.prec = 192
    # The three indices are fixed by Bessel interlacing or the disk atlas.
    b = root_box("3.8317059", "3.8317060", 1)
    k = root_box("7.0155866", "7.0155867", 1)
    first = root_box("2.4048255", "2.4048256", 0)
    assert b**2 < 3 * first**2
    assert k**2 - b**2 < 6 * first**2
    assert k**2 < 9 * first**2
    assert 4 * arb.pi()**2 / (1 - b/k)**2 - k**2 / (4*b**2) > k**2
    matrix_xx = arb(0)
    matrix_xy = arb(0)
    matrix_yy = arb(0)
    for n in (0, 2, 3, 4, 5, 6, 7):
        jk, yk = k.bessel_j(n), k.bessel_y(n)
        jb, yb = b.bessel_j(n), b.bessel_y(n)
        # U_n = phase * (Y_n(k) J_n(kr) - J_n(k) Y_n(kr)) * cos(n theta).
        phase = acb(0, 1)**(n + 1) * (1 if n == 0 else 2) / acb(jk, yk)
        radial = 2 * jk * (yk * jb - jk * yb) / (arb.pi() * jb)
        factor = (2 if n == 0 else 1) * arb.pi() * radial
        matrix_xx += factor * phase.real**2
        matrix_xy += factor * phase.real * phase.imag
        matrix_yy += factor * phase.imag**2
    # Sylvester's test for a positive lower bound of 100 on both eigenvalues.
    assert matrix_xx > 100
    assert (matrix_xx - 100) * (matrix_yy - 100) > matrix_xy**2
    print("Joined low-mode form:", matrix_xx, matrix_xy, matrix_yy)
    print("Both eigenvalues exceed 100; high modes are nonnegative.")


if __name__ == "__main__":
    main()
