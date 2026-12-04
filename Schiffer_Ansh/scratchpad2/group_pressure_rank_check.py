"""Certify an azimuthal pressure-rank obstruction for an oblique 3D plane."""

from flint import acb, arb, arb_mat, ctx


def main():
    ctx.prec = 300
    k, lam, tau = arb(4), arb(1)/2, arb(3)/5
    degree, cutoff = 4, 72
    size = 2*(degree+1)

    def hankel(order):
        return acb(k.bessel_j(order), k.bessel_y(order))

    c = [acb(0, 1)**l * (l+lam)/hankel(l+lam) for l in range(cutoff)]
    shrink = 1/(2*(cutoff+lam)/k-1)
    assert 0 < shrink < 1
    tail = ((cutoff+lam)/(1-shrink) + shrink/(1-shrink)**2)/abs(hankel(cutoff+lam))
    rows = []
    for j in range(size):
        z = arb(2*j+1-size)/size
        x = tau*z
        previous, current = arb(1), x
        pressure = c[0] + c[1]*current
        for l in range(2, cutoff):
            previous, current = current, ((2*l-1)*x*current - (l-1)*previous)/l
            pressure += c[l]*current
        error = arb(0, tail.upper())
        pressure += acb(error, error)
        rows.append([value for l in range(degree+1)
                     for value in (-pressure.imag*z**l, pressure.real*z**l)])
    determinant = arb_mat(rows).det()
    assert determinant > 0 or determinant < 0
    print("Azimuthal 3D pressure determinant", determinant.str(14))
    print("Uniform Legendre-series tail", tail.str(7))


if __name__ == "__main__":
    main()
