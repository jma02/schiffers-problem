"""Check the quadrupole splitting by independent rational harmonic-polynomial integration."""
from fractions import Fraction as Q


def shifted_beta_moment(alpha, beta, u_power, one_minus_u_power):
    """Return B(alpha+i+1,beta+j+1)/B(alpha+1,beta+1) without gamma calls."""
    result = Q(1)
    for i in range(u_power):
        result *= (alpha + 1 + i) / (alpha + beta + 2 + i)
    for j in range(one_minus_u_power):
        result *= (beta + 1 + j) / (alpha + beta + 2 + u_power + j)
    return result


def mean_square_radius(dim, ell, order, degree):
    s = (ell - order - degree) // 2
    alpha, beta = Q(order), Q(2 * degree + dim - 4, 2)
    # Extend a transverse order-m harmonic and a complementary degree-j harmonic
    # to total degree ell: sum c_i r_perp^(2i) r_comp^(2(s-i)).
    coeffs = [Q(1)]
    for i in range(s):
        a = s - i
        coeffs.append(-coeffs[-1] * Q(2 * a * (2 * degree + dim - 4 + 2 * a),
                                       4 * (i + 1) * (order + i + 1)))

    def integral(extra):
        return sum(c * d * shifted_beta_moment(alpha, beta, i + j + extra,
                                                2 * s - i - j)
                   for i, c in enumerate(coeffs) for j, d in enumerate(coeffs))

    return integral(1) / integral(0)


def check():
    count = 0
    for dim in range(3, 11):
        for ell in range(2, 10):
            maximum = Q(2 * (ell + 1), 2 * ell + dim)
            for order in range(ell + 1):
                for degree in range(ell - order + 1):
                    if (ell - order - degree) % 2 or (dim == 3 and degree > 1):
                        continue
                    value = mean_square_radius(dim, ell, order, degree)
                    d = Q(2 * ell + dim - 4, 2)
                    beta = Q(2 * degree + dim - 4, 2)
                    predicted = (1 + (order**2 - beta**2) / (d * (d + 2))) / 2
                    assert value == predicted, (dim, ell, order, degree)
                    assert value == maximum if order == ell else value < maximum
                    count += 1
    print(f"{count} separated harmonic sectors checked by exact integration.")


if __name__ == "__main__":
    check()
