"""Floating-point cross-check of the two phaseless sphere signatures (k=1)."""

from math import cosh


def normalized_radial_series(n, z, irregular):
    # Divide j_n and y_n by their respective signed leading monomials.
    shift = 0.5 - n if irregular else n + 1.5
    term, value, scaled_derivative = 1.0, 1.0, 0.0
    for j in range(1, 100):
        term *= -z * z / (4 * j * (shift + j - 1))
        value += term
        scaled_derivative += 2 * j * term
        if abs(term) < 1e-30:
            break
    return value, scaled_derivative


def amplitude(z, w):
    v = 0.5 * (w / z) ** 2
    soft = hard = 0j
    monomial, leading_q = 1.0, z
    legendre_prev = legendre = 1.0
    for n in range(int(w) + 60):
        j, dj = normalized_radial_series(n, z, False)
        y, dy = normalized_radial_series(n, z, True)
        ratio_soft = -j / y
        ratio_hard = -(n * j + dj) / (-(n + 1) * y + dy)
        for wall, ratio in enumerate((ratio_soft, ratio_hard)):
            q = leading_q * ratio
            moment = monomial * legendre * ratio * (1 + 1j * q) / (1 + q * q)
            if wall == 0:
                soft += moment
            else:
                hard += moment
        if n:
            legendre_next = legendre - n*n*legendre_prev/((2*n-1)*(2*n+1)*v*v)
            legendre_prev, legendre = legendre, legendre_next
        monomial *= w*w / ((2*n+1)*(2*n+2))
        leading_q *= z*z / ((2*n+1)*(2*n+3))
    return abs(soft)/cosh(w), abs(hard)/cosh(w)


if __name__ == '__main__':
    for z in (1., 4.):
        print(f'z={z:g}, predicted coefficients {z*z:g} and {z*z+2:g}')
        for w in (32., 64., 128., 256., 512.):
            soft, hard = amplitude(z, w)
            print(f'  w={w:3.0f}  soft={w*(1.-soft):10.6f}  hard={w*(1.-hard):10.6f}')
