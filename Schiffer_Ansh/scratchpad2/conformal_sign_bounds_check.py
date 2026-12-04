"""Exact rational checks for the explicit boundary-sandwich estimates."""

from fractions import Fraction as Q


def main():
    # The elementary upper bound pi < 22/7 suffices throughout.
    pi_upper = Q(22, 7)
    delta = Q(1, 10**22)
    eta = Q(1, 10**5)
    b = Q(101, 100)
    k = Q(129, 20)+Q(1, 10**6)  # upper endpoint for all increasing errors
    poincare = Q(8, 1000)
    assert (b-1)**2 * b / 2 < poincare**2
    assert 1-k**2*poincare**2 > Q(997, 1000)
    assert pi_upper * ((1+2*delta)**2-1) < 13*delta
    assert 13 * 2410**2 < 8800**2
    assert (8800+k**2*poincare*5800*delta) / Q(997, 1000) < 8900
    assert 8900+8800 < 18000 and poincare*8900+5800*delta < 80

    # Explicit bounds for norms divided by sqrt(delta).
    area = pi_upper * ((1+eta)**2-1)
    image_area = pi_upper * (((1+eta)*(1+delta))**2-1)
    assert area < 7*eta and image_area < 8*eta
    assert area*delta+3*pi_upper < 10
    assert area*((1+eta)**2*delta+6) < 49*eta
    assert 10*delta <= Q(1, 10**20)
    assert (2**2)*area*10 < Q(55, 1000)**2
    # 2 sqrt(area) sqrt(10) + 10 sqrt(delta) < .06.
    assert Q(55, 1000) + Q(10, 10**11) < Q(6, 100)
    assert 10 < Q(317, 100)**2 and 49*eta < Q(23, 1000)**2
    assert 18000 + 810*Q(317,100)+39000*Q(23,1000) < 22000
    assert image_area < Q(9,1000)**2 and area < Q(9,1000)**2
    assert 80*Q(9,1000) + 69*Q(6,100) + 2100*Q(9,1000)*Q(23,1000) < 6
    assert (4+eta)/3 < Q(6,5)**2
    assert Q(6,5)*22000+42*6 < 27000
    assert 27000*Q(1,10**11) < Q(5,100)*eta

    exterior_constant_squared = (
        2*pi_upper*b * (1+k**2)/16 * (18000**2+80**2)/Q(5,1000)
    )
    assert exterior_constant_squared < 1100000**2
    assert (Q(129,20)-Q(1,10**6))*(Q(6,5)-Q(1008,1000)) > 1
    assert Q(1100,10**6)+1100000*Q(1,10**11) < Q(2, 1000)
    print("Coercivity, conormal tent error and uniform exterior margins verified.")


if __name__ == "__main__":
    main()
