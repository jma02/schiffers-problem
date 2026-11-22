"""Check the singular Helmholtz jet-rank detector with exact modular minors."""

from math import comb, factorial


PRIME = 65537


def helmholtz_pair(order, degree, common_wall=False):
    # sin(x) and sin(x) + J_order(r) cos(order theta), both at k=1.
    first = {(i, 0): (-1)**(i//2) * pow(factorial(i), -1, PRIME) % PRIME
             for i in range(1, degree + 1, 2)}
    second = first.copy()
    if common_wall:
        return first, second
    for j in range((degree - order)//2 + 1):
        denominator = 2**(order + 2*j) * factorial(j) * factorial(order + j)
        scalar = (-1)**j * pow(denominator, -1, PRIME)
        for l in range(0, order + 1, 2):
            for b in range(j + 1):
                ixy = (order-l + 2*(j-b), l + 2*b)
                coeff = scalar * (-1)**(l//2) * comb(order, l) * comb(j, b)
                second[ixy] = (second.get(ixy, 0) + coeff) % PRIME
    return first, second


def jet_colength(polynomials, degree):
    monomials = [(j, d-j) for d in range(degree+1) for j in range(d+1)]
    index = {m: i for i, m in enumerate(monomials)}
    pivots = {}
    for poly in polynomials:
        for a, b in monomials:
            vector = {index[a+i, b+j]: c for (i, j), c in poly.items()
                      if c and a+b+i+j <= degree}
            while vector:
                lead = min(vector)
                if lead not in pivots:
                    inverse = pow(vector[lead], -1, PRIME)
                    pivots[lead] = {i: x * inverse % PRIME for i, x in vector.items()}
                    break
                weight = vector[lead]
                for i, x in pivots[lead].items():
                    value = (vector.get(i, 0) - weight*x) % PRIME
                    if value:
                        vector[i] = value
                    else:
                        vector.pop(i, None)
    return len(monomials) - len(pivots)


if __name__ == "__main__":
    for order in (2, 4, 6, 8, 10):
        first_passing_degree = None
        for degree in range(1, order + 3):
            wall = jet_colength(helmholtz_pair(order, degree, common_wall=True), degree)
            isolated = jet_colength(helmholtz_pair(order, degree), degree)
            assert wall == degree + 1
            assert isolated == min(order, degree+1)
            if isolated <= degree and first_passing_degree is None:
                first_passing_degree = degree
        assert first_passing_degree == order
        print(f"order {order}: isolated zero certified at {first_passing_degree}, common wall rejected")
