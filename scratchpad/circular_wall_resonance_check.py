"""Exact certificates for planar circular crossings of denominators 5 and 6.

Run with Python 3 and SymPy: python scratchpad/circular_wall_resonance_check.py
The interpolation degree bounds and the geometric continuation are in the notes.
"""

from functools import lru_cache
from math import prod

import sympy as sp


def angular_weights(q, root):
    """Sines on the angle lattice, normalized separately in each parity."""
    if q == 5:
        g = (1 + root) / 2
        half = [0, 1, 1, 1+g, g, 2*g, g, 1+g, 1, 1]
    else:
        half = [0, 1, 1, 1+root, root, 2+root, 2, 2+root, root, 1+root, 1, 1]
    return half + [-weight for weight in half]


@lru_cache(maxsize=None)
def potential_row(h, u, v):
    """Degree h coefficients of |1-(u+iv)w|^-4 as Gaussian integers."""
    b, conjugate = sp.ZZ_I(u, v), sp.ZZ_I(u, -v)
    return [(2*a-h, (a+1)*(h-a+1) * b**a * conjugate**(h-a)) for a in range(h+1)]


def resonant_trace(q, p, n, t, u, v, field, weights, *, symmetric):
    """Return the scaled particular ray trace before the free harmonic at resonance."""
    final_degree = 2*q if symmetric else q
    rows = [{0: (field.one, field.zero)}]
    for j in range(1, final_degree+1):
        forcing = {}
        for h in range(j-1):
            for offset, factor in potential_row(h, u, v):
                for m, (re, im) in rows[j-2-h].items():
                    l = m + offset
                    a, b = forcing.get(l, (field.zero, field.zero))
                    forcing[l] = (a - t*(factor.x*re - factor.y*im),
                                  b - t*(factor.x*im + factor.y*re))
        row = {}
        sine_trace = cosine_trace = field.zero
        for l, (re, im) in forcing.items():
            denominator = (j-l)*(2*n+j+l)
            re, im = re/denominator, im/denominator
            row[l] = (re, im)
            sine_trace += re * weights[p*l % (4*q)]
            cosine_trace += im * weights[(q+p*l) % (4*q)]

        if j == final_degree:
            return sine_trace if symmetric else cosine_trace
        re = -sine_trace / weights[p*j % (4*q)]
        # In the reflection-parity calculation every coefficient is real,
        # including the free harmonic at the intervening cosine resonance.
        im = field.zero if symmetric else -cosine_trace / weights[(q+p*j) % (4*q)]
        row[j] = (re, im)
        rows.append(row)


def check_first_resonance(q, p, field, root, weights):
    count = 0
    for n in range(q+1):
        for t in (1, 2, 7):
            for u, v in ((1, 1), (1, 2), (2, -1)):
                value = resonant_trace(q, p, n, t, u, v, field, weights, symmetric=False)
                value *= prod(n+i for i in range(1, q))
                if q == 5:
                    c1, c3 = (weights[(q+p*l) % (4*q)] for l in (1, 3))
                    expected = t*n*(v*c1*(t-4*(n+1)*(n+4)*(u*u+v*v))
                                    - 12*(n+2)*(n+3)*(3*u*u*v-v**3)*c3)
                    value *= 16
                else:
                    x = n*(n+6)
                    term = (-(2+root/2)*x-16-5*root/2)*u*u
                    term += ((2-root/2)*x+16-5*root/2)*v*v + root*t/4
                    expected = n*(n+3)*t*u*v*term*weights[q]
                if value != expected:
                    raise ArithmeticError(("first resonance", q, p, n, t, u, v))
                count += 1
    return count


def polynomial(q, x, t, s):
    if q == 5:
        return (2*s*t**3 - ((229+57*s)*x+4681+1309*s)*t**2
                + ((840+584*s)*x**2+(29984+24144*s)*x+255096+242664*s)*t
                - (480+160*s)*x**3 - (26880+8320*s)*x**2
                - (491040+134880*s)*x - 2914560-656640*s)
    a0 = -((6+3*s)*x**4 + (624+303*s)*x**3 + (23730+11013*s)*x**2
           + (390312+167853*s)*x + 2346240+873180*s)
    a1 = ((1545+940*s)*x**3 + (124266+78156*s)*x**2
          + (3194229+2134932*s)*x + 25491768+19321172*s)
    a2 = -((544+268*s)*x**2 + (33473+14642*s)*x + 533475+177222*s)
    a3 = (175+177*s)*x + 2045+7555*s
    return 1536*a0 + 32*a1*t + 48*a2*t**2 + 6*a3*t**3 + 3*(-18+7*s)*t**4


def check_symmetric_resonance(q, p, field, root, weights):
    scale = 128 if q == 5 else 1536
    galois_factor = (1+root)/2 if (q, p) == (5, 3) else 1
    for n in range(2*q):
        denominator = prod(n+i for i in range(1, 2*q))
        for t in range(q+1):
            trace = resonant_trace(q, p, n, t, 1, 0, field, weights, symmetric=True)
            expected = polynomial(q, n*(n+2*q), t, root if p == 1 else -root)
            if scale*denominator*trace != galois_factor*t*n*(n+q)*expected:
                raise ArithmeticError(("symmetric resonance", q, p, n, t))
    return 2*q*(q+1)


def check_resultants(q, radicand):
    prime = 11
    x, y, t = sp.symbols("x y t")
    residues = sorted({n*(n+2*q) % prime for n in range(prime)})
    roots = (7,) if q == 5 else (5, 6)
    possible = {(a, b) for a in residues for b in residues}
    for root in roots:
        if root**2 % prime != radicand:
            raise ArithmeticError(("invalid reduction", q, root))
        poly = polynomial(q, x, t, root)
        difference = sp.cancel((poly-poly.subs(x, y))/(x-y))
        suspect = set()
        table = []
        for a in residues:
            fixed = sp.Poly(poly.subs(x, a), t, modulus=prime)
            row = []
            for b in residues:
                other = sp.Poly(difference.subs({x: a, y: b}), t, modulus=prime)
                if (fixed.degree(), other.degree()) != (q-2, q-3):
                    raise ArithmeticError(("degree drop", q, root, a, b))
                value = int(fixed.resultant(other)) % prime
                if (value == 0) != (fixed.gcd(other).degree() > 0):
                    raise ArithmeticError(("gcd and resultant disagree", q, root, a, b))
                if value == 0:
                    suspect.add((a, b))
                row.append(value)
            table.append(row)
        if q == 5:
            expected = [[3,7,7,10,1,10], [7,8,8,3,3,9], [7,8,7,10,6,6],
                        [10,3,10,8,3,10], [1,3,6,3,5,3], [10,9,6,10,3,3]]
            if table != expected:
                raise ArithmeticError(("resultant table", q, root, table))
        else:
            expected = ({(0,9), (2,6), (6,2), (9,0)} if root == 5 else
                        {(1,9), (8,8), (8,9), (9,1), (9,8)})
            if suspect != expected:
                raise ArithmeticError(("resultant exceptions", q, root, suspect))
        possible &= suspect
    if possible:
        raise ArithmeticError(("surviving order residues", q, possible))
    return len(residues)**2


def main():
    for q, radicand, second_numerator in ((5, 5, 3), (6, 3, 5)):
        radical = sp.sqrt(radicand)
        field = sp.QQ.algebraic_field(radical)
        root = field.from_sympy(radical)
        weights = angular_weights(q, root)
        first = check_first_resonance(q, 1, field, root, weights)
        if q == 5:
            first += check_first_resonance(q, 3, field, root, weights)
        symmetric = sum(check_symmetric_resonance(q, p, field, root, weights)
                        for p in (1, second_numerator))
        residue_pairs = check_resultants(q, radicand)
        print(f"q={q}: {first} first-resonance and {symmetric} symmetric-resonance "
              f"identities checked, all {residue_pairs} order-residue pairs excluded modulo 11")


if __name__ == "__main__":
    main()
