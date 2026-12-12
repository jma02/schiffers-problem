"""Exact fourth-order test for the two merging zero curves.

The storage key (a,b,j) stands for x**a * w**b * log(x)**j.
Exponents may involve the symbolic leading order n. The terminal
substitution uses only omega**n = 1, with omega denoted by o.
"""

from collections import defaultdict
import sympy as sp

n = sp.symbols("n", integer=True, positive=True)
o, L, K, d, c, A, B, P, Q, T, U, V = sp.symbols("o L K d c A B P Q T U V")
# Z = x(L log x + K) + x**2(P log x+Q) + x**3(T log**2 x + U log x + V).
Z = {(1, 1): L, (1, 0): K, (2, 1): P, (2, 0): Q,
     (3, 2): T, (3, 1): U, (3, 0): V}
dZ = defaultdict(int)
for (i, j), coeff in Z.items():
    dZ[i-1, j] += i*coeff
    if j:
        dZ[i-1, j-1] += j*coeff


def integrate_w(F):
    result = defaultdict(int)
    for (a, b, j), coeff in F.items():
        result[a, b+1, j] += coeff/sp.sympify(b+1)
        result[a+b+1, 0, j] -= coeff/sp.sympify(b+1)
    return result


def next_derivative(field):
    result = defaultdict(int)
    for (a, b, j), coeff in field.items():
        for (i, r), dz in dZ.items():
            for h, multiplier in enumerate((1, A, B)):
                if int(a+b-n)+i+h+2 > 4:
                    continue
                power = a+i+1
                scale = coeff*dz*multiplier/power
                for degree in range(j+r, -1, -1):
                    result[power, b+h, degree] += scale
                    scale *= -degree/power
    return result


def evaluated(field):
    result = defaultdict(int)
    for (a, b, j), coeff in field.items():
        order = int(a+b-n)
        power = int(b-n) if sp.sympify(b).has(n) else int(b)
        for shift in range((4-order)//2+1):
            result[order+2*shift, j] += (coeff*o**power
                                       * sp.binomial(b, shift)*d**shift)
    return result


F = {(sp.Integer(0), n-1, 0): n, (sp.Integer(0), n+1, 0): (n+2)*c}
parts = []
for step in range(3):
    Y = integrate_w(F)
    parts.append(evaluated(Y))
    F = next_derivative(Y)


def coefficient(power, degree):
    return sum(y[power, degree] for y in parts)


def check(name, expression):
    assert sp.factor(expression) == 0, name
    print(name, "OK")


check("offset 2", coefficient(2, 0) -
      (n*d+(o**2-1)*c-n*(o-1)*L/(n+1)**2))
check("no offset 2 log", coefficient(2, 1))
X = (n+1)*(n+3)
check("offset 4 log squared", coefficient(4, 2) + 2*n*(o-1)*T/X)
# The endpoint omega*x*(1+d*x**2) omits the common order-four
# correction n*d41. The order-three correction cannot affect these terms.
linear = -2*(U-B*L*(o**2+o+1)/3)/X + 2*o*L*d/((o-1)*X)
quadratic = -(o+1)*L**2/(2*X*(X+1))
reduced = coefficient(4, 1).subs(T, 0)/(n*(o-1))
# Only the product (omega**2 - 1)*c is needed, including at omega=-1.
check("coefficient of c", reduced.diff(c) - L*o*(o**2-1)/(n*(n+3)*(o-1)))
value = reduced.subs(c, 0) + L*o*((o-1)*L/(n+1)**2-d)/((n+3)*(o-1))
check("offset 4 reduced log", value-linear-quadratic)
check("offset 4 at minus one", reduced.subs(o, -1) - linear.subs(o, -1)
      - L*(d+2*L/(n+1)**2)/(2*(n+3)))
