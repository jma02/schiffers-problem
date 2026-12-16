"""Finite algebra for four-dimensional-axial-arrays.md. Requires SymPy."""
from sympy import Function, diff, exp, expand, simplify, solve, symbols

x, r, n, k, z, w, a, t, T, u, v, V, U, C, D = symbols(
    'x r n k z w a t T u v V U C D', nonzero=True)
f = Function('f')(x, r)
power = (n-2)/2
h = r**power*f
residual = diff(h, x, 2)+diff(h, r, 2)+k**2*h
native = diff(f, x, 2)+diff(f, r, 2)+(n-2)/r*diff(f, r)+k**2*f
assert simplify(residual - r**power*native - power*(power-1)*h/r**2) == 0
assert simplify((residual-r**power*native).subs(n, 4)) == 0
print("Meridian equation and four-dimensional cancellation passed.")

# Here a is the signed coefficient, a^2=-p. Differentiate the
# one-parameter incident exponent while keeping the product fixed.
b = a**2/(a+t)
wave = exp((a+t)*z+b*w)
assert simplify(diff(wave,t).subs(t,0)-(z-w)*exp(a*(z+w))) == 0
assert simplify(diff(wave,z,w)-a**2*wave) == 0
for length in range(1, 10):
    for target_sign in (1, -1):
        sign = target_sign * (-1)**length
        ca, cb = (a+t,b) if sign == 1 else (b,a+t)
        value = (-1)**length*exp(ca*T+cb*u)*(1+2*cb*v/T)
        normed = simplify(diff(value,t).subs(t,0)/(target_sign*T*exp(a*(T+u))))
        # The constant and reciprocal coefficients only.
        assert expand(normed).coeff(T, 0) == 1
        assert expand(normed).coeff(T, -1) == 2*a*v-u
print("Linear incident factor, both coordinate types and both parities passed.")

# First correction after equality of leading exponential constants.
def equation(A):
    return expand(2*A*v-u - (A*D+C+2*A*V-U))

solution = solve([equation(a), equation(-a)], [C, D], dict=True)
assert solution == [{C: U-u, D: 2*v-2*V}]
# The one-empty-list last integral contributes minus a*V on the right.
def empty(A):
    return expand(A*V-U - (A*(2*v-V)-u))

assert solve([empty(a),empty(-a)], [U,V], dict=True) == [{U:u,V:v}]
print("General shift and first-reflection tests passed.")
