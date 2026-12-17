"""Symbolic fifth-order checks. Requires SymPy."""
import sympy as s
x, h, t, a, p, v, B, H, J, K, m, L, D, b1, b2, c = s.symbols(
    "x h t a p v B H J K m L D b1 b2 c")
b = -p/a
mu = b/a


def variation(sign):
    # psi(T-h) = 1/(T-h-t-b1/T' - b2/T'^2+...), where T'=T-h.
    y = t+h
    derivative = (-x**2-2*y*x**3-3*(y*y+b1)*x**4
                  -4*(y**3+2*b1*y+b2)*x**5)
    ratio = (1+2*sign*b*v*h*x**2+
             (2*sign*b*v*h*h+2*(sign*b*B+2*mu*v)*h)*x**3)
    prod = s.expand(derivative*ratio)
    poly = sum(prod.coeff(x, n)*x**n for n in range(2, 6))
    return p*sum(val*s.factorial(n)/(sign*a)**(n+1)
                 for (n,), val in s.Poly(poly, h).terms())


even = (variation(1)+variation(-1))/(2*mu)
dK = 12*t**2+8*b1+24/a**2+16*mu*v
assert s.cancel(even-2*x**3-6*t*x**4-dK*x**5) == 0
y = x/(m+D*x+b1*x**2+L*x**3)
val = 2*v*y**2+H*y**3+J*y**4+K*y**5
coef = s.series(val, x, 0, 6).removeO().expand().coeff(x, 5)
I = K-4*D*J+16*v*D**3-4*v*m**2*L
assert s.cancel(m**5*coef.subs(H, 4*v*D)-I) == 0
I = I.subs(L, c*(2*v*D-B)).subs(D, H/(4*v))
for _ in range(3):
    I = (s.diff(I, B)+2*s.diff(I, H)+6*t*s.diff(I, J)+dK*s.diff(I, K))
assert s.cancel(I-12/v**2) == 0
print("Passed: fourth and fifth even variations, residual shift and third derivative.")
