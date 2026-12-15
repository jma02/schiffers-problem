"""Exact local checks for one-branch-at-a-smooth-wall.md. Requires SymPy."""
import sympy as s

a, b, c, d, n, e, u, p = s.symbols("a b c d n e u p")
m = n*(a+e)
m1 = n*(b+e)


def T(h):
    return 1/(d+h)


def L(h):
    return -p*n**2/((n*(h+e)+1)*(m1+1))


# On a monomial of degree d the integral in (13) gives 1/(d+h).
assert s.cancel(T(a)-T(b)-(b-a)*T(a)*T(b)) == 0
shift = 1+(a-c)*T(c)
assert s.cancel(shift*T(a)-T(c)) == 0
coef = -p*n*(1/(m+1)-1/(m1+1))/(b-a)
assert s.cancel(coef-L(a)) == 0
assert s.cancel((shift*(L(a)+u*T(a)*T(b))-(L(c)+u*T(c)*T(b)))
                - (L(a)-L(c)+(a-c)*T(c)*L(a))) == 0
assert s.cancel(L(a)-L(c)-p*n**3*(a-c)/((m1+1)*(m+1)*(n*(c+e)+1))) == 0
print("Row elimination, sign and nonzero coefficient difference verified.")

# Check the first fractional coefficient directly in the mixed equation.
# z=x**n, T=lambda*x, A=-lambda**m*z**j, f(v)=v**m.
x, v, z, lam = s.symbols("x v z lam")
count = 0
for order in range(2, 9):
    for j in range(1, 8):
        deg = order*j
        A = -lam**deg*z**j
        field = A + v**deg
        correction = -p*s.integrate(field, (v, 0, lam*x))
        ratio = s.cancel((correction/s.diff(A, z)).subs(z, x**order))
        target = -p*lam*order*x**(order+1)/(deg+1)
        assert s.cancel(ratio-target) == 0
        count += 1
print(count, "mixed terms verified at fractional powers.")

# The mixed-term comparison is stronger with three rows than with two.
# With one difference it is possible to choose the nuisance coefficient u.
u0 = -L(a)/(T(a)*T(b))
assert s.cancel(L(a)+u0*T(a)*T(b)) == 0
assert s.cancel(L(c)+u0*T(c)*T(b)) != 0
print("One scalar difference can cancel identically with a free nuisance term.")
