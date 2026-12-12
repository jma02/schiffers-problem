"""Check the two trace recurrences and the arclength conversion using SymPy."""
from sympy import I, S, sqrt, symbols, expand, conjugate, cancel, together

n, tau, u, V, W, m, r, j = symbols("n tau u V W m r j", real=True)
omega = (-1-I*sqrt(3))/2
e = (sqrt(3)+I)/2
coeff = {1: S.One, 2: u/e, 3: (V+I*W)/e**2,
         4: I*m, 5: (r+I*j)/e**4}
coeff = {a: expand(z) for a, z in coeff.items()}


def zero(expr):
    assert cancel(together(expr).expand(), extension=[I, sqrt(3)]) == 0


def traces(offset):
    # Keep n symbolic, with n divisible by three in angular phases.
    pending = [(n, 0, S.One), (0, n, -S.One)]
    defect = S.Zero
    while pending:
        x, y, c = pending.pop()
        start = int(x + y - n)
        for p in range(1, offset - start):
            for q in range(1, offset - start - p + 1):
                a, b = x + p, y + q
                t = start + p + q
                value = tau*coeff[p]*conjugate(coeff[q])*c/(a*b)
                sig = expand(omega**(int(S(b).subs(n, 0)) % 3))
                if t == offset:
                    defect += value*(sig-1)
                elif t <= offset-2:
                    pending.append((a, b, value))
                    factor = (sig-1)/(omega**(t % 3)-1) if t % 3 else S.Half
                    pending.append((n+t, 0, -(1-factor)*value))
                    pending.append((0, n+t, -factor*value))
    return defect


def curvature(theta, third=False):
    # F'(x) restricted to the ray after rotating the image tangent to 1.
    # d/ds = |F'|^{-1} d/dx. Compute using log derivatives at zero.
    a = expand(coeff[2]*theta)
    b = expand(coeff[3]*theta**2)
    c = expand(coeff[4]*theta**3)
    x, y = a.as_real_imag()
    h, k = expand(2*b-a**2).as_real_imag()
    z, l = expand(6*c-6*a*b+2*a**3).as_real_imag()
    if third:
        d = expand(coeff[5]*theta**4)
        t = expand(24*d-24*a*c-12*b*b+24*a*a*b-6*a**4).as_real_imag()[1]
        return expand(t-3*h*k-3*x*l+(4*x*h-z)*y+(2*x*x-h)*k
                      -3*x*(l-3*x*k+(2*x*x-h)*y))
    return y, k-x*y, expand(l-3*x*k+(2*x*x-h)*y)


if __name__ == "__main__":
    zero(traces(3))
    D1 = (n+1)*(n+5)
    D2 = (n+2)*(n+4)
    zero(traces(6) - I*sqrt(3)*n*tau *
         (8*r/(5*D1) - m*u/(2*D2) + tau*(2*V+u*u/2)/(D1*D2)))
    print("Both trace identities hold as rational functions of the leading order.")
    a, b, c = curvature(S.One)
    d, f, g = curvature(e**2)
    zero(a + u/2)
    zero(d - u/2)
    zero(c+g+sqrt(3)*u*(b+f))
    zero(2*V + u**2/2 - 2*u**2 - (f-b)/sqrt(3))
    zero(m + u**3/2 + 11*u*(f-b)/(12*sqrt(3)) - (c-g)/12)
    zero(u*(c-g) - 6*u**4 + 16*tau*u**2
         - (11*u**2-8*tau)*(f-b)/sqrt(3)
         - 8*(3*m*u/2 + tau*(2*V+u**2/2)))
    print("Arclength identities hold for arbitrary real chart parameters.")
    stationary = {V: 3*u**2/4, W: 0}
    zero(b.subs(stationary))
    zero(f.subs(stationary))
    diff = curvature(e**2, True) - curvature(S.One, True)
    zero(diff.subs(stationary) - sqrt(3)*(60*m*u+24*r+45*u**4/2))
    zero(diff.subs(stationary).subs(r, 5*m*u/16).subs(m, -4*tau*u/3)
         - 45*sqrt(3)*u**2*(u**2-4*tau)/2)
    print("Stationary-curvature third derivative test passed.")
