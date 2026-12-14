"""Exact algebra for multiple-zeros-of-the-schwarzian.md. Requires SymPy and mpmath."""
import sympy as sp
import mpmath as mp

from check_disk_reflection_jet import disk_signal


def disk_integral():
    x, y, u, p, A, b = sp.symbols("x y u p A b")
    beta = -p*u
    order = 3
    kernel = sp.Poly(sum(
        p*A*x*(1-b*x)**(q+1)*(p*A*y*x)**q
        *sum(sp.binomial(q+1+j, j)*(x*y)**j for j in range(order-q))
        /sp.factorial(q)/sp.factorial(q+1)
        for q in range(order)), x)

    def integrate(f):
        return sum(c*u**(j+1)*sp.factorial(j)
                   for (j,), c in sp.Poly(f, y).terms())

    h, log_h = [1], [0]
    for l in range(1, order+1):
        # h_i (s-y)^(-i) = h_i x^i (1-xy)^(-i)
        contribution = sum(
            integrate(kernel.nth(l-j-i)*h[i]*y**j
                      *(sp.binomial(i+j-1, j) if i or j else 1))
            for i in range(l) for j in range(l-i))
        h.append(sp.expand((beta*A)**l/sp.factorial(l)-contribution))
        log_h.append(sp.factor(
            h[l]-sum(i*log_h[i]*h[l-i] for i in range(1, l))/l))
    target = [0, 2*beta*A, -beta*A*b+2*beta*u*A,
              -2*beta*u*A*b+beta*u**2*A*(6-p*A)]
    assert all(sp.expand(a-b) == 0 for a, b in zip(log_h, target))
    print("Three logarithmic coefficients passed.")


def compare():
    x, L, D, beta, u, p = sp.symbols("x L D beta u p")
    A, B, P, Q, R, S = sp.symbols("A B P Q R S")

    def log_amp(t, r, a, b):
        return (2*beta*r*t + (beta*a+2*beta*u*r)*t**2
                + (beta*b+2*beta*u*a+beta*u**2*r*(6-p*r))*t**3)

    y = x-L*x**2+(L**2-D)*x**3
    diff = sp.expand(log_amp(x, A, P, Q)-log_amp(y, B, R, S))
    assert sp.expand(diff.coeff(x, 1)-2*beta*(A-B)) == 0
    target2 = beta*(P-R+2*B*L)+2*beta*u*(A-B)
    assert sp.expand(diff.coeff(x, 2)-target2) == 0
    target3 = beta*(Q-S+2*L*R-2*A*L**2)+2*beta*u*(P-R+2*A*L)
    assert sp.expand(diff.coeff(x, 3).subs({B: A, D: 0})-target3) == 0
    print("Substitution through third order passed.")


def schwarzian():
    x, c, d = sp.symbols("x c d")
    for order in (5, 6):
        f = x/(1+c*x)+d*x**order
        deriv = sp.diff(f, x)
        schwarz = deriv.diff(x, 2)/deriv-sp.Rational(3, 2)*(deriv.diff(x)/deriv)**2
        for j in range(order-3):
            assert sp.simplify(schwarz.diff(x, j).subs(x, 0)) == 0
        assert sp.simplify(schwarz.diff(x, order-3).subs(x, 0)-sp.factorial(order)*d) == 0
    print("Schwarzian multiplicities passed.")


def check_third_term():
    mp.mp.dps=52
    for a in [mp.mpf("0.7"), mp.mpf("1.25")]:
        p=mp.mpf("0.25")
        u=-mp.j*2
        beta=mp.j/2
        A=a*a
        b=2
        expected=-2*beta*u*A*b+beta*u**2*A*(6-p*A)
        print('Expected',expected)
        prev=mp.inf
        for t in (240,480,960):
            s=-mp.j*t
            g=mp.log(1+disk_signal(a,t,t+90)/t)
            v=(g-2*beta*A/s-(-beta*A*b+2*beta*u*A)/s**2)*s**3
            print(t,mp.nstr(v,12),mp.nstr(abs(v-expected),8))
            assert abs(v-expected)<prev
            prev=abs(v-expected)
        assert prev<abs(expected)*mp.mpf('0.025')


if __name__ == "__main__":
    disk_integral()
    compare()
    schwarzian()
    check_third_term()
