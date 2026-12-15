"""Symbolic checks for continuation-at-a-specified-wall-point.md."""
import sympy as S


def evolution():
    p, x, y, z, zb, w, q, dz, dw, C, R = S.symbols("p x y z zb w q dz dw C R")
    n = 8
    f = S.symbols("f0:10")  # f[j] represents I**j f at fixed evaluation argument
    coeff = [(-p*(x-z))**j / S.factorial(j) for j in range(n+1)]
    U = sum(coeff[j]*f[j] for j in range(n+1))
    J = sum(coeff[j]*(y-zb)**j/S.factorial(j) for j in range(n+1))
    # Lower limits contribute zero. Truncating after n leaves a top term.
    dU = dz*S.diff(U, z) + dz*sum(
        coeff[j]*(q*(y-zb)**j/S.factorial(j)-p*f[j+1]) for j in range(n+1))
    assert S.expand(dU - q*dz*J + p*dz*coeff[n]*f[n+1]) == 0
    # Derivative of U at a moving zero from the state variation.
    motion = -(C*dz+R*dw)*J
    pt = {x:z, y:w}
    assert motion.subs(pt)+C*dz+R*dw == 0
    assert S.expand(S.diff(motion, x).subs(pt)-p*(w-zb)*(C*dz+R*dw)) == 0
    assert S.diff(motion, y).subs(pt) == 0
    print("Kernel evolution through degree 8 and both endpoint derivatives checked")


def simple_zero():
    # A projection with arbitrary range vector (first entry normalized to 1).
    a, b, c, d = S.symbols("a b c d")
    v = S.Matrix([1,a,b])
    row = S.Matrix([[1-a*c-b*d,c,d]])
    T = v*row
    assert (T*T-T).applyfunc(S.expand) == S.zeros(3)
    t = S.symbols("t")
    P = S.eye(3)-T+t*T
    # d/dt(t*P(t)) = (I+T)P(t), as needed for the integral solution.
    assert ((t*P).diff(t)-(S.eye(3)+T)*P).applyfunc(S.expand) == S.zeros(3)
    print("Projection and the two integral weights checked")


def multiple_zero():
    h, m, H, v, C, D0, d, g = S.symbols("h m H v C D0 d g")
    expr = C*(D0+d*h)+m*H*v**m*(1+S.I*h)**(m-1)*(1+S.I*g*h)
    variation = S.diff(expr, h).subs(h, 0)
    assert S.expand(variation.subs({d: 0, g: 1-m})) == 0
    assert ((g-1).subs(g, 1-m)) == -m
    # All coefficients with j < 2m are covered by alpha just below one.
    for n in range(2, 101):
        alpha = 1-S.Rational(1, 2*n)
        assert 2*n-1 < n*(1+alpha) < 2*n
    print("Multiple-root cancellation before taking real parts checked")


if __name__ == "__main__":
    evolution()
    simple_zero()
    multiple_zero()
