"""Checks for paired-continuation-by-selecting-scales.md.
The asymptotic estimates and the common-scale argument are analytical.
"""
import math
import sympy as S


def cost():
    a, b, c, D, W, u, v, x, y = S.symbols("a b c D W u v x y", real=True)
    J = S.Matrix([[a, -b], [b, a]])
    vel = S.Matrix([x, y])
    target = S.Matrix([u, v])
    g2 = 1 + a*a + b*b
    diff = J*vel - target
    direct = (diff.dot(diff)+vel.dot(vel))/4 + (c*W+D*D)/g2
    shifted = vel - J.T*target/g2
    completed = g2*shifted.dot(shifted)/4 + (target.dot(target)/4+c*W+D*D)/g2
    assert S.cancel(direct - completed) == 0
    t = S.symbols("t", positive=True)
    r = S.Function("r")(t)
    f = S.exp(-t)
    G = S.sqrt(r*f)
    assert S.simplify(f.diff(t)/r + f/r) == 0
    assert S.simplify((G.diff(t)/r)**2/(f/r) - (r.diff(t)/r-1)**2/4) == 0
    assert 8*S.Rational(1, 64) < 1
    print("Cost, weight derivatives, and absorption checked")


def finite_example():
    # Work with logs of h*n_j so that even large frequency ratios are safe.
    for J in range(4, 401):
        c = lambda j: 1/(j*j*math.log(j))
        for frac in (0, 0.25, 0.9, 0.99999):
            s = (J*J + frac*(2*J+1))*math.log(2)
            derivative = 0.0
            decrease = 0.0
            for j in range(2, 3*J+1):
                log_x = j*j*math.log(2)-s
                if log_x > 7:
                    decrease += c(j)
                    continue
                z = math.exp(log_x)
                derivative += c(j)*z*math.exp(-z)
                decrease -= c(j)*math.expm1(-z)
            assert derivative*s*math.log(s) < 6
            assert 0.05 < decrease*math.sqrt(s)*math.log(s) < 5
            assert c(J+1)*s*math.log(s)/math.e > 0.1
    print("Finite outer series bounds checked in 1,588 cases")


if __name__ == "__main__":
    cost()
    finite_example()
