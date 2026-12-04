"""Majorize perturbations of the one-dimensional axial Dirichlet return.

This script handles the physical exterior and integrated residual errors only.
It does not certify that a proposed polynomial has the assumed residual.
"""
from pathlib import Path
import sys

try:
    from flint import arb, ctx
except ModuleNotFoundError:
    for path in Path(__file__).resolve().parents:
        deps = path / ".publication" / "beam-validation-deps"
        if deps.is_dir():
            sys.path.insert(0, str(deps))
            break
    from flint import arb, ctx

ctx.prec = 120
k = arb(67) / 10
b = arb(3) / 50
R = 1 + 2*b


def f(w):
    return w + b*w**4 + b/w**2


def fp(w):
    return 1 + 4*b*w**3 - 2*b/w**3


def positive_series(x):
    # S(z) = sum z^j/(j!(j+1)!) and its derivative.
    assert 0 <= x and x < 75
    s = arb(1)
    ds = arb(1)/2
    coefficient = arb(1)
    derivative = arb(1)/2
    for j in range(1, 33):
        coefficient = coefficient*x/(j*(j+1))
        derivative = derivative*x/(j*(j+2))
        s += coefficient
        ds += derivative
    # The next term and all later ones are dominated by the last term.
    assert x/(33*34) < arb(1)/2
    return s+coefficient, ds+derivative


def verify(steps=256):
    wc = (4*b/(1+(1+32*b*b).sqrt())).root(3)
    w = [1-(1-wc)*j/steps for j in range(steps+1)]
    a, z = [f(t) for t in w], [f(1/t) for t in w]
    e0, e1 = arb(1)/10**8, arb(1)/10**6
    residual, residual_derivative = arb(1)/10**7, arb(1)/100
    e = []
    ed = []
    for i in range(steps):
        ai, zi = a[i+1], z[i+1]
        ap = fp(w[i])
        zp = fp(1/w[i+1])/w[i+1]**2
        length = zi-ai
        edge = k*k*length/4
        value = residual+e0*(1+2*((k*length/2).cosh()-1))
        derivative = residual_derivative+zp*e1
        derivative += e0*(zp*edge+k*(zp+ap)*(k*length/2).sinh())
        for j in range(i+1):
            da = a[j]-a[j+1]
            left, right = a[j+1], a[j]
            x = k*k/4*(zi-left)*(right-ai)
            s, ds = positive_series(x)
            kernel = edge*s
            dx = k*k/4*(zp*(right-ai)+(zi-left)*ap)
            dk = k*k/4*(zp+ap)*s+edge*dx*ds
            if j < i:
                value += da*kernel*e[j]
                derivative += da*dk*e[j]
            else:
                assert da*kernel < 1
                bound = (value/(1-da*kernel)).upper()
                e.append(bound)
                derivative += (da*dk+ap*edge)*bound
                ed.append(derivative.upper())
    err = max(e)
    slope = max(ed)
    print("external upper bounds |g-p|, |g'-p'|", e0, e1)
    print("required residual upper bounds value, derivative",
          residual, residual_derivative)
    print("maximum induced error in g, d_w g", err, slope)
    print("endpoint induced error in g, d_w g", e[-1], ed[-1])
    assert slope < 2


if __name__ == "__main__":
    verify()
