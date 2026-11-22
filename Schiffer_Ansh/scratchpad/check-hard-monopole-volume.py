"""Reproduce the explicit three-dimensional Neumann monopole estimates."""
from pathlib import Path
import os
import sys

try:
    from flint import acb, arb, ctx
except ImportError:
    folder = Path(__file__).resolve().parent
    roots = (folder, *folder.parents)
    scratch = next(p for p in roots if (p / "gaussian-beam-nested-ovals.py").is_file())
    sys.path.insert(0, os.environ.get("SCHIFFER_FLINT", str(scratch.parent / ".publication/beam-validation-deps")))
    from flint import acb, arb, ctx


def hard_monopole(t, a):
    z = t*a
    i = acb(0, 1)
    # j_0'(z)/h_0'(z)=j_1(z)/h_1(z).
    return (i/t)*(z.cos()*z-z.sin())/((z+i)*(i*z).exp())


def hard_backscatter_density():
    """Bound the true pointwise reciprocal Hadamard density on a hard sphere."""
    t = arb(".5")
    i = acb(0, 1)
    h0 = -i*(i*t).exp()/t
    h1 = -(i*t).exp()*(t+i)/t**2
    coefficients = [i/(t**2*(-h1))]
    prev, current = h0, h1
    for l in range(1, 13):
        hp = prev-(l+1)*current/t
        coefficients.append((2*l+1)*i**(l+1)/(t**2*hp))
        prev, current = current, (2*l+1)*current/t-prev
    # For l>=13, |c_l| <= 2 t^l/l!. Both value and derivative tails
    # are bounded using |P_l'| <= l(l+1)/2 and successive ratio <1/20.
    import math
    tail = 2*t**13/math.factorial(13)/(1-arb(1)/20)
    dtail = tail*13*14/2
    error = lambda value: acb(arb(0,value),arb(0,value))
    bounds = []
    for n in range(512):
        s = arb(2*n+1-512)/512+arb(0,arb(1)/512)
        p, dp = arb(1), arb(0)
        v, dv = coefficients[0], acb(0)
        pp, ddp = arb(0), arb(0)
        for l in range(1,13):
            pp, p, ddp, dp = (p,((2*l-1)*s*p-(l-1)*pp)/l,
                              dp,((2*l-1)*(p+s*dp)-(l-1)*ddp)/l)
            v += coefficients[l]*p
            dv += coefficients[l]*dp
        v += error(tail)
        dv += error(dtail)
        value = (v*v-(1-s*s)*dv*dv/t**2).real
        bounds.append(float(value.lower()))
    print("kR=.5 physical real backscatter density lower in units k^2:",min(bounds))
    assert min(bounds) > 0


def main():
    ctx.prec = 160
    r = arb(".3")
    true_norm = arb("3.45")/(1-r-4*r**2/arb.pi()**2)
    scattered_norm = true_norm+r.exp()
    evaluation = (2*r).exp()+scattered_norm*arb(5).sqrt()/3*(3*r).exp()/(2-r.exp())
    assert true_norm < arb("5.21")
    assert scattered_norm < arb("6.57")
    assert evaluation < arb(21)
    assert (1+arb(".534334"))/arb(1).sin() < arb("1.824")
    assert (240+arb(2)/3)/(1-arb(2)/3*arb(".05")**2) < 242
    print("complex field bound on double-radius sphere:", evaluation)
    i = acb(0, 1)
    for t, a in ((arb(".05"), arb(".99")), (arb(".625"), arb(".5"))):
        moment = 4*arb.pi()*(1-i*t)*(i*t).exp()*(hard_monopole(t,a)-hard_monopole(t,arb(1)))/t**2
        volume = 4*arb.pi()*(1-a**3)/3
        ratio = moment.real/volume
        print("kR =",float(t)," a/R =",float(a)," measured volume ratio =",ratio)
        assert ratio > arb(".00532") and ratio < arb("1.824")
    # The pole and equator signs of the leading real calibrated shape weight.
    for s,expected in ((arb(1),arb(1)), (arb(0),-arb(5)/4)):
        assert 1-arb(9)/4*(1-s**2) == expected
    hard_backscatter_density()


if __name__ == "__main__":
    main()
