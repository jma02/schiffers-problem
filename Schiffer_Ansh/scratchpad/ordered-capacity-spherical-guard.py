"""Certify the two cone inequalities on a static spherical comparison guard."""
from pathlib import Path
import os
import sys

try:
    from flint import arb, acb, ctx
except ImportError:
    here = Path(__file__).resolve().parent
    scratch = next(p for p in (here, *here.parents) if (p / "gaussian-beam-nested-ovals.py").is_file())
    sys.path.insert(0, os.environ.get("SCHIFFER_FLINT", str(scratch.parent / ".publication/beam-validation-deps")))
    from flint import arb, acb, ctx


def certified_guard():
    ctx.prec = 160
    t = arb("0.2001")
    H = t.tan() / t
    ii = acb(0, 1)
    g0 = (-ii * t).exp()
    b1 = 3 * ii * t / (1 - ii * t)
    b2 = -(5 * t**2 / 3) / (1 - ii * t - t**2 / 3)
    g1, g2 = g0 * b1, g0 * b2
    # Absolute forcing tail in orders l>=3. The successive-term ratio
    # at l>=3 is at most (9/7)*t/7.
    tail = (7 * t**3 / 15) / (1 - 9 * t / 49)
    imag_loss = abs(g1.real) + abs(g1.imag) + abs(g2.real) + abs(g2.imag) + arb(2).sqrt() * tail
    G = ((t.cos() + abs(g1.real) + abs(g2.real) + tail)**2
         + (t.sin() + abs(g1.imag) + abs(g2.imag) + tail)**2).sqrt()
    assert (arb.pi()**2 / 4 - 1).sqrt() < arb("1.212")
    results = []
    # u is the mean, divided by H, of the nonnegative sphere trace P_J(1).
    for j in range(1024):
        lower = arb(j) / 1024
        upper = arb(j + 1) / 1024
        vl = t * H * lower
        vh = t * H * upper
        a = ((1 + vl)*t.cos() + (vl - 1)*t.sin()) / (1 + vh**2)
        phinorm = 1 + vh / (1 + vh**2).sqrt()
        highnorm = t**2 * H * (min(arb(".5"), upper.sqrt(), key=float)
                              + (arb("1.212") + arb("1.8") * t) * upper.sqrt())
        assert phinorm * highnorm < 1
        source = phinorm * G / (1 - phinorm * highnorm)
        mean = (abs(b1) * vh * (1-lower)
                + (abs(b2) + tail)*min(vh, t*H-vl, key=float)) / (1+vl**2).sqrt()
        loss = imag_loss + arb(2).sqrt() * (mean + phinorm * highnorm * source)
        results.append(float((a - loss).lower()))
    print("guard kS =", float(t))
    print("minimum lower bound for Re(source) ± Im(source) =", min(results))
    print("certified multiplicative capacity coefficient >", ".00030")
    assert min(results) > .0174
    assert arb(".0174")**2 > arb(".00030")


def backscatter_counterexample():
    """At the back pole, the first variation of the centered real quadrature is negative."""
    t = arb(".22768")
    i = acb(0, 1)
    h = [-i*(i*t).exp()/t, -(i*t).exp()*(1+i/t)/t]
    for l in range(1, 16):
        h.append((2*l+1)*h[-1]/t-h[-2])
    q = sum(-i*(2*l+1)*(-i)**l/(t*hl) for l,hl in enumerate(h))
    leading = arb(35)*t**17
    for odd in range(1,34,2):
        leading /= odd
    tail = leading/(1-t)
    exact_real = (q*q).real + arb(0,2*abs(q)*tail+tail**2)
    print("centered sphere, kR=.22768, Re[R q_d(-d)]^2 in",exact_real)
    assert exact_real < arb("-.0000051")


def rayleigh_remainder():
    """Uniform Cauchy bound for the analytic transmission source near zero."""
    r = arb(".3")
    # Sum (2l+1)/(2l-1)^6 for l>=2 by an integral at step two.
    squared_remainder_tail = arb("4.77")**2 * 5/3 * (arb(3)**-5 + arb(3)**-4/8)
    assert squared_remainder_tail < arb(".22")
    remainder_norm = (3/(1-r)**2 + squared_remainder_tail*r**2).sqrt()
    assert remainder_norm < arb("2.5")
    contraction = (r + arb("1.712")*r**2 + arb("2.5")*r**3)/(1-r**2/2)
    term = arb(1)
    forcing = term
    for l in range(1, 6):
        term *= arb(2*l+1)*r/((2*l-1)*(2*l-1-r))
        forcing += term
    ratio = arb(13)*r/(11*(11-r))
    forcing = r.exp()*(forcing + term*ratio/(1-ratio))
    source = forcing/(1-contraction)
    assert source < arb("7.7")
    x = arb(".05")
    c3 = arb("7.7")/(r**3*(1-(x/r)**2))
    c4 = c3/r
    leading = arb(61)/3
    finite = leading + (2*c4+8*c3)*x**2 + c3**2*x**4
    assert finite < 32
    print("analytic guard source bound on |t|=.3:", source)
    print("sharp universal leading quadratic coefficient:", leading)
    print("uniform quadratic coefficient for kR<=.05:", finite)


if __name__ == "__main__":
    certified_guard()
    backscatter_counterexample()
    rayleigh_remainder()
