"""Arb certificate for the classical continuous prolate receiver at k=16.

Run after soft-cubic-mfs448-residual.py (the independent trace certificate).
Requires NumPy and python-flint. No extra illumination or scattering solve.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent


def module(name, filename):
    spec = importlib.util.spec_from_file_location(name, HERE / filename)
    result = importlib.util.module_from_spec(spec)
    sys.modules[name] = result
    spec.loader.exec_module(result)
    return result


base = module("cert_beam_ovals", "gaussian-beam-certified-ovals.py")
search = module("search_prolate", "prolate-receiver-ovals.py")
ctx.prec = 160
pi = arb.pi()
c = arb(12)
a = arb(".48")
angle = arb(".1")
order = 128


def pswf():
    """Validate a Legendre approximation using the spectral gap on even functions."""
    guess, raw, _ = search.principal(12, 38)
    mu = arb(float(guess))
    coef = [arb(float(x)) for x in raw]
    norm = sum(x*x for x in coef).sqrt()
    coef = [x/norm for x in coef]
    padded = coef + [arb(0), arb(0)]

    def beta(j):
        return arb(j)/arb(4*j*j-1).sqrt() if j else arb(0)

    residual = []
    for i in range(len(coef)+1):
        n = 2*i
        value = (n*(n+1) + c*c*(beta(n)**2 + beta(n+1)**2)-mu)*padded[i]
        if n:
            value += c*c*beta(n-1)*beta(n)*padded[i-1]
        value += c*c*beta(n+1)*beta(n+2)*padded[i+1]
        residual.append(value)
    # On the even subspace orthogonal to constants, drop the n=0 row/column.
    # n=2 has one offdiagonal. For n>=4, beta_j<=.51 for all couplings.
    assert 6+c*c*(arb(".5")-arb(".51")**2) > 17
    assert 20+c*c*(arb(".5")-2*arb(".51")**2) > 17
    assert mu < 17
    err = arb(2).sqrt()*sum(x*x for x in residual).sqrt()/(17-mu)
    p = [b*(arb(2*i)+arb(".5")).sqrt() for i,b in enumerate(coef)]
    mean = arb(2).sqrt()*coef[0]
    mass_error = arb(2).sqrt()*err
    # The eigenfunction of positive mass has the sign of our approximation.
    assert mean > 1 and err < arb("1e-11")
    print("characteristic value proxy / L2 eigenfunction error", mu, err)
    return p, mean, mass_error, err


def main():
    p, mean, mass_error, eigerr = pswf()
    tw = [arb.legendre_p_root(order, j, weight=True) for j in range(order)]
    nodes, quad = zip(*tw)
    raw = [w*sum(pk*t.legendre_p(2*i) for i,pk in enumerate(p)) for t,w in tw]
    assert all(x>0 for x in raw)
    weights = [v/mean for v in raw]
    assert (sum(weights)-1).contains(0)
    axis = base.radial(angle)
    omega = [axis*acb((1-(a*t)**2).sqrt(),a*t) for t in nodes]

    # On the rho=2 Bernstein ellipse the direction cosine uses the principal
    # square root, analytic since a*5/4<1. Rotation preserves the imaginary
    # vector norm. Legendre |P_n|<=rho^n by the classical Laplace integral.
    tmax, imax = arb(5)/4, arb(3)/4
    imx = a*a*tmax*imax/(1-(a*tmax)**2).sqrt()
    B = sum(abs(pk)*arb(2)**(2*i) for i,pk in enumerate(p))
    M = B*(16*5*(imx**2+(a*imax)**2).sqrt()).exp()
    # Both weights of integration and weights of Gauss have total mass 2.
    # Degree 2N-1 Chebyshev truncation is within 2M*rho^{-(2N-1)}/(rho-1).
    quadrature = 8*M/(arb(2)**(2*order-1))
    error = (2*mass_error + quadrature)/mean
    assert error < arb("1e-10")
    def readings(points):
        return [sum(w*base.radial(-16*((z-focus)*d.conjugate()).real)
                    for w,d in zip(weights,omega)) for z in points]

    # The concentration kernel sinc(c(t-u)) is entire. Replacing it with
    # its even Taylor polynomial through degree 140 costs <=24^142/143!.
    # The resulting double integrals are exact under the Gauss rule.
    scat = arb(0)
    for j,t in enumerate(nodes):
        scat += raw[j]**2
        for l in range(j):
            x = c*(t-nodes[l])
            scat += 2*raw[j]*raw[l]*x.sin()/x
    import math
    Taylor = arb(24)**142 / math.factorial(143)
    # Integral |p|<=sqrt(2), and Gauss absolute mass equals the positive mean.
    amplitude = c/pi*scat
    error_energy = c/pi*(2+mean**2)*Taylor + 2*eigerr
    assert amplitude-error_energy > arb(".99999999")
    print("fraction on waist window", amplitude, "+/-", error_energy)

    outer = base.ExactCurve(("0","0"),"2",((".32",".22"),(".16",".85"),(".045","-.41")))
    inner = base.ExactCurve((".10","-.57"),".66", ((".10","-.45"),(".038","1.1")))
    focus = outer.frame(arb("2.12"))[0]
    h, radius, speed = map(arb, (".49",".80",".84"))
    inner.geometry(2048,h,radius,speed)
    frozen = (HERE / "soft-cubic-mfs448-trial.json").read_bytes()
    digest = "b339cce002e99313765e9a445fd0cf0784c7c845a5ecca45d75afa9c8537036b"
    normalized = frozen.replace(b"\r\n",b"\n")
    assert any(hashlib.sha256(v).hexdigest()==digest for v in
               (frozen, normalized, normalized.replace(b"\n",b"\r\n")))
    trial = json.loads(frozen)
    def vector(name):
        return [acb(float.fromhex(x),float.fromhex(y)) for x,y in trial[name]]
    src, coeff = vector("sources"), vector("coefficients")
    assert max(abs(z-focus).upper() for z in src)<5 and abs(focus-inner.center)+radius<5
    assert sum(map(abs,coeff))<556
    # Exact positive continuous angular density has mass one.
    # Reciprocal error factor from recorded cubic MFS residual/pressure lemma.
    residual = arb("1.263e-14")
    pressure = base.pressure_constant(arb("2.78"),arb("1.50"),arb("2.53"))
    assert pressure < 1900
    approx = abs(sum(v*z for v,z in zip(coeff,readings(src))))
    lower = approx - 556*error - pressure*residual
    n = 2048
    z = [inner.frame(2*j*pi/n)[0] for j in range(n)]
    upper_trace = max(x.abs_upper() for x in readings(z)) + error
    upper_trace += (16*arb(".92")+16**2*speed**2)*(2*pi/n)**2/8
    upper = base.pressure_constant(speed,h,radius)*upper_trace
    print("receiver uniform error, outer lower, inner ceiling, scalar gap",
          error,lower,upper,lower-upper)
    assert lower > arb("28.23") and upper < arb("2.96") and lower-upper > arb("25.27")


if __name__ == "__main__":
    main()
