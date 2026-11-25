"""Certify the Dirichlet residual of the frozen 448-source trial on the true oval.

Uses python-flint. Floating point is used only to choose a Taylor center whose
distance is subsequently verified, and to decode exact IEEE-754 dyadics.
"""
import hashlib
import json
from pathlib import Path

from flint import acb, acb_poly, arb, ctx


ctx.prec = 336
pi = arb.pi()
iunit = acb(0, 1)
terms = [arb(r)*(iunit*arb(theta)).exp() for r, theta in
         [(".32", ".22"), (".16", ".85"), (".045", "-.41")]]
degree = 30
count = 4096


def point(theta):
    t = (iunit*theta).exp()
    return 2*t + sum(a*t.conjugate()**j for j, a in enumerate(terms, 1))


def fit():
    filename = Path(__file__).with_name("soft-cubic-mfs448-trial.json")
    raw = filename.read_bytes()
    # Git checkouts may translate LF in this ASCII JSON file.
    canonical = raw.replace(b"\r\n", b"\n")
    assert hashlib.sha256(canonical).hexdigest() == "b339cce002e99313765e9a445fd0cf0784c7c845a5ecca45d75afa9c8537036b"
    data = json.loads(raw)
    def values(name):
        return [acb(float.fromhex(x), float.fromhex(y)) for x, y in data[name]]
    return values("sources"), values("coefficients")


def fundamental_taylor(center):
    phi = acb(-center.bessel_y(0), center.bessel_j(0))/4
    derivative = acb(center.bessel_y(1), -center.bessel_j(1))/4
    values = [phi, derivative]
    for j in range(degree-1):
        prev = values[j-1] if j else 0
        values.append(-((j+1)**2*values[j+1]+center*values[j]+prev)
                      /(center*(j+2)*(j+1)))
    return acb_poly(values)


def bounds():
    src, coeff = fit()
    assert len(src) == len(coeff) == 448 and sum(map(abs, coeff)) < 556
    for j, p in enumerate(src):
        assert abs(p-arb(".9")*point(2*pi*j/448)) < arb("1e-12")
    # Support about the origin >1.50 places the contracted sources at least
    # .15 from the exact wall (the star kernel contains B(0,1.50)).
    for j in range(2048):
        theta = arb((2*j+1)*pi/2048, (pi/2048).upper())
        t = (iunit*theta).exp()
        z = point(theta)
        n = 2*t-sum(j*a*t.conjugate()**j for j, a in enumerate(terms, 1))
        assert (z*n.conjugate()).real/abs(n) > arb("1.50")
    # On |Im theta|<=1/32 both the continued z and z# shift by at most B.
    # For a real separation r the two factors, after rotating by their real
    # phases, lie in |v-r|<=B. Their square root product has modulus >=r-B
    # and absolute argument <=asin(B/r), on the physical branch.
    sigma = arb(1)/32
    B = 2*(sigma.exp()-1)+sum(abs(a)*((j*sigma).exp()-1)
                                for j, a in enumerate(terms, 1))
    rmin = arb(".149999999")
    assert B < arb(".089")
    assert 16*(rmin-B)*(1-(B/rmin)**2).sqrt() > arb(".75")
    # |sqrt(P)-r| <= |P-r²|/r since the root has positive real part.
    assert 16*(2*B+B**2/rmin) < 4
    # For t>=2 the squared Euclidean norm of (H0,H0') is decreasing.
    assert sum(y**2 for y in [arb(2).bessel_j(0), arb(2).bessel_y(0),
                               arb(2).bessel_j(1), arb(2).bessel_y(1)]) < 1
    # Along a straight complex segment, the first-order maximum norm grows
    # with exponent at most (1+1/min Re t)*length.
    strip_bound = (16*B).exp()+556*arb(1)/4*((1+arb(1)/arb(".75"))*4).exp()
    assert strip_bound < 2_000_000

    # On a radius-1/2 Taylor disk centered at c>=2, |Phi|<3 by the same ODE.
    # Real evaluation offsets are checked below. The Cauchy tail is uniform.
    max_offset = arb(".063")
    q = 2*max_offset
    tail = 3*q**(degree+1)/(1-q)
    poly = {j: fundamental_taylor(arb(j)/8) for j in range(16, 641)}
    samples = []
    for j in range(count):
        z = point(2*pi*j/count)
        y = (iunit*16*z.real).exp()
        for p, c in zip(src, coeff):
            x = 16*abs(z-p)
            index = round(8*float(x.mid()))
            dx = x-arb(index)/8
            assert abs(dx) < max_offset
            y -= c*poly[index](dx)
        samples.append(y+acb(arb(0, (556*tail).upper()), arb(0, (556*tail).upper())))
    discrete_rms = (sum(abs(v).upper()**2 for v in samples)/count).sqrt()
    spec = [x/count for x in acb.dft(samples)]
    mid = count//2
    rho = (-sigma).exp()
    # Sum both signs, including alias contamination of resolved modes.
    def unresolved(order):
        return 4*strip_bound*mid**order*rho**mid/(1-rho*(1+arb(1)/mid)**order)
    rms = discrete_rms+unresolved(0)
    print("sample RMS",discrete_rms,"true RMS upper",rms.upper())
    limits = []
    for order in range(3):
        values = sum(min(j, count-j)**order*abs(a) for j, a in enumerate(spec))
        sup = values+unresolved(order)
        limits.append(sup)
        print("parameter derivative order",order,"true uniform upper",sup.upper())
    assert rms < arb("2e-14")
    assert limits[0] < arb("1e-12") and limits[1] < arb("2e-9") and limits[2] < arb("4e-6")

    # Apply the outgoing multiplier and real exterior gradient estimates in
    # critical-ray-real-characteristics.md. F_j are derivatives in theta.
    f0, f1, f2 = [a.upper() for a in limits]
    m, M, outer_r, h0 = map(arb, ("1.225", "2.775", "2.53", "1.50"))
    guard = arb(4)
    length = 2*pi*M
    constant_B = (length/h0).sqrt()*(outer_r*f1/m + (arb(".5")+16*outer_r)*f0)
    constant_C = length*outer_r*(f1/m)**2
    weighted_pressure = constant_B+(constant_B**2+constant_C).sqrt()
    pressure_sup = 36*(f2+arb("2.8")*f1)+580*f0+41*weighted_pressure
    # Each first derivative of the fundamental solution on |x|=4 is <2,
    # each bilinear Hessian contraction is <20, since 16|x-y|>23.
    measuring_trace = 2*(length/h0).sqrt()*weighted_pressure+20*length*f0
    energy = (constant_C+(length/h0)*(outer_r*f1/m+(arb(".5")+16*guard)*f0)**2).sqrt()
    wall_trace = pressure_sup+f1/m
    component_gradient = (max(wall_trace.upper(), measuring_trace.upper())
                          + 16**2*guard*energy/(2*pi).sqrt())
    vector_gradient = arb(2).sqrt()*component_gradient
    print("normal error upper", pressure_sup.upper(), "real vector gradient error upper", vector_gradient.upper())
    assert vector_gradient < arb("1e-6")


if __name__ == "__main__":
    bounds()
