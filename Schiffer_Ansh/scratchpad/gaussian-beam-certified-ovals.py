"""Certify separation for the two ovals without trusting a scattering solver.

Requires NumPy and python-flint (Arb). The floating-point least-squares fit
only proposes coefficients, which are subsequently treated as exact dyadic
numbers. All tests after the fit use real or complex ball arithmetic.
"""
import importlib.util
from pathlib import Path
import sys

import numpy as np
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("beam_ovals", HERE / "gaussian-beam-nested-ovals.py")
model = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = model
spec.loader.exec_module(model)

ctx.prec = 144
PI = arb.pi()
I = acb(0, 1)
K = 16
SOURCE_COUNT = 192
SAMPLE_COUNT = 4096
RECEIVER_COUNT = 96
KAPPA = 36
STRIP = arb(1)/80


def radial(angle):
    return acb(0, angle).exp()


class ExactCurve:
    def __init__(self, center, radius, terms):
        self.center = acb(*map(arb, center))
        self.radius = arb(radius)
        self.terms = [arb(r)*radial(arb(a)) for r, a in terms]

    def frame(self, angle):
        t = radial(angle)
        point = self.radius*t
        normal_ds = self.radius*t
        for j, a in enumerate(self.terms, 1):
            new = a*t.conjugate()**j
            point += new
            normal_ds -= j*new
        return self.center+point, normal_ds

    def geometry(self, count, h, r, speed):
        # Each real parameter interval is covered, including both endpoints.
        for j in range(count):
            arc = arb((2*j+1)*PI/count, (PI/count).upper())
            point, n = self.frame(arc)
            v = abs(n)
            foot = ((point-self.center)*n.conjugate()).real/v
            assert foot > h and abs(point-self.center) < r and v < speed


def fit():
    v, _ = model.geometry(K)
    n = SOURCE_COUNT
    z = v.frame(model.directions(2*n))[0]
    src = .9*v.frame(model.directions(n))[0]
    dist = K*abs(z[:, None]-src[None, :])
    phi = .25*(1j*model.bessel_real("j0",dist)-model.bessel_real("y0",dist))
    coeff = np.linalg.lstsq(phi,np.exp(1j*K*z.real),rcond=2e-14)[0]
    return [acb(float(x.real),float(x.imag)) for x in coeff]


def beam(focus, nodes, count=RECEIVER_COUNT):
    omega = [radial(2*j*PI/count) for j in range(count)]
    raw = [(KAPPA*(w.real-1)).exp() for w in omega]
    total = sum(raw)
    weights = [r/total for r in raw]
    return [sum(a*radial(-K*((z-focus)*w.conjugate()).real)
                for w, a in zip(omega, weights)) for z in nodes]


def pressure_constant(speed, star, radius):
    # Also bounds the scalar far-field error per parameter RMS trace residual.
    return 2*(2*PI*speed/star)*(arb(1)/4+4*K*K*radius**2).sqrt()


def verify():
    outer = ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41")))
    inner = ExactCurve((".10","-.57"),".66", ((".10","-.45"),(".038","1.1")))
    h_out, radius_out, speed_out = map(arb, ("1.50","2.53","2.78"))
    h_in, radius_in, speed_in = map(arb, (".49",".80",".84"))
    outer.geometry(2048,h_out,radius_out,speed_out)
    inner.geometry(2048,h_in,radius_in,speed_in)
    focus = outer.frame(arb("2.12"))[0]
    coeff = fit()
    src = [arb(".9")*outer.frame(2*j*PI/SOURCE_COUNT)[0] for j in range(SOURCE_COUNT)]
    assert sum(map(abs, coeff)) < 600
    approx = sum(c*b for c,b in zip(coeff,beam(focus,src)))
    print("Normalized outer MFS amplitude",abs(approx),flush=True)

    # Holomorphic residual on the parameter strip. Both z and z# move by
    # at most B. The real source distance is >= (1-.9)*h_out >= .15.
    B = STRIP*(2*STRIP.exp()
               +sum((j*abs(a)*(j*STRIP).exp()) for j,a in enumerate(outer.terms,1)))
    assert B < arb(".036")
    change = K*(2*B+B*B/arb(".15"))
    assert change < arb("1.30") and arb("2.4")-change > 1
    e2 = sum(y*y for y in (arb(2).bessel_j(0),arb(2).bessel_y(0),
                           arb(2).bessel_j(1),arb(2).bessel_y(1)))
    assert e2 < 1
    strip_max = (K*B).exp()+arb(600)/4*(2*change).exp()
    assert strip_max < 3500

    total_squared = arb(0)
    for j in range(SAMPLE_COUNT):
        z, _ = outer.frame(2*j*PI/SAMPLE_COUNT)
        f = radial(K*z.real)
        for a,p in zip(coeff,src):
            kr = K*abs(z-p)
            f -= a*acb(-kr.bessel_y(0),kr.bessel_j(0))/4
        total_squared += abs(f)**2
    sample_rms = (total_squared/SAMPLE_COUNT).sqrt()
    alias = 4*strip_max*(-STRIP*SAMPLE_COUNT/2).exp()/(1-(-STRIP).exp())
    rms = sample_rms+alias
    loss = pressure_constant(speed_out,h_out,radius_out)*rms
    outer_lower = abs(approx)-loss
    print("Sample RMS, Fourier alias allowance, far-field uncertainty",
          sample_rms,alias,loss,flush=True)

    n = 1024
    z_in = [inner.frame(2*j*PI/n)[0] for j in range(n)]
    reported_max = max(b.abs_upper() for b in beam(focus,z_in))
    maximum = reported_max
    # Linear interpolation remainder from the exact unit propagating waves.
    second = K*arb(".92")+K*K*speed_in**2
    maximum += second*(2*PI/n)**2/8
    inner_upper = pressure_constant(speed_in,h_in,radius_in)*maximum
    print("All-phase inner-wall amplitude bound",inner_upper)
    print("Verified outer amplitude lower bound",outer_lower)
    print("Verified difference lower bound",outer_lower-inner_upper)
    assert outer_lower > 24 and inner_upper < 4 and outer_lower-inner_upper > 20

    # Compare the conventional continuous angular Gaussian with a second
    # exact directional sum. On |Im(theta)|<=1 and |x-p|<=5 the unnormalized
    # numerator is bounded as below. Equispaced periodic trapezoidal error is
    # at most 2*M/(exp(count)-1) in angular mean. The positive continuous
    # normalizer is >= exp(-1/2)/(pi*sqrt(kappa)) by its central subarc.
    count = 256
    norm_lower = (-arb(1)/2).exp()/(PI*arb(KAPPA).sqrt())
    strip_amp = (KAPPA*(arb(1).cosh()-1)+K*5*arb(1).sinh()).exp()
    quadrature_error = 4*strip_amp/((arb(count).exp()-1)*norm_lower)
    assert quadrature_error < arb("1e-55")
    # The same bound covers sources and the filled inner wall.
    assert abs(focus)+radius_out < 5 and abs(focus-inner.center)+radius_in < 5
    outer_cont = abs(sum(c*b for c,b in zip(coeff,beam(focus,src,count))))-loss
    outer_cont -= sum(map(abs,coeff))*quadrature_error
    continuous_max = max(b.abs_upper() for b in beam(focus,z_in,count))
    continuous_max += second*(2*PI/n)**2/8 + quadrature_error
    inner_cont = pressure_constant(speed_in,h_in,radius_in)*continuous_max
    print("Continuous Gaussian: outer lower, inner upper, separation",
          outer_cont,inner_cont,outer_cont-inner_cont)
    assert outer_cont > arb("24.56") and inner_cont < arb("3.44")

    # Test the original 96-receiver Gaussian on the class of trial walls with
    # the same weighted trace cap; this independent collision budget is taken
    # from the OUTER field about the INNER center c.
    dist_centers = abs(inner.center-outer.center)
    delta = h_out-dist_centers
    radial_max = radius_out+dist_centers
    outer_pressure_norm = 2*((2*PI*speed_out/delta)
                             *(arb(1)/4+4*K*K*radial_max**2)).sqrt()
    conditional_upper = outer_pressure_norm*maximum*(2*PI*speed_in/h_in).sqrt()
    print("Secondary conditional pressure upper (96 receivers)",conditional_upper)
    assert conditional_upper < 18



if __name__ == "__main__":
    verify()
