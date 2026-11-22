"""Two location-free circumradius certificates from the original 96 native receive nodes."""

import importlib.util
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
SCRATCH = next(p for p in (HERE, *HERE.parents)
               if (p / "gaussian-beam-certified-ovals.py").is_file())
if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
else:
    for p in (HERE, *HERE.parents):
        bundled = p / ".publication" / "beam-validation-deps"
        if bundled.is_dir():
            sys.path.insert(0, str(bundled))
            break
sys.path.insert(0, str(SCRATCH))
from flint import arb


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cert = load("oval_certificate", SCRATCH / "gaussian-beam-certified-ovals.py")


def unit_error(curve, coefficients, sources):
    # This is the 1024-node boundary residual, with the rigorous strip bound
    # from beam-finite-grid-and-hidden-geometries.md, independent of receiver.
    u = arb(1)/32
    shift = arb("2.32")*(u.exp()-1) + arb(".16")*((2*u).exp()-1)
    shift += arb(".045")*((3*u).exp()-1)
    assert shift < arb(".089")
    lower_argument = 16*(arb(".15")-shift)
    hankel_bound = (16*shift).exp()*(2/(cert.PI*lower_argument)).sqrt()
    strip = (16*shift).exp()+sum(map(abs, coefficients))*hankel_bound/4
    assert strip < 520
    count = 1024
    squared = arb(0)
    for j in range(count):
        pt = curve.frame(2*j*cert.PI/count)[0]
        residual = cert.radial(16*pt.real)
        for a, s in zip(coefficients, sources):
            arg = 16*abs(pt-s)
            residual -= a*cert.acb(-arg.bessel_y(0), arg.bessel_j(0))/4
        squared += abs(residual)**2
    rms = (squared/count+2*strip**2/((count*u).exp()-1)).sqrt()
    return rms*cert.pressure_constant(arb("2.78"), arb("1.50"), arb("2.53"))


def projected_guard(z, t, power, step, forward_power):
    # t is positive. The first radial angular mode has already crossed J_0=0.
    # The first zero of J_1 is strictly above z, as certified below.
    modes = 40
    even, odd, variation = arb(0), arb(0), arb(0)
    assert z.bessel_j(0) < 0 and z.bessel_j(1) > 0
    for l in range(modes):
        j, y = z.bessel_j(l), z.bessel_y(l)
        metric = t-y/j
        assert metric > 0
        factor = (1+(l>0))/metric
        if l % 2:
            odd += factor
        else:
            even += factor
        kernel = 1-(step*l).cos()
        if power is not None:
            kernel -= (1-(power*step*l).cos())/(power**2-1)
            kernel += (1-(step*l).cos())/(power**2-1)
        variation += factor*kernel**2
    max_kernel = arb(2) if power is None else 2+arb(4)/(power**2-1)
    # J_l <= (z/2)^l/l!, |Y_l| is increasing with order from 40 onward.
    assert z.bessel_y(modes) < z.bessel_y(modes-1) < -1
    tail = 2*(z/2)**modes/arb.fac_ui(modes)/(1-z/(2*(modes+1)))
    weight = even.max(odd)+tail
    variation += max_kernel**2*tail
    budget = (t+(1+t*t).sqrt())*forward_power/2
    norm = (weight.sqrt()+(weight+4*budget).sqrt())/2
    return norm*variation.sqrt()


def simple_guard(z, t):
    count = 40
    a = arb(0)
    for l in range(count):
        j, y = z.bessel_j(l), z.bessel_y(l)
        assert j > 0 and t-y/j > 0
        a += (1+(l>0))/(t-y/j)
    assert z.bessel_y(count) < z.bessel_y(count-1) < -1
    a += 2*(z/2)**count/arb.fac_ui(count)/(1-z/(2*(count+1)))
    return 4*(1+t*t).sqrt()*a


def star_intensity_guard(z):
    width, thickness = arb(14), arb(".42")
    panels = 1024
    mean = arb(0)
    for j in range(panels):
        u = arb((arb(j)+arb(".5"))/panels, (arb(".5")/panels).upper())
        r = z+width*u
        first = 6*u*(u-1)/width
        second = (12*u-6)/width**2
        mean += r*((second+first/r)**2+2*first**2)
    forcing = (2*cert.PI*width*mean/panels).sqrt()
    ell = 2*z+width
    measure = thickness*(z+thickness/2)
    annulus = 2*(2*ell**2+arb(".25")).sqrt()*forcing+(2*cert.PI*measure).sqrt()
    outer = z+thickness
    count = 80
    assert outer.bessel_y(count) < outer.bessel_y(count-1) < -1
    ratio = 2*count/outer-1
    tail = 2/(measure*outer.bessel_y(count)**2*(1-1/ratio**2))
    slots = [tail for _ in range(96)]
    for n in range(count):
        inverse = 1/(measure*(outer.bessel_j(n)**2+outer.bessel_y(n)**2))
        slots[n % 96] += inverse
        if n:
            slots[-n % 96] += inverse
    paired = arb(0)
    for r in range(48):
        paired = paired.max((slots[r]*slots[r+48]).sqrt())
    return 16*annulus**2*paired/(2*cert.PI)


def main():
    outer = cert.ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41")))
    outer.geometry(2048, arb("1.50"), arb("2.53"), arb("2.78"))
    fitted = cert.fit()
    sources = [arb(".9")*outer.frame(2*j*cert.PI/len(fitted))[0]
               for j in range(len(fitted))]
    assert sum(map(abs, fitted)) < 600
    error = unit_error(outer, fitted, sources)
    assert error < arb(".139")

    step = 2*cert.PI/96
    omega = [cert.radial(j*step) for j in range(96)]
    y = [sum(a*cert.radial(-16*((s*w.conjugate()).real))
             for a, s in zip(fitted, sources)) for w in omega]
    focus = outer.frame(arb("2.12"))[0]
    fejer = []
    for j, w in enumerate(omega):
        if j == 0:
            kernel = arb(48)
        elif j % 2 == 0:
            kernel = arb(0)
        else:
            kernel = 1/(48*(j*step/2).sin()**2)
        fejer.append((36*(w.real-1)).exp()*kernel)
    scale = sum(fejer)
    scalar = sum(a/scale*cert.radial(16*((focus*w.conjugate()).real))*v
                 for a, w, v in zip(fejer, omega, y))
    guard = simple_guard(arb("2.4048"), arb(80000))
    assert abs(scalar)-error > arb("64.95") and guard < 59
    print("Fejer-Gaussian true lower and one-channel guard upper:", abs(scalar)-error, guard)

    # Phaseless input suffices. The optical theorem bounds the angular
    # coefficient norm by a quarter of the forward sample magnitude.
    b2 = (abs(y[0])+error)/4
    floor = (abs(y[0])-abs(y[48])-2*error)/8
    def adjacent_upper(j):
        return (abs(y[j])+abs(y[48+j])+abs(y[-j])+abs(y[48-j])+4*error)/16
    measured = floor-adjacent_upper(1)
    predicted = projected_guard(arb("3.8317059"), arb(15000000), None, step, b2)
    assert measured > arb("3.54") and predicted < arb("2.66")
    print("Uniform per-channel measurement error:", error)
    print("Six-point curvature lower and possible guard upper:", measured, predicted)

    # A four-step correction cancels the second angular Taylor term.
    # This affects two extra antipodal pairs, within the same 96 samples.
    m = 4
    measured_fourth = floor-(m*m*adjacent_upper(1)+adjacent_upper(m))/(m*m-1)
    z = arb("3.83170597")
    t = arb("5200000000")
    predicted_fourth = projected_guard(z, t, m, step, b2)
    assert measured_fourth > arb("2.6357") and predicted_fourth < arb("1.905")
    print("Ten-point fourth-difference lower and possible guard upper:",
          measured_fourth, predicted_fourth)

    # In the stated far-field normalization, this is additional uniform
    # complex sample noise, on top of the rigorous numerical PDE residual.
    six_noise = arb("1.6")
    six_noisy = projected_guard(arb("3.8317059"), arb(15000000), None, step, b2+six_noise/4)
    assert measured-six_noise/2 > six_noisy
    ten_noise = arb("1.2")
    ten_noisy = projected_guard(z, t, m, step, b2+ten_noise/4)
    assert measured_fourth-ten_noise*m**2/(2*(m**2-1)) > ten_noisy
    print("Certified additional uniform sample errors:", six_noise, ten_noise)

    mean_magnitude = sum(map(abs, y))/96
    fit_intensity = abs(sum((-1)**j*abs(value)**2 for j, value in enumerate(y))/96)
    intensity = fit_intensity-2*error*mean_magnitude-error**2
    star_bound = star_intensity_guard(arb("15.3"))
    print("Alternating intensity lower and star-shaped guard upper:", intensity, star_bound)
    assert intensity > 80 and star_bound < 71


if __name__ == "__main__":
    main()
