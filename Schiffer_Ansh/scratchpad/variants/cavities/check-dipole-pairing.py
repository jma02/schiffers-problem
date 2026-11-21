"""Independently compare the original and simplified vector weights."""
import importlib.util
from pathlib import Path
from fractions import Fraction as F
from math import factorial

helper_name = "soft_ball_dipole_certificate.py"
certificate = next((parent / helper_name for parent in Path(__file__).resolve().parents
                    if (parent / helper_name).is_file()), None)
if certificate is None:
    raise FileNotFoundError(f"Could not locate {helper_name} next to this script or in a parent")
spec = importlib.util.spec_from_file_location("dipole_reference", certificate)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

def improved_radial_bound():
    a, b = F("1.065"), F("10.15")
    count = 1600
    mid_alpha = (ref.alpha_lo + ref.alpha_hi)/2
    dz = ref.alpha_hi/(2*count)+(ref.alpha_hi-ref.alpha_lo)/2
    ev = dz/8 + F(5)**30/factorial(30)
    ed = dz/4 + F(5)**30/factorial(30)
    for i in range(count):
        low, high = F(i,count), F(i+1,count)
        v, d = ref.spectral_values(mid_alpha*(low+high)/2)
        lhs = high**2*((abs(d-v)+ed+ev)**2
                       + ref.alpha_hi**2*high**2*(abs(v)+ev)**2)
        rhs = (a*max(F(0),abs(d)-ed)**2
               + (a+b*low**2)*max(F(0),abs(v)-ev)**2)
        assert lhs <= rhs, (i, float(lhs-rhs))
    return a, b

def certify_talenti():
    k = F("4.520")
    eta = (k*k-ref.alpha_lo**2)/(ref.beta_lo**2-k*k)
    # Rounding a rational sigma into an integer grid avoids Fraction loops
    # in the angular sum.  sigma=9/2 here.
    n, m, sigma = 1000, 700, F(9,2)
    scale, total = 10**7*m**2, 0
    for i,(v,d) in enumerate(ref.lower_radial_squares(n)):
        row = sum(max(0, 9*scale-2*(d*(m**2-(j+1)**2)+v*(m**2+j**2)))
                  for j in range(m))
        total += ((i+1)**3-i**3)*row
    measure = F(4,3)*ref.pi_hi*total/(9*scale*n**3*m)+2*ref.beta_hi**2*eta/sigma
    # Bound the Talenti radial comparison at a rational upper ball radius.
    R = F("0.487")
    assert 4*ref.pi_lo*R**3/3 >= measure, float(measure)
    x = k*R
    def sin_approx(z):
        return sum((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(19))
    lower = sin_approx(x)-x**39/factorial(39)
    lower_twice = sin_approx(2*x)-(2*x)**39/factorial(39)
    assert lower > 0 and x < ref.pi_lo
    norm2 = 16*ref.pi_hi*R**2*(R/2-lower_twice/(4*k))/lower**2
    a, b = improved_radial_bound()
    coef = ref.sqrt_up(2*(a*ref.beta_hi**2+b))
    factor = ref.sqrt_up(2*ref.pi_hi/3)*ref.sqrt_up(eta)/ref.alpha_lo
    upper = factor*(coef*ref.sqrt_up(k*k*norm2+13)
                    +2*ref.alpha_hi*ref.sqrt_up(norm2))
    target = 4*ref.pi_lo*(F(2,3)-F("0.218")-(k-ref.alpha_lo)**2/3)
    print("Talenti",*[round(float(z),8) for z in (measure, R, norm2, upper, target)])
    assert upper < target

def run(k):
    eta = (k*k-ref.alpha_lo**2)/(ref.beta_lo**2-k*k)
    volume = min(ref.bound_volume(eta, s, 300, 220) for s in range(2,8))
    lo, hi = 0, 100000
    while lo+1 < hi:
        mid = (lo+hi)//2
        if 4*ref.pi_lo*F(mid,100000)**3 >= 3*volume:
            hi = mid
        else:
            lo = mid
    rad = F(hi,100000)
    assert 4*ref.pi_lo*rad**3 >= 3*volume
    denominator = 1-(k*rad/ref.pi_lo)**2
    assert denominator>0
    mass = 2*ref.sqrt_up(volume)/denominator
    energy = k*k*mass**2+13
    prefactor = ref.sqrt_up(2*ref.pi_hi/3)*ref.sqrt_up(eta)/ref.alpha_lo
    lower = 4*ref.pi_lo*(F(2,3)-F("0.218")-(k-ref.alpha_lo)**2/3)
    coefficients = [
        ref.sqrt_up(F(2))*(ref.beta_hi+ref.sqrt_up(2+ref.alpha_hi**2)),
        ref.sqrt_up(2*(ref.beta_hi**2+ref.alpha_hi**2)),
    ]
    upper = [prefactor*(c*ref.sqrt_up(energy)+2*ref.alpha_hi*mass)
             for c in coefficients]
    print(float(k),*[round(float(x),7) for x in (volume, *upper, lower)])
    return upper, lower

if __name__ == "__main__":
    ref.check_roots()
    for arg in ["4.509","4.512","4.513","4.514","4.515","4.52"]:
        bounds, target = run(F(arg))
        if arg == "4.509":
            assert bounds[0] < target
        if arg in ("4.509", "4.512", "4.515"):
            assert bounds[1] < target
    certify_talenti()
