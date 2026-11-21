"""Exact upper bounds for the 3D soft single-column enclosing-ball test."""
from fractions import Fraction as F
from math import factorial, comb, isqrt

pi_lo, pi_hi = F(31415926, 10**7), F(31415927, 10**7)
alpha_lo, alpha_hi = F("4.49340"), F("4.49342")
beta_lo, beta_hi = F("5.76344"), F("5.76348")


def sqrt_up(x, scale=10**9):
    return F(1 + isqrt(x.numerator * scale**2 // x.denominator), scale)


def spectral_values(z):
    # j1(z)/z and j1'(z) via weighted integrals of cos(zt).
    cos_terms = [(-1)**i * z**(2*i) / factorial(2*i) for i in range(15)]
    v = sum(x / ((2*i+1)*(2*i+3)) for i, x in enumerate(cos_terms))
    d = sum(x / (2*i+3) for i, x in enumerate(cos_terms))
    return v, d


def check_roots():
    # j2 = j1/z - j1' by the spherical recurrence.
    err = F(6)**30 / factorial(30)
    for z, sign in [(alpha_lo, 1), (alpha_hi, -1)]:
        v, _ = spectral_values(z)
        assert sign*v > err
    for z, sign in [(beta_lo, 1), (beta_hi, -1)]:
        v, d = spectral_values(z)
        assert sign * (v-d) > 2*err


def lower_radial_squares(radial_count):
    # The two analytic functions have derivative bounds 1/8 and 1/4.
    # Round their lower squared values outwards once per radial cell.
    mid_alpha = (alpha_lo+alpha_hi)/2
    dz = alpha_hi/(2*radial_count) + (alpha_hi-alpha_lo)/2
    err = F(5)**30 / factorial(30)
    factor = 3 * (1+alpha_lo**2) * alpha_lo**2 / (2*pi_hi)
    fixed = 10**7
    for i in range(radial_count):
        v, d = spectral_values(mid_alpha*(2*i+1)/(2*radial_count))
        v_min = max(F(0), abs(v) - dz/8 - err)
        d_min = max(F(0), abs(d) - dz/4 - err)
        yield int(fixed*factor*v_min**2), int(fixed*factor*d_min**2)


def bound_volume(eta, sigma, radial_count=300, angle_count=220):
    # For t=|q dot x/r| uniform on [0,1], bound (1-H/sigma)_+
    # where H = y'^2(1-t^2)+(y/r)^2(1+t^2).
    total = 0
    unit = 10**7 * angle_count**2
    mass = sigma * unit
    for i, (v2, d2) in enumerate(lower_radial_squares(radial_count)):
        row = 0
        for j in range(angle_count):
            lower = d2*(angle_count**2-(j+1)**2) + v2*(angle_count**2+j**2)
            row += max(0, mass-lower)
        total += ((i+1)**3-i**3)*row
    deficit = F(4,3)*pi_hi*total/(mass*radial_count**3*angle_count)
    return deficit + 2*beta_hi**2*eta/sigma


def forcing(k):
    # Exact polynomial for |k h_l^(1)(k)|^2, decreasing as k increases.
    cutoff = 18
    total = F(0)
    for l in range(cutoff):
        sq = sum(F(comb(2*m,m)*factorial(l+m), factorial(l-m)) / (2*k)**(2*m)
                 for m in range(l+1))
        total += (2*l+1)/sq
    odd_product = factorial(2*cutoff)//(2**cutoff*factorial(cutoff))
    first = (2*cutoff+1)*k**(2*cutoff)/odd_product**2
    ratio = F(2*cutoff+3, 2*cutoff+1)*(k/(2*cutoff+1))**2
    return 4*pi_hi*(total+first/(1-ratio))


def tal_bound(k, rad, mass):
    z = k * rad
    assert z < pi_lo
    def sinc(x, terms):
        return sum((-1)**i * x**(2*i)/factorial(2*i+1) for i in range(terms))
    base = sinc(z,10)
    assert base > 0
    bins = 80
    normSq = sum(F((i+1)**3-i**3, bins**3) * sinc(z*i/bins,9)**2
                 for i in range(bins))
    return 2*sqrt_up(mass*normSq)/base


def certify(k, cost, flux_cap=None, radial=False, rearranged=False, sharp=False):
    eta = (k**2-alpha_lo**2)/(beta_lo**2-k**2)
    m = (bound_volume(eta, F(9,2), 650, 450) if sharp else
         min(bound_volume(eta, sigma) for sigma in (2,3,4,5)))
    # |Q| <= m. The first Dirichlet eigenvalue of Q is at least that
    # of the ball of this volume, also for a nonsmooth or disconnected Q.
    rw = 10**5
    low, high = 0, rw
    while low+1 < high:
        mid = (low+high)//2
        if F(4,3)*pi_lo*F(mid,rw)**3 >= m:
            high = mid
        else:
            low = mid
    rad = F(high,rw)
    assert F(4,3)*pi_lo*rad**3 >= m
    denominator = 1-(k*rad/pi_lo)**2
    assert denominator > 0
    l2 = 2*sqrt_up(m)/denominator
    flux = forcing(k)/4 if flux_cap is None else min(flux_cap, forcing(k)/4)
    if rearranged:
        l2 = min(l2, tal_bound(k,rad,m))
    energy = k**2*l2**2 + flux
    inverse_A = sqrt_up(2*pi_hi/3)/alpha_lo
    coefficient = (sqrt_up(2*(beta_hi**2+alpha_hi**2)) if radial else
                   sqrt_up(F(2))*(beta_hi+sqrt_up(2+alpha_hi**2)))
    if sharp:
        coefficient = sqrt_up(F(22,10)*(beta_hi**2+8))
    upper = inverse_A*sqrt_up(eta)*(coefficient
                                     *sqrt_up(energy) + 2*alpha_hi*l2)
    lower = 4*pi_lo*(F(2,3)-cost-(k-alpha_lo)**2/3)
    print("kR",float(k),"volume <",round(float(m),6),"boundary test:",
          round(float(upper),6),"<",round(float(lower),6))
    assert upper < lower


if __name__ == "__main__":
    check_roots()
    certify(F("4.500"), sqrt_up(F(8,75)))
    certify(F("4.505"), F("0.218"))
    certify(F("4.509"), F("0.218"), F(13))
    certify(F("4.515"), F("0.218"), F(13), True)
    certify(F("4.518"), F("0.218"), F(13), True, True)

    certify(F('4.520'), F('0.218'), F(13), True, True, True)
