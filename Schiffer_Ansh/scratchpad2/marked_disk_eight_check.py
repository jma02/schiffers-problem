"""Certify disk barrier circles and the finite thickness tolerance at k=8.

Uses python-flint ball arithmetic. Frequency interpolation bounds each
subinterval between the exact midpoint and its two exact endpoints.
"""

from functools import lru_cache
from math import ceil, factorial
from flint import acb, arb, ctx


CUTOFF = 37
PHASES = (acb(1), acb(0, 1), acb(-1), acb(0, -1))


def hankels(z):
    result = [acb(z.bessel_j(n), z.bessel_y(n)) for n in (0, 1)]
    for n in range(1, CUTOFF - 1):
        result.append(2 * n / z * result[-1] - result[-2])
    return result


@lru_cache(None)
def coefficients(k_num, k_den):
    k = arb(k_num) / k_den
    h = hankels(k)
    return [(1 + (n != 0)) * PHASES[n % 4] * k.bessel_j(n) / h[n]
            for n in range(CUTOFF)]


@lru_cache(None)
def angle_values(index, depth):
    half = arb.pi() / (2 ** (depth + 1))
    theta = (2 * index + 1) * half
    c = theta.cos()
    values = [arb(1), c]
    for n in range(2, CUTOFF):
        values.append(2 * c * values[-1] - values[-2])
    return half, c, values


def circle(k, r, terms, margin):
    z = k * r
    slope = z + sum(n * abs(a) for n, a in enumerate(terms))
    leaves = 0
    stack = [(0, 0)]
    while stack:
        i, depth = stack.pop()
        half, c, values = angle_values(i, depth)
        u = acb(0, z * c).exp() - sum(a * v for a, v in zip(terms, values))
        if abs(u) - half * slope > margin:
            leaves += 1
        else:
            assert depth < 20, (float(k), float(r), i, depth, margin)
            stack.extend([(2*i, depth+1), (2*i+1, depth+1)])
    return leaves


def main():
    ctx.prec = 192
    k0, k1 = arb(7989)/1000, arb(8011)/1000
    half_band = arb(11)/1000
    s = k1 / 2
    tail = 2 * s**CUTOFF / factorial(CUTOFF) / (1 - s / (CUTOFF + 1))
    assert tail < arb("1e-20")
    # |J_n'| <= 1 by the integer-order integral; Sonine supplies the tail.
    bounds = [min(abs(arb(8).bessel_j(n)) + half_band,
                  s**n / factorial(n)) for n in range(81)]
    mass = sum(bounds[1:80]) + 2 * s**80 / factorial(80)
    moment = sum(n*bounds[n] for n in range(1, 80)) + 162*s**80/factorial(80)
    shifted = mass - bounds[1]
    assert abs(hankels(k0)[1]) < 2 * abs(hankels(k1)[0])

    def derivative(r):
        return r + 1 + 2*(r+1) + 2*(shifted + (r+1)*mass + 3*moment/k0)

    # Radius 1+3j/8. A dyadic angular enclosure and frequency mean-value bound
    # verify the slightly wider band to allow for the Hausdorff enclosure.
    margin = arb(".008")
    leaves = 0
    nodes = 0
    for j in range(1, 33):
        r = 1 + 3 * arb(j) / 8
        dk = derivative(r)
        target_error = min(.005 * j, .15)
        pieces = ceil(float(dk * half_band) / target_error) + 1
        for i in range(pieces):
            numerator, denominator = 7989*pieces + 11*(2*i+1), 1000*pieces
            k = arb(numerator) / denominator
            values = hankels(k*r)
            terms = [c*h for c, h in zip(coefficients(numerator, denominator), values)]
            leaves += circle(k, r, terms, margin + tail + dk * half_band/pieces)
            nodes += 1
    print(f"{nodes} frequency-radius nodes, {leaves} terminal angular cells; |U|>.008")

    # The fixed outer barrier r=13 lies past this list's last member.
    r_far = arb(13)
    dk = derivative(r_far)
    pieces = 48
    for i in range(pieces):
        num, den = 7989*pieces + 11*(2*i+1), 1000*pieces
        k = arb(num)/den
        c = coefficients(num, den)
        bound = sum(abs(a*h) for a,h in zip(c, hankels(k*r_far)))
        # Bound the sum of absolute frequency derivatives at r_far; this
        # controls each coefficient modulus there before monotonic propagation.
        assert bound + tail + (dk-r_far)*half_band/pieces < 1-margin
    print("far scattered modulus <.992 throughout r>=13")

    # Transverse segment: there the incident plane equals one at all k.
    # The central k=8 samples plus a uniform radial and frequency error suffice.
    first = arb(11) / 8
    steps = 2048
    radial = 2*k1 + 2*(k1*mass + moment)
    step = (r_far-first)/steps
    cuts = 8
    for i in range(cuts):
        num, den = 7989*cuts + 11*(2*i+1), 1000*cuts
        k = arb(num)/den
        c = coefficients(num, den)
        for j in range(steps):
            r = first + (2*j+1)*step/2
            h = hankels(k*r)
            u = 1 - sum((-1)**(n//2)*c[n]*h[n] for n in range(0, CUTOFF, 2))
            assert abs(u) - radial*step/2 - dk*half_band/cuts - tail > arb(".01")
    print("transverse ray |U|>.01 throughout the band")

    # Upper bound on disk outward conormal L2(dtheta) for every frequency.
    h = hankels(k1)
    assert k1.bessel_y(36) < k1.bessel_y(35) < 0
    assert 2*36/k1-1 > 7
    rest = abs(k1.bessel_y(36))**(-2) / (1-arb(1)/49)
    q2 = 8/arb.pi()*(abs(h[0])**(-2)+2*(sum(abs(w)**(-2) for w in h[1:36])+rest))
    assert q2 < 30**2
    print("disk conormal L2 upper bound", q2.sqrt().str(8))
    gap = arb(1)/10**5
    log_gap = -(1-gap).log()
    tr = log_gap*q2.sqrt()/(1-k1**2*gap*log_gap)
    ang2 = (k1**2+100)*(arb("1.3")**2-1)/(2*(arb(12)/11).log())
    linfty = ((1+arb.pi()**2/3)/(2*arb.pi())*(1+ang2)).sqrt()*tr
    assert linfty < margin
    assert (arb.pi()/(arb(3)/8+gap))**2 - 1/(4*(1-gap)**2) > k1**2
    print("physical correction <=", linfty.str(9), "for radial containment thickness 1e-5")
    hrough = arb(5)/10**7
    assert 16/(1-6*hrough) + 14 < 31
    assert 16 + 8*31 + 40 < 310
    spatial = ((1+arb.pi()**2/3)/(2*arb.pi())*(1+ang2)).sqrt()
    rough = spatial*31*hrough*q2.sqrt()/(1-310*k1**2*hrough**2)
    assert rough < margin
    extension = arb(1)/200
    chamber_level = (arb.pi()/(arb(3)/8+extension))**2 - arb(1)/4
    assert chamber_level > 68 > k1**2
    assert 31*hrough/extension + 310*chamber_level*hrough**2 < 1
    symmetric = arb(25)/10**8
    assert 2*symmetric/(1+symmetric) < hrough
    assert arb(799)/100 > k0 and (1+symmetric)*arb(801)/100 < k1
    print("h-dense continuum exterior correction <=", rough.str(9),
          "; inner-chamber eigenvalue >=", chamber_level.str(9))


if __name__ == "__main__":
    main()
