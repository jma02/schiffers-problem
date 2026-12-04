"""Certified cyclic sign tests for the asymmetric k=6.45 oval."""

import argparse
import csv
import tempfile
from fractions import Fraction as F
from math import factorial
from flint import arb, acb, ctx


def ball(q):
    q = F(q)
    return arb(q.numerator)/q.denominator


def read_measured_signs(path, direction, js, weights):
    """Read normalized A at 36 receivers in increasing angle, starting at zero."""
    with open(path, newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        values = [acb(arb(row["real"]),arb(row["imag"])) for row in reader]
    if len(values) != 36:
        raise ValueError("Expected 36 normalized complex receivers, with columns real,imag.")
    coefficients = []
    for n in range(-12, 13):
        dft = sum(z * acb(0, -2*arb.pi()*n*j/36).exp()
                  for j,z in enumerate(values)) / 36
        jn = js[abs(n)] * (-1 if n < 0 and n % 2 else 1)
        coefficients.append(ball(weights[abs(n)]) * dft / ((acb(0,-1)**n)*jn))
    angle_offset = ball(F(direction))*arb.pi()/180
    projected_samples = []
    for j in (*range(1,120), *range(121,240)):
        theta = angle_offset+j*arb.pi()/120
        projected_samples.append(sum(c*acb(0,n*theta).exp()
                                     for n,c in zip(range(-12,13),coefficients)))
    counts = []
    for i in range(96):
        alpha = (arb.pi()*i/96).union(arb.pi()*(i+1)/96)
        rot = acb(0,alpha).exp()
        signs = []
        for z in projected_samples:
            projection = (rot*z).real
            if projection > arb(".011081"):
                signs.append(1)
            elif projection < arb("-.011081"):
                signs.append(-1)
        counts.append(sum(a != b for a,b in zip(signs,signs[1:]+signs[:1])))
    print("Overall certified cyclic reversals on the measured column:",
          min(counts), "in all phases and", max(counts), "in some phase.")


def main(path=None, direction="0", demo=False):
    ctx.prec = 180
    k = arb(129)/20
    eps = arb(1)/10**10
    R = 1+2*eps
    N, L, receivers = 128, 48, 128
    weights = [F(1)]
    for n in range(1,N+1):
        weights.append(weights[-1]*F(N+1-n,N+n))
    total_weight = 1+2*sum(weights[1:])
    high = 2*sum(weights[L+1:])
    assert total_weight < 21 and 1500*high < F(26,10**6)
    js = [k.bessel_j(n) for n in range(L+1)]
    noise_gain = 1/abs(js[0])+sum(2*ball(weights[n])/abs(js[n]) for n in range(1,L+1))
    assert noise_gain < arb("1.4722e29")
    argument = k.union(k*R)
    for n in range(L+1):
        derivative = -argument.bessel_j(1) if n == 0 else (
            argument.bessel_j(n-1)-argument.bessel_j(n+1))/2
        assert k*abs(derivative) < 100*abs(js[n])
        assert abs(js[n]) > arb("1e-40")
    start = receivers-L
    alias = 2*(k*R/2)**start/factorial(start) / (1-(k*R/2)/(start+1))
    assert alias/arb("1e-40") < arb("1e-12")
    moment_error = 1500*(200*eps+arb("1e-12"))
    observation_error = ball(total_weight)*moment_error+1500*ball(high)
    assert observation_error < arb(".000628")
    # Each normalized Fourier moment of the perturbed and disk flux measures
    # differs by ≤ its normalized total variation. The normal scale is pi/2.
    ds_error = 3*eps
    tv = (arb(7).sqrt()*500000*eps+7*13000*eps
          +2*arb.pi()*800*ds_error)/4
    assert tv < arb(".00004")
    assert observation_error + ball(total_weight)*tv < arb(".0016")
    assert (7*810+arb(7).sqrt()*500000*eps)/4 < 1500

    h = [acb(k.bessel_j(n), k.bessel_y(n)) for n in range(37)]
    assert h[36].imag < h[35].imag < 0 and 72/k-1 > 8
    tail = 16/(7*abs(h[36].imag))
    assert tail < arb("1e-17")
    coeff = [(1 if n == 0 else 2) * ball(weights[n]) *
             (acb(0,1)**n) / h[n] for n in range(36)]
    tail_box = acb(arb(0,tail),arb(0,tail))
    nodes = [tail_box + sum(c*(n*j*arb.pi()/120).cos() for n,c in enumerate(coeff))
             for j in range(1,120)]
    counts = []
    for i in range(96):
        phase = (i*arb.pi()/96).union((i+1)*arb.pi()/96)
        rot = acb(0,phase).exp()
        signs = []
        for z in nodes:
            v = (rot*z).real
            if v > arb(".03"):
                signs.append(1)
            elif v < arb("-.03"):
                signs.append(-1)
        counts.append(sum(a != b for a,b in zip(signs,signs[1:])))
    assert min(counts) >= 6 and max(counts) >= 7
    # Second readout: a priori L1 closeness of the oval conormal measure to
    # the disk controls the unresolved moments; no boundary pointwise bound.
    small_cutoff, small_bank = 12, 36
    small_start = small_bank-small_cutoff
    small_alias = 2*(k*R/2)**small_start / factorial(small_start) / (
        1-(k*R/2)/(small_start+1))
    small_gain = 1/abs(js[0])+sum(
        2*ball(weights[n])/abs(js[n]) for n in range(1,small_cutoff+1))
    remaining_weights = 2*ball(sum(weights[small_cutoff+1:]))
    small_tail = (2*sum(ball(weights[n])/abs(h[n]) for n in range(small_cutoff+1,36))
                  +tail+remaining_weights*tv)
    small_error = (1500*(200*eps*ball(total_weight)+small_alias*small_gain)
                   + small_tail+arb(".000003")*small_gain)
    assert small_gain < 1011 and small_error < arb(".011081")
    assert arb(".03")-ball(total_weight)*tv > 2*small_error
    print("128 raw receivers; mean calibration error", observation_error.str(9))
    print("Normalized raw-data sup error multiplier",noise_gain.str(9))
    print("Disk-to-oval normalized total variation bound", tv.str(9))
    print("96 projection boxes; minimum and maximum half-circle reversals",
          min(counts), max(counts))
    print("36 receivers, each with normalized error 3e-6; mean error",
          small_error.str(9),"; noise multiplier",small_gain.str(9))
    if path is not None:
        read_measured_signs(path, direction, js, weights)
    if demo:
        # For the explicitly nonsymmetric subfamily at amplitude 1e-14,
        # these synthetic disk values with deliberate 1e-6 component errors
        # also lie within the stipulated measurement tolerance of that host.
        assert tv/10000 + 1500*k*arb("2e-14") + arb("1.42e-6") < arb("3e-6")
        with tempfile.TemporaryDirectory() as temp:
            demo_file = f"{temp}/normalized_samples.csv"
            with open(demo_file, "w", newline="", encoding="ascii") as stream:
                writer = csv.writer(stream)
                writer.writerow(("real","imag"))
                for j in range(36):
                    theta = j*arb.pi()/18
                    raw = sum((1 if n == 0 else 2)*js[n]/h[n]*(n*theta).cos()
                              for n in range(36))
                    raw += acb((-1)**j*arb("1e-6"), (-1)**(j//2)*arb("1e-6"))
                    re_text, im_text = f"{float(raw.real):.15e}", f"{float(raw.imag):.15e}"
                    assert abs(raw-acb(arb(re_text),arb(im_text)))+tail < arb("1e-12")
                    writer.writerow((re_text,im_text))
            read_measured_signs(demo_file,"0",js,weights)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", help="CSV of 36 measured normalized A, with columns real,imag")
    parser.add_argument("--direction-degrees", default="0",
                        help="incidence angle in degrees relative to the first receiver")
    parser.add_argument("--demo", action="store_true", help="exercise the CSV reader on synthetic data")
    opts = parser.parse_args()
    main(opts.samples, opts.direction_degrees, opts.demo)
