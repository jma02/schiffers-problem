"""Every projected disk pressure has six strict changes near the second dipole."""

from flint import acb, arb, ctx

from disk_frequency_atlas_check import ANGLES, CUTOFF, disk_data


def main():
    ctx.prec = 128
    a, b = arb("7.01558"), arb("7.01559")
    ha, _ = disk_data("7.01558")
    hb, _ = disk_data("7.01559")
    _, coeffs = disk_data("7.015585")
    gain = 2*CUTOFF/b - 1
    assert hb[-1].imag < hb[-2].imag < 0 and gain > 1
    tail = 2 / abs(hb[-1].imag) / (1 - 1/gain)
    slope = abs(ha[1]) / abs(hb[0])**2
    slope += sum(2*(1+n/a)/abs(hb[n]) for n in range(1,CUTOFF))
    error_k = tail + slope*(b-a)/2
    values = []
    for j in range(ANGLES+1):
        theta = j*arb.pi()/ANGLES
        values.append(sum(c*(n*theta).cos() for n,c in enumerate(coeffs)))
    phase_boxes = 16
    half = arb.pi() / (2*phase_boxes)
    counts = []
    for p in range(phase_boxes):
        rot = acb(0, (2*p+1)*half).exp()
        last = 0
        signs = []
        for j, s in enumerate(values):
            value = (rot*s).real
            error = error_k + abs(s)*half
            sign = 1 if value > error else -1 if value < -error else 0
            if sign and sign != last:
                signs.append(j)
                last = sign
        counts.append(len(signs)-1)
    assert min(counts) >= 6 and max(counts) >= 7
    print(f"Exact band [7.01558,7.01559]; all {phase_boxes} closed projective boxes: half-circle changes {counts}")
    print("Uniform frequency-and-series error", error_k.str(7))
    check_interface()


def check_interface():
    """Independent DtN check using Hankel phase products and centered derivatives."""
    brackets = [("3.8317059702075123155","3.8317059702075123158",1),
                ("7.0155866698156187534","7.0155866698156187537",-1)]
    roots = []
    for left,right,initial in brackets:
        lo,hi = arb(left),arb(right)
        assert initial*lo.bessel_j(1) > 0 > initial*hi.bessel_j(1)
        roots.append(lo.union(hi))
    x,t = roots
    h = [acb(x.bessel_j(n),x.bessel_y(n)) for n in range(6)]
    ann,inn = {},{}
    for n in [0,2,3,4]:
        z = acb(t.bessel_j(n),t.bessel_y(n))
        d = -h[1] if n == 0 else (h[n-1]-h[n+1])/2
        inn[n] = x*d.real/h[n].real
        ann[n] = -x*(d.conjugate()*z).imag/(h[n].conjugate()*z).imag
    assert ann[0] > 60 and inn[0].contains(0)
    first = ann[3]+ann[4]+2*inn[4]
    second = inn[2]+inn[4]+2*ann[4]
    assert first > arb(".36") and second > arb(".54")
    assert (2*arb.pi()/(1-x/t))**2 - 1/(4*(x/t)**2) > t*t
    print("Independent resonant energy margins", first.str(9), second.str(9))


if __name__ == "__main__":
    main()
