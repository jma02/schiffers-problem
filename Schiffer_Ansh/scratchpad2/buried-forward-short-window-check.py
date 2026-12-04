"""Check a lower Fourier degree for the k=6.3 buried one-column test.

Uses the reporting constants in scratchpad2/buried-forward-window.md.
Run with python-flint. Angular means are normalized by 2*pi.
"""

from flint import arb, ctx


def certify():
    ctx.prec = 128
    k = arb("6.3")
    b = arb(".55")
    first = 101
    x = arb(".045") * first
    ratio = (arb(first + 1) / first) * (-arb(".045")).exp()
    p_high = (2 * (x / x.sinh())**2 / (1 - ratio**2)).sqrt()
    assert p_high < 1
    lower = 2 * first - 4
    assert 2 * 98 < lower and 8 < lower - 98
    assert 200 / (k*b) - 1 > 50
    h = arb(".4")
    cot = 1/(h/2).tan()
    for degree, tolerance, threshold in [(300, ".00050", ".070"),
                                         (180, ".00065", ".074")]:
        assert arb(32)/arb(50)**(degree + 1 - 100) < arb("1e-8")
        if degree == 300:
            leak = (2 / arb.pi() * (cot + cot**3/3)).sqrt() / degree
        else:
            # (cos(Nθ)−cos(2Nθ))² has mean 1 and coefficients
            # −1, +1/2, −1, +1/2 on orders N,2N,3N,4N.
            # For decreasing F=csc^4(θ/2), integration by parts gives
            # |∫_h^π F cos(jNθ)| ≤ 2F(h)/(jN).
            base = 2*(cot + cot**3/3)
            sum_weights = 1 + arb(1)/4 + arb(1)/3 + arb(1)/8
            extra = 2*sum_weights / (degree*(h/2).sin()**4)
            leak = ((base + extra)/(4*arb.pi())).sqrt()/degree
        window(degree, tolerance, threshold, leak)
    print(f"Projected ground conormal norm < {p_high.upper().str(10)}")


def window(degree, tolerance, threshold, leak):
    v_norm = (arb(8)*degree/3 + arb(1)/(3*degree)).sqrt()
    receiver = 4*v_norm + 2*arb("10.75")
    gap = arb(".95")
    tail = arb("1e-8")
    slope = 2*arb(".36634") + 4*leak + 4*tail
    constant = 4*tail * (1 + arb("10.75")) + 4*arb("1e-6")
    rival = gap*(gap-slope) - constant - receiver*arb("1e-6")
    host = receiver*arb(".000016")
    noise = receiver*arb(tolerance)
    assert 2*gap > slope
    assert host + noise < arb(threshold) < rival - noise
    print(f"N={degree}, tolerance={tolerance}, threshold={threshold}")
    print(f"Window leakage < {leak.upper().str(10)}")
    print(f"Receiver norm < {receiver.upper().str(10)}")
    print(f"Host |reading| < {host.upper().str(10)}")
    print(f"Rival reading > {rival.lower().str(10)}")
    print(f"Noise effect < {noise.upper().str(10)}")


if __name__ == "__main__":
    certify()
