"""One-wave disk conormal frequency atlas. Searches are heuristic, checks use Arb."""

import argparse
from functools import lru_cache
from fractions import Fraction
from math import ceil, pi

import numpy as np
from flint import acb, arb, ctx


CUTOFF = 36
ANGLES = 360
PHASES = 180
POWERS = [acb(1), acb(0, 1), acb(-1), acb(0, -1)]
COSINES = np.cos(np.outer(np.arange(CUTOFF), np.arange(ANGLES + 1) * pi / ANGLES))
ROTATIONS = np.exp(1j * np.arange(PHASES) * pi / PHASES)


@lru_cache(maxsize=256)
def disk_data(k_text):
    value = Fraction(k_text)
    k = arb(value.numerator) / value.denominator
    h = [acb(k.bessel_j(n), k.bessel_y(n)) for n in range(CUTOFF + 1)]
    c = [(1 if n == 0 else 2) * POWERS[n % 4] / h[n] for n in range(CUTOFF)]
    return h, c


def eigenvalue_count(k_text):
    """Exact disk count from strict interlacing and the signs of neighboring orders."""
    h, _ = disk_data(k_text)
    first_unoccupied = ceil(Fraction(k_text)) + 1
    changes = 0
    count = 0
    for n in reversed(range(first_unoccupied)):
        assert (h[n].real > 0 or h[n].real < 0)
        assert (h[n+1].real > 0 or h[n+1].real < 0)
        if (h[n].real > 0) != (h[n+1].real > 0):
            changes += 1
        count += (1 if n == 0 else 2) * changes
    return count


def required_changes(k_text):
    """Number of half-circle sign reversals sufficient at and below this endpoint."""
    k = arb(k_text)
    spectral = max(1, eigenvalue_count(k_text) - 1)
    area = 1
    while not (area + 1) * arb("2.4048")**2 > k**2:
        area += 1
    return min(spectral, area)


def monotone_phase_range(lo, hi):
    """Bound half-circle projective travel on a frequency interval, proving monotonicity."""
    a, b = Fraction(lo), Fraction(hi)
    k0, k1 = as_arb(a), as_arb(b)
    h, _ = disk_data(str(b))
    _, c = disk_data(str((a+b)/2))
    if a != b:
        ha, _ = disk_data(str(a))
        slopes = [abs(ha[1])/abs(h[0])**2]
        slopes += [2*(1+n/k0)/abs(h[n]) for n in range(1,CUTOFF)]
        errs = [arb(0, slope*(k1-k0)/2) for slope in slopes]
        c = [cn+acb(er,er) for cn,er in zip(c,errs)]
    t = 1 / (2 * CUTOFF / k1 - 1)
    assert h[CUTOFF].imag < h[CUTOFF-1].imag < 0 and t < 1
    base = 2 / abs(h[CUTOFF].imag)
    tail = base / (1-t)
    tail_b = base * (CUTOFF**2 / (1-t) + 2*CUTOFF*t / (1-t)**2
                     + t*(1+t) / (1-t)**3)
    # S_theta = -sin(theta) B. B is obtained from sin(n theta)/sin(theta).
    b = [acb(0) for _ in range(CUTOFF-1)]
    for n in range(1, CUTOFF):
        for j in range(n):
            b[abs(n-1-2*j)] += n*c[n]
    # W = Im(conj(S) B), after collecting coefficients of cos(i theta).
    w = [arb(0) for _ in range(2*CUTOFF-2)]
    for n, cn in enumerate(c):
        for m, bm in enumerate(b):
            prod = (cn.conjugate() * bm).imag / 2
            w[n+m] += prod
            w[abs(n-m)] += prod
    tail_w = sum(map(abs, c))*tail_b + sum(map(abs,b))*tail + tail*tail_b
    fourth = sum(n**4*abs(v) for n,v in enumerate(w))
    pending = [(0,0)]
    leaves_w = 0
    while pending:
        index, depth = pending.pop()
        half = arb.pi() / 2**(depth+1)
        x = (2*index+1)*half
        co = [(n*x).cos() for n in range(len(w))]
        si = [(n*x).sin() for n in range(len(w))]
        f = sum(a*v for a,v in zip(w,co))
        d1 = sum(n*a*v for n,(a,v) in enumerate(zip(w,si)))
        d2 = sum(n*n*a*v for n,(a,v) in enumerate(zip(w,co)))
        d3 = sum(n**3*a*v for n,(a,v) in enumerate(zip(w,si)))
        error = ((fourth*half/24 + abs(d3)/6)*half + abs(d2)/2)*half
        error = (error + abs(d1))*half + tail_w
        if f > error:
            leaves_w += 1
        else:
            assert depth < 22
            pending.extend([(2*index,depth+1), (2*index+1,depth+1)])
    # Bound each lifted phase increment in a single branch of the complex argument.
    slope = sum(n*abs(v) for n,v in enumerate(c))
    boxes = [(0,0)]
    phase_change = arb(0)
    leaves_angle = 0
    noise = acb(arb(0,tail),arb(0,tail))

    def value(x):
        return sum(a*(n*x).cos() for n,a in enumerate(c))

    while boxes:
        index, depth = boxes.pop()
        half = arb.pi() / 2**(depth+1)
        x = (2*index+1)*half
        if 2*(slope*half+tail) < abs(value(x)):
            start = value(2*index*half) + noise
            end = value(2*(index+1)*half) + noise
            phase_change += (end*start.conjugate()).arg()
            leaves_angle += 1
        else:
            assert depth < 22
            boxes.extend([(2*index,depth+1), (2*index+1,depth+1)])
    travel = -phase_change / arb.pi()
    return travel, leaves_w, leaves_angle


def obstruction_at_702():
    """The half-circle phase is monotone and travels between 6 and 7 pi."""
    k = arb("7.02")
    travel, leaves_w, leaves_angle = monotone_phase_range("7.02", "7.02")
    assert 6 < travel < 7
    assert arb("2.405").bessel_j(0) < 0 and 8*arb("2.405")**2 < k**2
    print(f"k=7.02, phase strictly decreasing ({leaves_w} boxes); "
          f"drop/pi {travel.str(11)} ({leaves_angle} boxes)")


def exploratory_values(k_text):
    _, c = disk_data(k_text)
    a = np.array([complex(float(t.real), float(t.imag)) for t in c])
    angular_values = np.sum(a[:, None] * COSINES, axis=0)
    return (ROTATIONS[:, None] * angular_values).real


def changes_in_rows(values):
    return np.count_nonzero((values[:, 1:] > 0) != (values[:, :-1] > 0), axis=1)


def choose_witness(k_text, required):
    """Select rational sample angles. Only the later Arb checks certify them."""
    values = exploratory_values(k_text)
    best = None
    for p, row in enumerate(values):
        breaks = np.flatnonzero((row[1:] > 0) != (row[:-1] > 0)) + 1
        if len(breaks) < required:
            continue
        edges = [0, *breaks, len(row)]
        peaks = [a + np.argmax(abs(row[a:b])) for a, b in zip(edges[:-1], edges[1:])]
        for start in range(len(peaks) - required):
            ids = peaks[start:start + required + 1]
            margin = np.min(abs(row[ids]))
            if best is None or margin > best[0]:
                best = (margin, p, ids)
    assert best is not None, f"no candidate witness at {k_text}"
    return best[1], best[2]


def as_arb(q):
    return arb(q.numerator) / q.denominator


def certify_box(lo, hi, required):
    mid = (lo + hi) / 2
    p, angles = choose_witness(str(mid), required)
    a, b, k, radius = map(as_arb, (lo, hi, mid, (hi-lo)/2))
    h, c = disk_data(str(mid))
    ha, _ = disk_data(str(lo))
    hb, _ = disk_data(str(hi))
    deriv = [c[0] * h[1] / h[0]]
    for n in range(1, CUTOFF):
        deriv.append(c[n] * (n / k - h[n-1] / h[n]))
    # Uniform absolute second derivative of the finite coefficients, via Bessel's ODE.
    bounds = [abs(ha[1])/abs(hb[0])] + [1+n/a for n in range(1, CUTOFF)]
    second = sum((1 if n == 0 else 2) / abs(hb[n]) *
                 (2*u*u + u/a + 1 + (n/a)**2) for n, u in enumerate(bounds))
    # Nicholson decreases the modulus to the right endpoint; from order N use Y recurrence there.
    gain = 2 * CUTOFF / b - 1
    assert hb[CUTOFF].imag < hb[CUTOFF-1].imag < 0 and gain > 1
    tail = 2 / abs(hb[CUTOFF].imag) / (1 - 1 / gain)
    error = second * radius**2 / 2 + tail
    rotation = acb(0, p * arb.pi() / PHASES).exp()
    sign = 0
    for index in angles:
        theta = int(index) * arb.pi() / ANGLES
        weights = [(n*theta).cos() for n in range(CUTOFF)]
        sample = (rotation * sum(cn*w for cn, w in zip(c, weights))).real
        slope = (rotation * sum(dn*w for dn, w in zip(deriv, weights))).real
        slack = abs(sample) - abs(slope) * radius - error
        current = 1 if sample > 0 else -1 if sample < 0 else 0
        if not slack > 0 or current == sign or current == 0:
            return False
        sign = current
    return True


def certify_band():
    # Below 3 the simple first eigenfunction and the two native shell
    # quadratures already force lambda_3(shell)<=k^2. No samples are needed.
    counts = {"2.4048": 0, "3": 1, "5.13": 3, "5.51": 5, "6.35": 6,
              "7.01558": 8, "7.01559": 10, "7.02": 10}
    assert all(eigenvalue_count(x) == expected for x, expected in counts.items())
    # The final sign block deliberately extends past the *spectral* threshold.
    ranges = [("3", "5.13", 2), ("5.13", "5.51", 4),
              ("5.51", "6.35", 5), ("6.35", "7.02", 7)]
    for left, right, m in ranges:
        if right != "7.02":
            assert required_changes(right) <= m
        pending = [(Fraction(left), Fraction(right))]
        leaves = 0
        while pending:
            lo, hi = pending.pop()
            if certify_box(lo, hi, m):
                leaves += 1
            else:
                assert hi-lo > Fraction(1, 1000000)
                mid = (lo+hi)/2
                pending.extend([(lo,mid), (mid,hi)])
        print(f"[{left}, {right}] certified {2*m} cyclic signs in {leaves} closed boxes")
    assert required_changes("7.01558") <= 7
    assert required_changes("7.01559") > 7
    lo, hi = arb("7.01558"), arb("7.01559")
    assert lo.bessel_j(1) < 0 < hi.bessel_j(1)
    assert arb("2.4048").bessel_j(0) > 0
    print("Seven half-circle reversals hold past j_(1,2); lambda_9 crosses there.")


def scan():
    previous = None
    for i in range(300, 1151, 2):
        k_text = f"{i / 100:.2f}"
        required = required_changes(k_text)
        available = max(changes_in_rows(exploratory_values(k_text)))
        status = (required, int(available), available >= required)
        if status != previous:
            print(k_text, "required", required, "found", available, "pass", bool(status[-1]))
            previous = status


if __name__ == "__main__":
    ctx.prec = 128
    parser = argparse.ArgumentParser()
    parser.add_argument("--scan", action="store_true")
    args = parser.parse_args()
    if args.scan:
        scan()
    else:
        certify_band()
        obstruction_at_702()
