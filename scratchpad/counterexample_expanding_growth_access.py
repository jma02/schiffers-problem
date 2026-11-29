"""Interval witness for a straight growth ray of the stored two-sector geometry."""

import json
from pathlib import Path

from counterexample_exponential_end_access import BOX, C, anchor, expi, iv, num, q_coeffs


def free(y, owners, delta):
    for lo, hi, width, turn in owners:
        if delta * abs(y) < lo or delta * abs(y) > hi:
            continue
        # A filled superellipse is contained in its angular/radial rectangle.
        axial = (expi(-turn) * y).real
        if not axial < abs(y) * iv.cos(width):
            return False
    return True


def check(steps=768):
    source = Path(__file__).with_name("counterexample_expanding_sectors.json")
    raw = json.loads(source.read_text(), parse_float=str)
    assert num(raw["ripple"]) == num(".01")
    data = [num(value) for value in raw["parameters"]]
    owners = []
    for j in range(2):
        lo, hi, width, turn = data[j::2]
        owners.append((lo, hi, width, 3 * iv.pi / 16 + j * iv.pi + turn))
    delta = num(".0525") ** (num(1) / 4)
    assert max(item[1].b for item in owners) / delta < num("4.1")

    phi = 27 * iv.pi / 16 - num(".015")
    v = expi(phi)
    vbar = C(v.real, -v.imag)
    q = q_coeffs()
    a = {j: value * expi(j * phi) for j, value in q.items()}
    z = anchor(phi, q)
    w = C(z.real, -z.imag)
    step = num(3) / steps

    for i in range(steps):
        r = 1 + step * num([i, i + 1])
        h = sum(c * r**j for j, c in a.items())
        rho = iv.exp(h)
        out = step * num([0, 1])
        zbox = z + out * v * rho
        wbox = w - out * vbar * rho / r**2
        assert free(zbox, owners, delta), ("z", i)
        assert free(C(wbox.real, -wbox.imag), owners, delta), ("w", i)

        mid = 1 + step * (2 * i + 1) / 2
        at_mid = iv.exp(sum(c * mid**j for j, c in a.items()))
        first = sum(abs(j * c * r**(j - 1)).b for j, c in a.items())
        second = sum(abs(j * (j - 1) * c * r**(j - 2)).b for j, c in a.items())
        pref = step**3 * iv.exp(h.real.b) / 24
        ez = pref * (first**2 + second)
        ew = pref * (first**2 + second + 4 * first / r.a + 6 / r.a**2) / r.a**2
        z += step * v * at_mid + C(BOX * ez, BOX * ez)
        w -= step * vbar * at_mid / mid**2 + C(BOX * ew, BOX * ew)

    r0 = num(4)
    h = sum(c * r0**j for j, c in a.items())
    hp = sum(j * c * r0**(j - 1) for j, c in a.items())
    bz = v * iv.exp(h) / hp
    bw = -vbar * iv.exp(h) / (r0**2 * hp)
    errz, errw = abs(z / bz - 1), abs(w / bw - 1)
    assert errz < num(".3") and errw < num(".3")
    assert abs(bz) > 10 and abs(bw) > 10

    loss = sum(abs(j * c).b * r0**(j - 4) for j, c in a.items() if j != 4)
    lower = 4 * a[4].real - loss
    second = sum(abs(j * (j - 1) * c).b * r0**(j - 4) for j, c in a.items())
    assert lower > num(".17") and second / lower < 5
    # D >= .17 r^3 - 7/r and the disturbance is <= 7/r.
    # At |E|=1/2, D/2 dominates the disturbance for all r >= 4.
    assert num(".17") * r0**4 > 21
    assert a[4].imag < num("-.003")
    print("Both projections outside on all", steps, "interval boxes for 1 <= r <= 4.")
    print("At r=4, upper errors |z/Bz-1|, |w/Bw-1|:", float(errz.b), float(errw.b))
    print("At r=4, lower |Bz|, |Bw|:", float(abs(bz).a), float(abs(bw).a))
    print("For r>=4, lower Re h'/r^3 and upper r |h''/h'|:",
          float(lower.a), float((second / lower).b))


if __name__ == "__main__":
    check()
