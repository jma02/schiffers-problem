"""Interval-check equal first Born scalars and ranks of finite-order coating controls."""

from pathlib import Path
import runpy

scratch = next(p for p in Path(__file__).resolve().parents
               if (p / "tapered-born-spherical-check.py").is_file())
model = runpy.run_path(str(scratch / "tapered-born-spherical-check.py"))
arb, acb, ctx = (model[name] for name in ("arb", "acb", "ctx"))
from flint import arb_mat

ctx.prec = 256
a = 1 + arb.pi()
i = acb(0, 1)


def radial(b, depth):
    trace = []
    layer = []
    for order in range(depth + 1):
        ho, jo = model["outgoing_and_regular"](a, order)
        hi, ji = model["outgoing_and_regular"](b, order)
        value = jo - ji * ho / hi
        trace.append((2*order + 1) * i**order * value)
        layer.append(i * a*a * ho * value)
    return trace, layer


def first_collision(h):
    gp, zp = radial(1+h, 2)
    gm, zm = radial(1-h, 2)
    base, x, y = ((zp[0]*gp[l] - zm[0]*gm[l])/(2*l+1) for l in range(3))
    det = x.real*y.imag - x.imag*y.real
    assert not det.contains(0)
    t1 = (y.real*base.imag - y.imag*base.real)/det
    t2 = (x.imag*base.real - x.real*base.imag)/det
    assert abs(base + t1*x + t2*y) < arb("1e-65")
    sup = abs(t1) + abs(t2)
    gap = abs(zp[0] - zm[0])
    assert sup < arb("3.44")*h*h and sup < 1
    assert gap > arb("1.99")*h
    print("h", float(h), "weight upper/h^2", float(sup/h**2),
          "channel separation/h", float(gap/h))


def rank_check(count):
    g, z = radial(arb(1), 2*count)
    rows = []
    for n in range(count):
        row = [g[l]*z[l]**n/(2*l+1) for l in range(1, 2*count+1)]
        rows.extend(([x.real for x in row], [x.imag for x in row]))
    determinant = arb_mat(rows).det()
    assert not determinant.contains(0)
    print("positive jet length", count, "patch-free Legendre control determinant",
          float(determinant))


def fixed_profile():
    g, unused = radial(arb(1), 1)
    ha,unused = model["outgoing_and_regular"](a, 0)
    eta = 1/(i*a*a*ha)
    e = g[1]/(3*eta)
    L = a*a*abs(ha)**2
    assert not e.imag.contains(0)
    split = (2*L*abs(e.imag)).sqrt()
    print("P1 unfolding e",float(e.real),float(e.imag),
          "endpoint splitting/sqrt(eps) on crossing side",float(split))


if __name__ == "__main__":
    for h in (".04", ".02", ".01", ".005", ".001"):
        first_collision(arb(h))
    for count in (1, 2, 3, 4):
        rank_check(count)
    fixed_profile()
