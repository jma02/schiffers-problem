"""Certify the common paired contact witness in 175-paired-contacts.md."""
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from soft_disk_cert_ia import Cx, Iv, const, sincos
trace = import_module("162-trace")
hankel = import_module("164-hankel")


def enclose(pair, scale=1):
    lo, hi = pair
    return Iv(const(F(lo) / scale).lo, const(F(hi) / scale).hi)


def determinant(a, b, c):
    """Three columns."""
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def contact_columns():
    radius = F(25, 6)
    sine, cosine = F(4, 5), F(3, 5)
    h = [Cx(enclose(j, hankel.SCALE), enclose(y, hankel.SCALE))
         for j, y in hankel.point_enclosure(radius, 5)]
    columns = []
    cn, sn = F(1), F(0)
    for n in range(5):
        w = 1 if n == 0 else 2
        dh = h[n] * const(n/radius) - h[n + 1]
        ddh = h[n] * const((n/radius)**2 - 1) - dh * const(1/radius)
        dn = -n * sn
        pressure = h[n] * const(cn)
        vx = dh * const(cosine * cn) - h[n] * const(sine * dn / radius)
        vy = dh * const(sine * cn) + h[n] * const(cosine * dn / radius)
        vxx = (ddh * const(cosine**2 * cn)
               - (dh - h[n] * const(1/radius)) * const(2*cosine*sine*dn/radius)
               + (dh * const(1/radius) - h[n] * const((n/radius)**2))
               * const(sine**2 * cn))
        columns.append([pressure*w, vx*w, (vxx - vy/39)*w])
        cn, sn = cosine*cn - sine*sn, sine*cn + cosine*sn
    return columns


def evaluate():
    native = F(43, 20)
    ratios = [enclose(y) / enclose(j) for j, y in trace.bessel_rows(native, 4)]
    assert max(float(t.hi) for t in ratios) < 4
    a, b, c, d, e = contact_columns()
    det = determinant(a, b, c)
    assert float(det.abslo()) > 0
    sinx, cosx = sincos(Iv(2.5))
    plane = Cx(cosx, sinx)
    incident = [plane, plane.timesi(), -plane]
    b3 = Cx(const("-0.0695"), const("0.4034"))
    signs = []
    for real in ("-0.17165", "-0.17162"):
        b4 = Cx(const(real), const("-0.1081"))
        rhs = [-u - v*b3 - z*b4 for u, v, z in zip(incident, d, e)]
        coeffs = [determinant(rhs,b,c)/det, determinant(a,rhs,c)/det,
                  determinant(a,b,rhs)/det, b3, b4]
        optical = Iv(0)
        energy = Iv(0)
        for n, (value, t) in enumerate(zip(coeffs, ratios)):
            w = 1 if n == 0 else 2
            relative = value.timesi(-n)  # b_n times the conjugate of i^n
            optical += (value.abs2() + relative.re) * w
            energy += (-t*value.abs2() + relative.im) * w
        q = energy + 4*optical
        assert float(q.hi) < -0.10
        signs.append(optical)
        print(f"Re b4 = {real}, L in [{optical.lo:.8f}, {optical.hi:.8f}], "
              f"E + 4L in [{q.lo:.8f}, {q.hi:.8f}] (rounded for display)")
    assert signs[0].lo > 0 > signs[1].hi


def certify_clips():
    """Conditional spectra of the two explicit enclosing polygons."""
    grid = import_module("178-cut-cells")
    axial = [(1, 0, F(23,4)), (-1, 0, F(143,32))]
    sides = [(-5,236), (5,268), (-8,256), (-4,232), (4,260), (0,238),
             (2,247), (-10,271), (-2,235), (6,281), (-12,293)]
    for count_sides, level, expected_cells in [(6,71,3842), (11,73,3798)]:
        facets = axial + [(F(i,16), 1, F(j,64)) for i,j in sides[:count_sides]]
        polygon = grid.reflected(facets) + [(F(5,8), 1, F(level,16))]
        count, cells = grid.cut_count(polygon, F(1,8))
        assert count <= 2 and cells == expected_cells
        print(f"Clip at {level}/16 with {count_sides} symmetric oblique or horizontal "
              f"constraints: at most {count} eigenvalues <= 1 ({cells} cells).")


if __name__ == "__main__":
    if sys.argv[1:] == ["--clips"]:
        certify_clips()
    elif not sys.argv[1:]:
        evaluate()
    else:
        raise SystemExit("Use --clips for the conditional spectral checks.")
