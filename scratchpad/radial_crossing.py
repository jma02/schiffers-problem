"""Frequency crossing versus fixed-frequency angular tests. Python standard library."""

from math import fsum

from experiment import bisect, scattering, traces


def simpson(f, a, b, panels):
    step = (b - a) / panels
    interior = fsum((4 if i % 2 else 2) * f(a + i * step) for i in range(1, panels))
    return step / 3 * (f(a) + interior + f(b))


def radial(kr, k, a, bc):
    j0, y0 = traces("Dirichlet", 1, kr)
    d_j, d_y = traces("Neumann", 1, kr)
    c = scattering(bc, 1, k * a)
    return j0 + c * complex(j0, y0), k * (d_j + c * complex(d_j, d_y))


def crossing(bc):
    a = 2.0
    ja, ya = traces(bc, 1, a)

    def det(b):
        jb, yb = traces(bc, 1, b)
        return ja * yb - ya * jb

    b = bisect(det, 5, 6)

    def gap(k):
        return scattering(bc, 1, k * a) - scattering(bc, 1, k * b)

    def wronskian_at(r, h):
        u, ur = radial(r, 1, a, bc)
        up, urp = radial((1 + h) * r, 1 + h, a, bc)
        um, urm = radial((1 - h) * r, 1 - h, a, bc)
        uk, urk = (up - um) / (2 * h), (urp - urm) / (2 * h)
        return r**2 * (urk * u.conjugate() - uk * ur.conjugate())

    mass = simpson(lambda r: r**2 * abs(radial(r, 1, a, bc)[0])**2, a, b, 192)
    assert abs(mass - simpson(lambda r: r**2 * abs(radial(r, 1, a, bc)[0])**2, a, b, 96)) < 1e-7
    errors = []
    for h in (1e-3, 2e-4, 4e-5):
        flux = wronskian_at(b, h) - wronskian_at(a, h)
        errors.append(abs(flux + 2 * mass))
        slope = (gap(1 + h) - gap(1 - h)) / (2 * h)
    print(f"{bc}: b={b:.9f}, |gap(1)|={abs(gap(1)):.2e}, |gap'(1)|={abs(slope):.9f}")
    print(f"  -2*shell_mass={-2 * mass:.9f}, boundary flux={flux:.9f}, "
          f"refinement errors={[f'{e:.2e}' for e in errors]}")
    print(f"  |gap(1+h)|/h at h=1e-3,1e-4: {abs(gap(1.001)) / .001:.7f}, "
          f"{abs(gap(1.0001)) / .0001:.7f}")
    assert abs(gap(1)) < 1e-12 and abs(slope) > 1
    assert errors[2] < errors[1] < errors[0] and errors[2] < 1e-6
    assert abs(abs(gap(1.0001)) / .0001 - abs(slope)) < 0.002


if __name__ == "__main__":
    for boundary in ("Dirichlet", "Neumann"):
        crossing(boundary)
