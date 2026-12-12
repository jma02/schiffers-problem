"""Interval checks for the circular cell of finite-list/one_wave_packing.tex.

The printed approximations are only diagnostics. All comparisons use Arb balls.
This verifies the finite radial data, independent of the PDE arguments.
"""
from flint import arb, ctx

ctx.dps = 115


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def j(m, x):
    return x.bessel_j(m)


def y(m, x):
    return x.bessel_y(m)


def verify():
    a = arb("3.2749")
    h = arb("3.27489")
    T = arb("12.78090")
    radii = (
        "6.4696202347787155003794441916113621",
        "9.6298370827906962833046026540634084",
        "12.7809286352870508150876509791209493",
    )
    width = arb("1e-34")
    roots = []
    j1a, y1a = j(1, a), y(1, a)
    check(j1a > 0 and abs(y1a) > 0, "first core radius or normalization")

    def radial(x):
        return j1a * y(1, x) - y1a * j(1, x)

    for start in radii:
        lo = arb(start)
        hi = lo + width
        check(radial(lo) * radial(hi) < 0, f"root bracket at {start}")
        roots.append(lo.union(hi))

    b, c, L = roots
    pi = arb.pi()
    check(a < 2*pi, "core below second J1 zero")
    check(0 < h < a < b < c < T < L < arb("12.781"), "ordering")
    check(L - a < 4*pi, "at most three roots after a")
    check(c < b*b / h < T, "continuation radius")
    check(T-b*b/h > arb("1.69e-5") and L-T > arb("2.86e-5"), "reported margins")
    print(f"b = {b.str(27)}\nc = {c.str(27)}\nL = {L.str(27)}")
    print("T - b²/h =", (T-b*b/h).str(14))
    print("L - T =", (L-T).str(14))

    # Orders >= 13 have no Dirichlet resonances since L < 13.
    JL = [j(m, L) for m in range(15)]
    YL = [y(m, L) for m in range(15)]
    for m in range(13):
        check(abs(JL[m]) > arb("1e-6"), f"resonance for order {m}")

    def X(m, r):
        return JL[m] * y(m, r) - YL[m] * j(m, r)

    def shape(r):
        return j(1, r) / JL[1] - j(3, r) / JL[3]

    # n >= 14 is treated by the radial Wronskian argument in the text.
    for n in range(1, 14):
        left_a = shape(a) if n == 2 else X(n-1, a)
        left_b = shape(b) if n == 2 else X(n-1, b)
        det = left_a * X(n+1, b) - left_b * X(n+1, a)
        check(abs(det) > arb("1e-7"), f"degenerate order {n}")
        print(f"D_{n:02d} = {det.str(12)}")
    check(abs(X(1, a)) < arb("1e-17") and abs(X(1, b)) < arb("1e-17"),
          "sanity check for the original singular column")
    print("Finite cell checks passed")


if __name__ == "__main__":
    verify()
