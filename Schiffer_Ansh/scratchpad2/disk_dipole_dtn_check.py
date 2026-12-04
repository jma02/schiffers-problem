"""Order-by-order interior and annulus DtN at a dipole resonance."""
import sys
from pathlib import Path
for p in Path(__file__).resolve().parents:
    if (p / '.publication/beam-validation-deps').is_dir():
        sys.path.insert(0, str(p / '.publication/beam-validation-deps'))
        break
from flint import arb, ctx
ctx.prec = 100
def zero_between(left, right, previous):
    left, right = arb(left), arb(right)
    assert previous * left.bessel_j(1) > 0
    assert previous * right.bessel_j(1) < 0
    return left.union(right)

# These are j11 and j12 by consecutive-order interlacing and the
# known rough locations 3.83 < j11 < 3.84, 7.01558 < j12 < 7.01559.
x=zero_between("3.8317059702075123155", "3.8317059702075123158", 1)
y=zero_between("7.0155866698156187534", "7.0155866698156187537", -1)
Ivals = {}
Avals = {}
for n in (0,2,3,4):
    Ji=x.bessel_j(n)
    Yi=x.bessel_y(n)
    Jo=y.bessel_j(n)
    Yo=y.bessel_y(n)
    Jd=n*Ji-x*x.bessel_j(n+1)
    Yd=n*Yi-x*x.bessel_y(n+1)
    I=Jd/Ji
    A=-(Jd*Yo-Yd*Jo)/(Ji*Yo-Yi*Jo)
    Ivals[n], Avals[n] = I, A
    print(n, I, A)
assert Avals[0] > 60 and Avals[3] > arb("-4.36")
assert Avals[4] > arb(".12") and Ivals[4] > arb("2.30")
assert Ivals[3] > arb(".66") and Ivals[2] > arb("-2.001")
assert Avals[3] + Avals[4] + 2*Ivals[4] > arb(".36")
assert Ivals[2] + Ivals[4] + 2*Avals[4] > arb(".54")
