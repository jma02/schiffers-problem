"""Integer upper sums for Nicholson's amplitude and the planar 1/80 cutoff."""

from fractions import Fraction as F
from math import factorial, isqrt


C = 10**9
N = 16
angle_count = 32
s = F(9, 5)


def ceildiv(a, b):
    return -(-a // b)


def ceil_fraction(x):
    return ceildiv(x.numerator, x.denominator)


def floor_fraction(x):
    return x.numerator // x.denominator


def exp_lower_scaled(y):
    # (1-y/4096)^4096 <= exp(-y) for 0 <= y <= 4096.
    assert 0 <= y <= 4096
    z = floor_fraction(C * (1 - y / 4096))
    for _ in range(12):
        z = z*z // C
    return z


def cosh_upper(t):
    partial = sum(t**(2*i)/factorial(2*i) for i in range(21))
    remainder = t**42/factorial(42)/(1 - t*t/(43*44))
    return F(ceil_fraction(C*(partial+remainder)), C)


coshes = [cosh_upper(F(i, 16)) for i in range(1, 65)]


def k0_lower(r):
    return F(sum(exp_lower_scaled(s*r*h) for h in coshes), C*16)


h = F(1, N)
q = 1 - h + h*h/2 - h**3/6
survival = [C]
for _ in range(8*N):
    survival.append(floor_fraction(survival[-1]*q))
weights = [a-b for a, b in zip(survival, survival[1:])] + [survival[-1]]
assert sum(weights) == C


def lower_sine(j):
    # sin(pi*j/(2*m)) >= sin(1.57*j/m); alternating polynomial lower bound.
    z = F(157*j, 100*angle_count)
    g = z - z**3/6 + z**5/120 - z**7/5040
    return floor_fraction(C*g)


angles = [lower_sine(j) for j in range(angle_count)]


def amplitude_upper(r):
    total = 0
    B = 2*r.numerator*N*C
    for j, weight in enumerate(weights):
        for g in angles:
            A = j*g*r.denominator
            root_lower = isqrt((A*A+B*B)*C*C)
            total += weight*ceildiv(B*C*C, root_lower)
    # total/(angle_count*C^2) bounds the squared amplitude.
    root = isqrt(ceildiv(total, angle_count)) + 1
    return min(F(root, C), F(1))


length_lower = F(678, 100)
row_reduction = F(0)
line_reduction = F(0)
for j in range(1, 89):
    hi, lo = F(j, 48), F(j-1, 48)
    r = hi*hi
    assert r < length_lower/2
    gap = 1-amplitude_upper(r)
    row_reduction += gap*k0_lower(r)*(hi**3-lo**3)*F(2, 3)
    line_reduction += gap*2*(hi-lo)

# c = sqrt(2/pi)/4 > 199/1000. At L=length_lower, the averaged
# decreasing outgoing majorant bounds all intervals with L >= length_lower.
c_lower = F(199, 1000)
assert 16*c_lower**2 * F(22, 7) < 2
row_reduction *= (1+s*s)*c_lower
line_reduction *= (1+s**-2)*2*c_lower/length_lower

# Baseline constants for the rational length 6.78, evaluated independently.
pi_lo, pi_up = F(223, 71), F(22, 7)
def sqrt_lower(x):
    return F(isqrt(x.numerator*C*C//x.denominator), C)

baseline = (1+s*s)*F(1226,1000)**2/(4*sqrt_lower(pi_lo)*s*sqrt_lower(s))
baseline += 1/(2*s*length_lower)+(1+s**-2)/sqrt_lower(pi_lo*length_lower)
full = baseline-row_reduction-line_reduction
exp_arg = F(578,1000)+2*pi_up*full
exp_bnd = sum(exp_arg**j/factorial(j) for j in range(65))
exp_bnd += exp_arg**65/factorial(65)/(1-exp_arg/66)
assert exp_bnd < 160/s
print("Bounded kernel sum", float(full), "row and line reductions",
      float(row_reduction), float(line_reduction), "certified 1/80")
