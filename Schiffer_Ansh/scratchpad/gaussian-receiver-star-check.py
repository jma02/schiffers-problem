"""Exact rational check of a one-wave focused receiver at k=1 in three dimensions."""

from fractions import Fraction as Q
from math import factorial, isqrt, prod


def sine_cosine(x):
    # Truncate both Taylor polynomials at degree 419. Lagrange remainder < 10^-200.
    sine = sum(Q((-1)**j * x**(2*j + 1), factorial(2*j + 1)) for j in range(210))
    cosine = sum(Q((-1)**j * x**(2*j), factorial(2*j)) for j in range(210))
    err = Q(x**420, factorial(420))
    unit = Q(1, 10**180)
    assert err < unit
    return (round(sine / unit) * unit, round(cosine / unit) * unit, 2 * unit)


def hankel_phases(x, n):
    # h_l^(1)(x) = exp(ix) (u_l+i v_l), with exact rational u_l,v_l.
    p = [(Q(0), -Q(1, x)), (-Q(1, x), -Q(1, x*x))]
    for l in range(1, n):
        coeff = Q(2*l+1, x)
        p.append(tuple(coeff * p[l][j] - p[l-1][j] for j in (0, 1)))
    return p


def j_interval(p, trig):
    u, v = p
    s, c, e = trig
    mid = u*c-v*s
    err = (abs(u)+abs(v))*e
    return mid-err, mid+err


A, alpha, w, x0, b = 32, 15, 20, 25, 4
assert x0*x0 == alpha*alpha + w*w
N = 70
pA = hankel_phases(A, N)
pw = hankel_phases(w, N)
tA, tw = sine_cosine(A), sine_cosine(w)
W = [Q(1), Q(alpha, w)]
for l in range(1, N):
    W.append(((2*l+1)*Q(alpha, w)*W[l] + l*W[l-1])/(l+1))

lower = Q(0)
pressure = Q(0)
for l in range(N+1):
    a, c = j_interval(pA[l], tA)
    h2 = sum(t*t for t in pA[l])
    pressure += Q(2*l+1, 1)/h2
    lower_square = Q(0) if a <= 0 <= c else min(a*a, c*c)
    upper_square = max(a*a, c*c)
    jw, _ = j_interval(pw[l], tw)
    square = lower_square if jw >= 0 else upper_square
    lower += (2*l+1)*W[l]*jw*square/h2

# All omitted terms of Re S are nonnegative. For l>N, t j_l(t) is positive
# and convex up to sqrt(l(l+1)) by its real radial ODE and its positive origin jet.
assert N*(N+1) > w*w
last2 = sum(v*v for v in pA[N])
prev2 = sum(v*v for v in pA[N-1])
assert last2 >= 4*prev2 and Q(2*N+1, A) >= Q(5, 2)
pressure += (Q(2*N+1, 3)+Q(8, 9))/last2

# D=sqrt((x0-b)^2-alpha^2)=sqrt(216)>14, and alpha*b/D < 30/7.
# cosh(30/7)<37, by the nonnegative Taylor sum plus a geometric remainder.
t = Q(30, 7)
m = 18
cosh_upper = sum(t**(2*j)/factorial(2*j) for j in range(m+1))
cosh_upper += t**(2*m+2)/factorial(2*m+2)/(1-t*t/((2*m+3)*(2*m+4)))
assert cosh_upper < 37

# Equal data for a star-shaped K in B_b force Re S no larger than this budget.
upper_square = Q(A*A, 6)*(1+Q(b, A))*pressure*(Q(37, 14)**2)
assert lower > 0 and lower*lower > upper_square
print("Re S >", int(lower))
print("pressure sum <", int(pressure)+1)
print("candidate upper bound <", isqrt(upper_square.numerator//upper_square.denominator)+1)
print("verified squared separation factor >", int(lower*lower/upper_square))

# Arbitrary inner solids (no star center), with data continued to a subcritical
# measuring ball. This true ball has an actual triply resonant nested shell.
A, R, b, alpha, w = Q(9, 2), Q(14, 5), Q(1, 3), 3, 3
N = 32
pA, pR, pw = [hankel_phases(x, N) for x in (A, R, w)]
tA, tw, tD = [sine_cosine(x) for x in (A, w, A-R)]
W = [Q(1), Q(1)]
for l in range(1, N):
    W.append(((2*l+1)*W[-1]+l*W[-2])/(l+1))


def oriented_radial_pair(p, other, trig):
    # Im(exp(i(x-y)) p_l(x) conj(p_l(y))) with a certified error.
    u, v = p
    h, j = other
    re, im = u*h+v*j, v*h-u*j
    s, c, e = trig
    val, err = re*s+im*c, (abs(re)+abs(im))*e
    return val-err, val+err


lower = Q(0)
rms_square = Q(0)
for l in range(N+1):
    x, y = j_interval(pA[l], tA)
    h2 = sum(t*t for t in pA[l])
    lo2 = Q(0) if x <= 0 <= y else min(x*x, y*y)
    hi2 = max(x*x, y*y)
    jw, _ = j_interval(pw[l], tw)
    lower += (2*l+1)*W[l]*jw*(lo2 if jw>=0 else hi2)/h2
    z1, z2 = oriented_radial_pair(pA[l], pR[l], tD)
    rms_square += (2*l+1)*max(z1*z1,z2*z2)/h2
assert N*(N+1)>w*w

# |h_l(R)/h_l(A)| <= (A/R)^(l+1), by the exact positive polynomial in x^(-2)
# for |x h_l(x)|^2. Also |j_l(x)| <= x^l/(2l+1)!! by the Poisson integral.
assert A/R<2 and A*A/R<8 and R<8
l = N+1
term = (2*l+1)*Q(3*8**l, prod(range(1,2*l+2,2)))**2
ratio = Q(64,(2*l+1)*(2*l+3))
rms_square += term/(1-ratio)
assert rms_square < Q(18,5)**2 and lower > 7

# x0=sqrt(18) >106/25; D=sqrt((x0-b)^2-9)>5/2; alpha*b/D<2/5.
assert Q(106,25)**2 < 18 and (Q(106,25)-b)**2-9 > Q(25,4)
csmall = sum(Q(2,5)**(2*j)/factorial(2*j) for j in range(6))
csmall += Q(2,5)**12/factorial(12)/(1-Q(2,5)**2/(13*14))
assert csmall<Q(11,10)
s,_,e=sine_cosine(R-b)
assert s-e>Q(3,5)
upper = R*b*Q(18,5)*Q(11,10)/(Q(3,5)*Q(5,2))
assert upper < Q(5,2)

# The degree-one radial Dirichlet determinant changes sign in (1/4,3/10).
values = []
for btrial in [Q(1,4), Q(3,10)]:
    pt = hankel_phases(btrial,1)[1]
    values.append(oriented_radial_pair(pA[1], pt, sine_cosine(A-btrial)))
assert values[0][1] < 0 < values[1][0]
print("arbitrary inner geometry: Re S > 7; candidate bound < 5/2; resonant radius in (1/4,3/10)")

# Eliminate the continued collar entirely: every K in B_(1/3) has RMS |U|<4
# on the unit sphere by the outgoing DtN coercive estimate in the note.
p1 = hankel_phases(1,4)
s1 = sum(Q(2*l+1,1)/sum(x*x for x in p1[l]) for l in range(5))
last2 = sum(x*x for x in p1[4])
assert last2>=4*sum(x*x for x in p1[3])
s1 += (Q(9,3)+Q(8,9))/last2
assert s1<4
s,_,e = sine_cosine(Q(2,3))
assert s-e>Q(3,5)
assert b*4*Q(11,10)/(Q(3,5)*Q(5,2)) < 1
print("arbitrary inner geometry, incident-only budget: Re S > 7; candidate bound < 1")
