"""Rational enclosures for cylindrical Bessel functions and the two mode sums."""

from fractions import Fraction as F


def scale(x, interval):
    a, b = interval
    return min(x*a, x*b), max(x*a, x*b)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def mul(x, y):
    values = [u*v for u in x for v in y]
    return min(values), max(values)


def max_square(x):
    return max(x[0]**2, x[1]**2)


def ln_bounds(x):
    # ln x = 2 arctanh((x-1)/(x+1)).
    t = (x-1)/(x+1)
    value = 2*sum(t**(2*j+1)/(2*j+1) for j in range(25))
    error = 2*abs(t)**51/(51*(1-t*t))
    return value-error, value+error


def gamma_bounds():
    # H_n-ln(n+1) <= gamma <= H_n-ln(n), and ln(1+1/n)<1/n.
    harmonic = sum(F(1, j) for j in range(1, 2049))
    low, high = scale(11, ln_bounds(F(2)))
    return harmonic-high-F(1, 2048), harmonic-low


def pi_bounds():
    # Machin's identity for pi and the alternating arctangent series.
    def atan(t):
        value = sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(12))
        return value, value+t**25/25
    return add(scale(16, atan(F(1, 5))), scale(-4, atan(F(1, 239))))


# Rounding these rigorous intermediate constants makes rational work faster.
gl, gu = gamma_bounds()
assert F("0.5769") < gl < gu < F("0.5775")
GAMMA = (F("0.5769"), F("0.5775"))
pl, pu = pi_bounds()
assert F("3.14159") < pl < pu < F("3.14160")
TAU = (2/F("3.14160"), 2/F("3.14159"))


def regular(n, x):
    z = x*x/4
    t = F(1)
    for j in range(1, n+1):
        t *= x / (2*j)
    value = t
    for m in range(20):
        t *= -z / ((m+1)*(m+n+1))
        value += t
    return value-t*z/(21*(21+n)), value


def neumann(x, degree):
    z = x*x/4
    # S and x S' in pi Y0/2 = (log(x/2)+gamma) J0 + S.
    h = F(0)
    t = F(-1)
    s = F(0)
    ds = F(0)
    for m in range(1, 21):
        h += F(1, m)
        t *= -z/m**2
        s += h*t
        ds += 2*m*h*t
    rem = -t*z/21**2*(h+F(1, 21))
    srange = (s, s+rem)
    dsrange = (ds, ds+42*rem)
    log_term = add(ln_bounds(x/2), GAMMA)
    j0 = regular(0, x)
    j1 = regular(1, x)
    y0 = mul(TAU, add(mul(log_term, j0), srange))
    y1 = mul(TAU, add(mul(log_term, j1), scale(-1/x, add(j0, dsrange))))
    values = [y0, y1]
    for n in range(1, degree):
        values.append(add(scale(2*n/x, values[-1]), scale(-1, values[-2])))
    return values


def check(a, r, eta):
    cutoff = 8
    ya = neumann(a, cutoff)
    yr = neumann(r, cutoff)
    assert ya[0][0] > 0 and ya[1][1] < 0
    first = second = F(0)
    for n in range(cutoff+1):
        jl, ju = regular(n, a)
        assert jl > 0
        ml = -ya[n][1]
        q = ml/(ju if ml >= 0 else jl)
        assert q+eta > 0
        size = max_square(regular(n, r))+max_square(yr[n])
        if n < cutoff:
            w = (1 if n == 0 else 2)/(q+eta)
        else:
            assert q > 0
            # Both majorant tails decay with successive ratio < 1/2.
            w = 4/q
        first += w
        second += w*size
    bound = (1+eta**2)*first*second
    assert bound < 1
    assert regular(1 if r < 4 else 2, r)[0] > 0
    return float(bound)


if __name__ == "__main__":
    for a, r, eta in ((F(9,10), F(19,5), F(3,2)), (F(21,20), F(51,10), F(17,10))):
        print(f"ka={a}, kR={r}, upper bound on scattered intensity: {check(a, r, eta):.9f}")
