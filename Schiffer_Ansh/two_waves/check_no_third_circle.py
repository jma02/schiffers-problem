"""Exact integer checks for no-third-circle.md. Run with Python 3."""
Q = 10**12                  # denominator for radii
S = 10**32                  # denominator for coefficients
H = Q // 2
N = 23


def require(test):
    if not test:
        raise ArithmeticError("certificate failed")


def polynomial(x, m, u, v):
    # x/Q is the center, u/S and v/S are initial data.
    # Treat c as zero outside 0,...,N.
    c = [u, v] + [0]*(N+3)
    D = 4*x*x

    def rest(i):
        return (8*x*Q*i*(i+1)*c[i+1]
                + (D + Q*Q*(4*i*(i-1)+1-4*m*m))*c[i]
                + 8*x*Q*c[i-1] + 4*Q*Q*c[i-2])

    for i in range(N-1):
        c[i+2] = -rest(i) // (D*(i+1)*(i+2))
    # Coefficients of 4 Q^2 S times the equation multiplied by r^2.
    residual = sum(abs(D*(i+1)*(i+2)*c[i+2] + rest(i)) << (N+2-i)
                   for i in range(N+3))
    require(10**20*residual <= (D*S << (N+2)))
    return c[:N+1]


def advance(c):
    # Floor the endpoint values after multiplying by S.
    return (sum(v << (N-i) for i, v in enumerate(c)) >> N,
            sum((i*v) << (N-i) for i, v in enumerate(c)) >> (N-1))


def eval_numerator(c, p, q):
    # p/q in [0,1/2]. Return S*q^N times the value.
    t = c[N]
    scale = 1
    for i in reversed(range(N)):
        scale *= q
        t = t*p + c[i]*scale
    return t


def bracket(a, low, high, sign):
    for m in (1, 20):
        x = a
        u, v = 0, S
        while x + H < low:
            u, v = advance(polynomial(x, m, u, v))
            x += H
        require(0 <= low-x < high-x <= H and high-a < 7*Q)
        c = polynomial(x, m, u, v)
        for end, s in [(low, -1), (high, 1)]:
            val = eval_numerator(c, end-x, Q)
            require((s if m == 1 else sign)*val*10**15 > S*Q**N)


def exclude(c, d, p=0, q=2):
    # Interval [p/q,(p+1)/q]. The derivative bound for both true
    # solutions is 2. The midpoint error is less than 1/100000.
    den = 2*q
    for coeff in (c, d):
        val = abs(eval_numerator(coeff, 2*p+1, den))
        if val*100000*q > S*den**N*(100000+q):
            return q
    require(q < 4096)
    return max(exclude(c, d, 2*p, den), exclude(c, d, 2*p+1, den))


def main():
    bracket(19909881309400, 26197575607824, 26197575607834, 1)
    bracket(19909881309500, 26197575607925, 26197575607935, -1)
    print("Crossing bracket verified.")
    x = 26197575608000
    u = w = 0
    v = z = S
    depth = 0
    for j in range(1996):
        c = polynomial(x, 1, u, v)
        d = polynomial(x, 20, w, z)
        if j:  # First half-step is within pi of the common zero.
            depth = max(depth, exclude(c, d))
        u, v = advance(c)
        w, z = advance(d)
        x += H
    require(x > 1024*Q)
    require(max(map(abs, (u, v, w, z))) < 2*S)
    det = abs(u*z-v*w)
    require(100*det > 122*S*S)
    print("Largest dyadic denominator:", depth)
    print("Endpoint times 10^12:", x)
    print("Floor of 100 times the approximate absolute determinant:",
          100*det//S**2)


if __name__ == "__main__":
    main()
