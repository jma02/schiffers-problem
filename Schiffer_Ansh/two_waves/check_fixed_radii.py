"""Direct truncated series of (5) modulo a prime, independent of the peeling step.

Run with Python 3. Tests finite examples only. No numerical tolerance.
"""
from itertools import product
from collections import Counter

P = 1000000007
C = (17, 50, 174, 546, 1573)
counts = Counter()


def inv(x):
    assert x % P
    return pow(x, -1, P)


def predict(history, extension, radii):
    """Return predicted degree and ordinary leading coefficient of (5)."""
    h = len(extension)
    m = 0
    while m < h//2 and extension[m] == extension[-1-m]:
        m += 1
    if not m:
        counts["first-last"] += 1
        return 0, (C[extension[0]]-C[extension[-1]]) % P
    right = extension[::-1]
    u, v = history[-1], extension[0]
    U, V = C[u], C[v]
    if right[1] != u:
        counts["immediate"] += 1
        z = C[right[1]]
        add = C[extension[m]]-z if m == 1 and h > 3 else 0
        return 1, (-radii[v]*inv(U-V)**2*((U-z)**2*inv(z-V)+add)) % P
    b = 0
    for w in history[::-1]:
        if w != (u, v)[b % 2]:
            break
        b += 1
    assert b
    H, E = C[(u, v)[(b-1) % 2]], C[(u, v)[b % 2]]
    ratio = 1
    if b < len(history):
        W = C[history[-b-1]]
        ratio = (W-E)*inv(W-H) % P
    gamma = 1 if b % 2 == 0 else radii[u]*inv(radii[v]) % P
    q0 = (U-V)*gamma*ratio**2 % P
    a = next((i for i in range(1, m) if right[i-1] != right[i+1]), None)
    if a is not None:
        X, Y, Z = (C[i] for i in right[a-1:a+2])
        extra = C[extension[m]]-Z if m == a+1 and h > 2*m+1 else 0
        order, value = a+1, ((X-Z)**2*inv(Z-Y)+extra) % P
        case = "break"
    elif h > 2*m+1:
        order, value = m, (C[extension[m]]-C[right[m]]) % P
        case = "unequal"
    else:
        order, value = 2*b+2, 0
        case = "alternating"
    if order == 2*b+1:
        counts[case+"-tie"] += 1
        value += q0
    elif order > 2*b+1:
        counts[case+"-initial"] += 1
        order, value = 2*b+1, q0
    else:
        counts[case+"-terminal"] += 1
    for i in range(order):
        value = -value*radii[(v, u)[i % 2]]*inv(U-V)**2 % P
    return order, value


def direct(history, extension, radii, n):
    """Evaluate the original bracket sum with truncated series through t^n."""
    def sub(a, b):
        return [(x-y) % P for x, y in zip(a, b)]

    def mul(a, b):
        return [sum(a[i]*b[j-i] for i in range(j+1)) % P for j in range(n+1)]

    def step(x, d, label):
        c, s = C[label], radii[label]
        first = inv(x[0]-c)
        # Series for 1/(x-c).
        reciprocal = [first]
        for j in range(1, n):
            reciprocal.append(-first*sum(x[i]*reciprocal[j-i]
                                          for i in range(1, j+1)) % P)
        reciprocal = (reciprocal+[0])[:n+1]
        y = [c]+[s*a % P for a in reciprocal[:n]]
        der = [0]+[-s*a % P for a in mul(reciprocal, reciprocal)[:n]]
        return y, mul(der, d)

    zero = [0]*(n+1)
    one = [1]+[0]*n
    x = [C[history[0]]]+[0]*n
    for label in history[1:]:
        x, _ = step(x, one, label)
    d, x0, result = one, x, zero
    for label in extension:
        y, e = step(x, d, label)
        result = sub(result, sub(mul(e, x), mul(d, y)))
        x, d = y, e
    return sub(result, sub(x, mul(d, x0)))


def check(history, extension, radii):
    n, c = predict(history, extension, radii)
    got = direct(history, extension, radii, n)
    assert got == [0]*n+[c], (history, extension, radii, n, c, got)
    assert c, (history, extension, radii, "zero test coefficient")


def quadrilateral():
    # The four-vertex identity (6), after translation to center zero.
    for x, y, d, e, s in product((2, 3, -5, 7), repeat=5):
        f, g = s*inv(x), s*inv(y)
        dx, dy = -s*d*inv(x)**2, -s*e*inv(y)**2
        lhs = (d-e)*(f-g)+(dx-dy)*(y-x)
        rhs = -s*(x-y)**2*inv(x*y)*(d*inv(x)+e*inv(y))
        assert (lhs-rhs) % P == 0


def main():
    quadrilateral()
    for radii in ((1,)*5, (3, 5, 7, 11, 13)):
        for b in (1, 2, 3, 4, 8, 15):
            for prefix in ((), (4,)):
                history = prefix+tuple(i % 2 for i in reversed(range(b)))
                for m in (1, 2, 3, 4, 5, 6, 9, 17, 31):
                    start = tuple(1-i % 2 for i in range(m))
                    # Full palindrome, no break.
                    check(history, start+((1, 0)[m % 2],)+start[::-1], radii)
                    # No break but a nontrivial core.
                    check(history, start+(2, 3, (1, 0)[m % 2])+start[::-1], radii)
                    # Break just before the core.
                    check(history, start+(2,)+start[::-1], radii)
                    check(history, start+(3, 0, 2)+start[::-1], radii)
                    # Break before the last paired step.
                    shifted = start+(2,)
                    check(history, shifted+(3,)+shifted[::-1], radii)
        for h in (3, 5, 7):
            for ext in product(range(3), repeat=h):
                if 0 == ext[0] or any(i == j for i, j in zip(ext, ext[1:])):
                    continue
                check((3, 1, 0), ext, radii)
    assert counts["break-tie"] and counts["unequal-tie"]
    print("1024 quadrilateral tests and", sum(counts.values()), "direct series tests passed")
    print(dict(counts))


if __name__ == "__main__":
    main()
