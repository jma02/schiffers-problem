"""Check the two leading terms of (8) on the exact unit-disk series.

Use k = 2, p = 1 and plane exp(W-Z). The conjugate plane is exp(Z-W)
on the physical slice. Evaluate each on its growing lifted ray.
The script uses mpmath. The proof does not use this numerical check.
"""
import mpmath as mp

mp.mp.dps = 55
radii = (40, 80, 160, 320)
max_order = 3*max(radii)
J = [mp.besselj(n, 2) for n in range(max_order+1)]
H = [mp.hankel1(0, 2), mp.hankel1(1, 2)]
for n in range(1, max_order+1):
    H.append(n*H[-1]-H[-2])


def normalized_derivative(y, sign, cutoff):
    # For W=y, Z=1/y the radial coordinate sqrt(ZW) is one.
    # The radial function is H_n(2r) and W*d_W=(r*d_r+t*d_t)/2
    # with t=W/r. For the incoming field conjugate the Hankel factors.
    y = mp.mpf(y)
    terms = []
    for n in range(-cutoff, cutoff+1):
        m = abs(n)
        radial = mp.mpf(m)/2-H[m+1]/H[m]
        if sign < 0:
            radial = radial.conjugate()
        coefficient = J[m] * (-1 if n < 0 and m % 2 else 1)
        terms.append(-coefficient*(sign*y)**n*(radial+mp.mpf(n)/2))
    return mp.fsum(terms)/(y*mp.exp(sign*(y-1/y)))


print("sign  radius  scaled correction (limit -2)")
for sign in (1, -1):
    errors = []
    for r in radii:
        y = sign*r
        value = normalized_derivative(y, sign, 3*r)
        other = normalized_derivative(y, sign, 5*r//2)
        assert abs(value-other) < mp.mpf("1e-15")
        # p*(z'/sigma - z''/sigma^2), z(y) = 1/y, sigma = sign.
        correction = (value+mp.mpf(sign)/y**2)*y**3
        errors.append(abs(correction+2))
        print(sign, r, mp.nstr(correction, 12))
    assert all(x > y for x, y in zip(errors, errors[1:]))
    assert errors[-1] < mp.mpf("0.04")
