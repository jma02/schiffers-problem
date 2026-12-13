"""Check (8)-(9) with the exact partial waves of one shrinking disk.

The input is J_2(r) exp(2 i theta), the disk center is P=2, and k=1.
This tests the source and contour identities, not a matching configuration.
Requires mpmath.
"""

import mpmath as mp

mp.mp.dps = 55
i = mp.j
P = mp.mpf(2)
b = mp.besseljzero(2, 1)
z = P + mp.mpc("0.015", "0.01")
v = b*b/z
r = mp.sqrt((z-P)*(v-P))
phase = (z-P)/r
J, H = mp.besselj, mp.hankel1
modes = range(-6, 7)
count = 80
angles = [mp.exp(2*i*mp.pi*j/count) for j in range(count)]
basis = {l:[w**l for w in angles] for l in modes}
at_test = {l:J(l,r)*phase**l for l in modes}


def check(eps):
    # Translation coefficients in signed cylindrical orders.
    a = {l:J(2-l,P) for l in modes}
    outgoing = {l:-a[l]*J(l,eps)/H(l,eps) for l in modes}
    # The continued outgoing basis changes by -2 J_l(r) exp(i l theta).
    jump = -2*sum(outgoing[l]*at_test[l] for l in modes)

    def deriv(fun, l):
        return (fun(l-1,eps)-fun(l+1,eps))/2

    q = {l:a[l]*deriv(J,l)+outgoing[l]*deriv(H,l) for l in modes}
    flux = mp.mpf(0)
    change = mp.mpc(0)
    ds = 2*mp.pi*eps/count
    for j,w in enumerate(angles):
        value = sum(q[l]*basis[l][j] for l in modes)
        kernel = J(0,mp.sqrt((z-P-eps*w)*(v-P-eps/w)))
        change += i/2*kernel*value*ds
        flux += abs(value)*ds

    # Compare the exact half-turn of the Hankel series with integration
    # of the continued kernel against the physical normal derivative.
    assert abs(change-jump)/flux < mp.mpf("1e-41")
    # J_2(P) is positive, so the limiting direction is +1.
    error = abs(jump/flux-i/2*J(0,r))
    return abs(change-jump)/flux, error


if __name__ == "__main__":
    last = mp.inf
    for power in (10, 20, 40, 80):
        residual, error = check(mp.exp(-power))
        assert error < last
        last = error
        print("log radius", -power, "relative identity error",
              mp.nstr(residual, 4), "distance to limit", mp.nstr(error, 5))
    assert last < mp.mpf("0.012")
