"""Interval check of the two real Gram eigenvalue slopes for a translating soft sphere."""
from flint import acb, arb, ctx
from math import prod


def main():
    ctx.prec = 160
    a = arb(1) / 20
    f = []
    for ell in range(16):
        nu = arb(ell) + arb(1)/2
        j, y = a.bessel_j(nu), a.bessel_y(nu)
        f.append(acb(0, 1)*(2*ell+1)*j/acb(j, y))
    # Integrate (1-mu)|F|^2 by Legendre orthogonality and its three-term recurrence.
    average = sum(abs(c)**2/(2*i+1) for i, c in enumerate(f))
    for ell, (c, next_c) in enumerate(zip(f, f[1:])):
        average -= 2*(ell+1)*(c*next_c.conjugate()).real/((2*ell+1)*(2*ell+3))
    e = len(f)
    ratio = arb(2*e+3)*a*a/(2*e+1)**3
    tail = a*(2*e+1)*a**(2*e)/(prod(range(1, 2*e, 2))**2*(1-ratio))
    average += arb(0,tail*(2*sum(abs(c) for c in f)+tail))
    back = abs(sum((-1)**i*c for i,c in enumerate(f))) + arb(0,tail)
    trace = 8*arb.pi()*average
    split = 8*arb.pi()*back
    weak, strong = (trace-split)/2, (trace+split)/2
    assert trace > 0 and weak < 0 and strong > 0
    print("trace, smaller and larger Gram eigenvalue slopes")
    print(trace.str(13), weak.str(13), strong.str(13))


if __name__ == "__main__":
    main()
