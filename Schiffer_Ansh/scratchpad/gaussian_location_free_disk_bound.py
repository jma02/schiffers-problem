"""Certify enclosing-disk bounds for the original normalized 96-point receiver."""
from math import factorial
from pathlib import Path
import sys

if len(sys.argv) > 1:
    sys.path.insert(0, sys.argv[1])
else:
    for parent in Path(__file__).resolve().parents:
        bundled = parent / ".publication" / "beam-validation-deps"
        if bundled.is_dir():
            sys.path.insert(0, str(bundled))
            break

from flint import acb, arb, ctx

ctx.prec = 128
count, order = 96, 20
one = arb(1)
cosines = [(2 * arb.pi() * n / count).cos() for n in range(count)]
unnormalized = [(36 * (c - 1)).exp() for c in cosines]
weights = [u / sum(unnormalized) for u in unnormalized]
autocorrelation = [sum(weights[n] * weights[(n + h) % count] for n in range(count))
                   for h in range(count)]


def radial_data(x):
    # On [0,x] J_0 is decreasing: the alternating J_1 series is positive
    # there since even its two-term lower bound is positive for x^2 < 8.
    assert x*x < 8 and x.bessel_j(0) > 0
    js = [x.bessel_j(n) for n in range(order + 1)]
    ys = [x.bessel_y(n) for n in range(order + 2)]
    assert all(j > 0 for j in js)
    assert ys[-1] < ys[-2] and ys[-2] < -1
    # Recurrence keeps Y_n decreasing below -1. The integral bound on J_n
    # and a geometric majorant now bound both tails of the kernel series.
    tail = 2 * (x/2)**(order+1) / factorial(order+1) / (-ys[-1]) / (1-x/(2*(order+2)))
    assert 0 < tail and tail < arb("1e-32")
    return js, ys, tail


def ceilings(x, t):
    js, ys, tail = radial_data(x)
    assert t > 0 and all(t*j-y > 0 for j,y in zip(js,ys))
    coefficients = [j/(t*j-y) for j,y in zip(js,ys)]
    kernels = [coefficients[0] +
               2*sum(coefficients[m]*cosines[(m*n) % count] for m in range(1,order+1))
               for n in range(count)]
    upper = [abs(z) + tail for z in kernels]
    mass = upper[0]
    center = sum(z*w for z,w in zip(upper,weights))
    dual = sum(z*q for z,q in zip(upper,autocorrelation))
    factor = (1+t*t).sqrt()
    return 4*factor*mass, 2*factor*(center+(mass*dual).sqrt())


def reciprocal_ceiling(x, choices):
    js, ys, tail = radial_data(x)
    t_minus = ys[0]/js[0]
    assert t_minus > 0 and all(t_minus*j-y > 0 for j,y in zip(js[1:],ys[1:]))
    minus = [arb(0)]+[2*j/(t_minus*j-y) for j,y in zip(js[1:],ys[1:])]
    answer = arb(0)
    for n in range(count):
        t_plus = arb(choices[min(n,count-n)])
        assert t_plus > t_minus
        plus = [(2 if m else 1)*j/(t_plus*j-y) for m,(j,y) in enumerate(zip(js,ys))]
        cp = [(1+cosines[(n*m)%count])/2 for m in range(order+1)]
        sp = [1-a for a in cp]
        def dot(indices,a,b):
            return sum(a[m]*b[m] for m in indices)
        even,odd=range(0,order+1,2),range(1,order+1,2)
        pe,po=dot(even,plus,cp),dot(odd,plus,sp)
        me,mo=dot(even,minus,sp),dot(odd,minus,cp)
        fp,fm=(1+t_plus*t_plus).sqrt(),(1+t_minus*t_minus).sqrt()
        ctr=abs(acb(1,-t_plus)*(pe-po)-acb(1,-t_minus)*(me-mo))
        # Both |N| and M have tails <= tail for either polarization.
        bound = 2*(ctr+fp*(pe+po+2*tail)+fm*(me+mo+2*tail))
        answer += weights[n]*bound
    return answer


def main():
    all_angles, _ = ceilings(arb(2),arb("6.36"))
    assert all_angles < arb("24.5653")
    print("Unit receiver mass, kR = 2:", all_angles)
    for x,t,limit in [("2","6.674","23.57756"),
                      ("2.05544","7.78656","24.56889")]:
        _, gaussian = ceilings(arb(x),arb(t))
        assert gaussian < arb(limit)
        print("Original 96-point Gaussian, kR =",x,"upper bound",gaussian)
    # Only the first few angles carry visible mass. Entries are exact
    # rational choices of the support parameter, not optimization steps.
    choices = ("13.31 13.40 13.69 14.21 15.00 16.19 17.97 20.77 25.58 "
               "35.07 60.56 130.86 142.16 94.89 52.44 32.86 22.99 "
               "17.35 14.17 12.38 11.43").split()
    choices += ["14"]*(count//2+1-len(choices))
    gaussian = reciprocal_ceiling(arb("2.12569"), choices)
    assert gaussian < arb("24.56883")
    print("With bilinear reciprocity, kR = 2.12569:",gaussian)
    gaussian = reciprocal_ceiling(arb("2.12609"), choices)
    assert gaussian < arb("24.57747")
    print("With bilinear reciprocity, kR = 2.12609:",gaussian)


if __name__ == "__main__":
    main()
