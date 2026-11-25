"""A simple zero of the exact Gaussian scalar difference for eccentric disks."""

import math
from fractions import Fraction as Q

import numpy as np

from gaussian_scalar_disk_certificate import beam_modes
from hard_shell_annulus_certificate import Box


ORDER = 64
SERIES_ERROR = Q(1, 10**50)


def rational_box(left, right=None):
    right = left if right is None else right
    return Box(np.nextafter(float(left), -np.inf), np.nextafter(float(right), np.inf))


def constants():
    def arctan(q):
        return sum((-1)**j*Q(1, q**(2*j+1)*(2*j+1)) for j in range(50))
    pi = 16*arctan(5)-4*arctan(239)
    log2 = 2*sum(Q(1, 3**(2*j+1)*(2*j+1)) for j in range(60))
    assert 20*Q(1, 5**101) < SERIES_ERROR
    assert 3*Q(1, 3**121) < SERIES_ERROR
    n = 1024
    gamma = (sum(Q(1,j) for j in range(1,n+1))-10*log2-Q(1,2*n)
             +Q(1,12*n**2)-Q(1,120*n**4)+Q(1,252*n**6)
             -Q(1,240*n**8)+Q(1,132*n**10))
    # The next Euler-Maclaurin term bounds the remainder with the indicated sign.
    offset = Q(691,32760*n**12)+10*SERIES_ERROR
    return pi, log2, gamma, offset


def complex_modes(radius):
    pi, log2, gamma, gamma_error = constants()
    half = Q(radius,2)
    js = []
    lead = Q(1)
    for m in range(ORDER+2):
        term = total = lead
        for j in range(1,101):
            term *= -half**2/(j*(j+m))
            total += term
        js.append(total)
        lead *= half/(m+1)
    raw_tail = half**202/math.factorial(101)**2
    assert 10000*raw_tail < SERIES_ERROR
    term, harmonic, corr, dcorr = Q(1), Q(0), Q(0), Q(0)
    for j in range(1,101):
        term *= -half**2/j**2
        harmonic += Q(1,j)
        corr -= harmonic*term
        dcorr -= harmonic*term*2*j/radius
    assert radius in (1,8,16,32)
    log_gamma = (radius.bit_length()-2)*log2+gamma
    y0 = (2/pi)*(log_gamma*js[0]+corr)
    y1 = -(2/pi)*(js[0]/radius-log_gamma*js[1]+dcorr)
    # |J_0|,|J_1|<=1; |Y_0|,|Y_1|<2 follows from the rational centers.
    assert max(abs(y0),abs(y1))<1
    seed_error = 2*gamma_error+100*SERIES_ERROR
    # Propagate both exact rational initial coefficients before interval conversion.
    first, second = (Q(1),Q(0)), (Q(0),Q(1))
    ys = []
    for m in range(ORDER+2):
        a,b = first
        center = a*y0+b*y1
        error = (abs(a)+abs(b))*seed_error
        ys.append(rational_box(center-error, center+error))
        first, second = second, (Q(2*(m+1),radius)*second[0]-first[0],
                                 Q(2*(m+1),radius)*second[1]-first[1])
    m = ORDER+1
    assert ys[m].hi < ys[m-1].lo < -1
    # The Poisson integral bounds |J_m(radius)| by both 1 and (radius/2)^m/m!.
    numerator = min(Q(1),half**m/math.factorial(m))
    assert 2*numerator/Q(float(-ys[m].hi))/(1-1/(Q(2*m,radius)-1)) < Q(1,10**22)
    modes = []
    for m,y in enumerate(ys[:ORDER+1]):
        j = rational_box(js[m]-SERIES_ERROR,js[m]+SERIES_ERROR)
        norm = j.square()+y.square()
        modes.append((j.square()/norm,-j*y/norm))
    return modes


def add(z,w):
    return z[0]+w[0], z[1]+w[1]


def mul(z,w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def scale(z,a):
    return z[0]*a,z[1]*a


def fourier_weights(x,y):
    # Vectorize over signed Fourier order. x,y are dimensionless relative focus.
    orders = np.arange(-ORDER-1,ORDER+2)
    abs_orders = abs(orders)
    first = ((13+y)/2,x/2)
    second = ((13-y)/2,x/2)
    product = mul(first,second)
    def powers(z):
        re,im = [Box(1)],[Box(0)]
        for m in range(1,ORDER+2):
            a,b = scale(mul((re[-1],im[-1]),z),Box(1)/m)
            re.append(a)
            im.append(b)
        return [Box([a.lo for a in seq],[a.hi for a in seq]) for seq in (re,im)]
    positive,negative = powers(first),powers(second)
    lead = tuple(Box(np.where(orders>=0,p.lo[abs_orders],n.lo[abs_orders]),
                     np.where(orders>=0,p.hi[abs_orders],n.hi[abs_orders]))
                 for p,n in zip(positive,negative))
    total = term = lead
    for j in range(1,121):
        term = scale(mul(term,product),Box(1)/(j*(abs_orders+j)))
        total = add(total,term)
    for z in (first,second):
        assert (z[0].square()+z[1].square()).hi < 20**2
    assert 2*Q(20**242,math.factorial(121)**2) < Q(1,10**65)
    normalizer = beam_modes(6.5,6.5)[0]
    return tuple(a.widen(1e-65)/normalizer for a in total)


def disk_value(modes,x,y):
    weights = fourier_weights(x,y)
    base = ORDER+1
    value,dx,dy = [(Box(0),Box(0)) for _ in range(3)]
    for m in range(-ORDER,ORDER+1):
        def weight(delta):
            return tuple(part[base+m+delta] for part in weights)
        coefficient = scale(modes[abs(m)],(-1)**(abs(m)%2))
        value = add(value,mul(coefficient,weight(0)))
        left,right = weight(-1),weight(1)
        sum_re,sum_im = add(left,right)
        dx = add(dx,mul(coefficient,(-sum_im/2,sum_re/2)))
        dy = add(dy,mul(coefficient,scale(add(left,scale(right,-1)),.5)))
    return [[a.widen(1e-22) for a in z] for z in (value,dx,dy)]


def main():
    x,y = rational_box(Q(676470613,10**8)),rational_box(Q(1296216766,10**8))
    outer_modes,inner_modes = complex_modes(16),complex_modes(1)
    forward = [sum(((2 if m else 1)*coefficient[0] for m,coefficient in enumerate(modes)),
                   Box(0)).widen(1e-22) for modes in (outer_modes,inner_modes)]
    assert forward[0].lo > forward[1].hi+10
    print("normalized forward real parts", [(a.lo,a.hi) for a in forward])
    outer,inner = disk_value(outer_modes,x,y),disk_value(inner_modes,x,y+6)
    vals,dx,dy = [[a-b for a,b in zip(v,w)] for v,w in zip(outer,inner)]
    derivative = [[dx[0],dy[0]],[dx[1],dy[1]]]
    inverse = np.linalg.inv(np.array([[(a.lo+a.hi)/2 for a in row] for row in derivative]))
    inverse_norm = max(sum((Box(abs(a)) for a in row),Box(0)).hi for row in inverse)
    def magnitude(a):
        return float(max(abs(a.lo),abs(a.hi)))
    residual = max(magnitude(sum((a*b for a,b in zip(row,vals)),Box(0))) for row in inverse)
    defect = 0
    for row_index,row in enumerate(inverse):
        e = Box(0)
        for col in range(2):
            val = sum((row[j]*derivative[j][col] for j in range(2)),Box(0))
            e += magnitude((row_index==col)-val)
        defect = max(defect,float(e.hi))
    # Global bound for each of the scalar's second partial derivatives.
    hessian = Box(2e-22)
    for modes in (outer_modes,inner_modes):
        for m,(re,im) in enumerate(modes):
            hessian += (2 if m else 1)*(Box(magnitude(re))+magnitude(im))
    radius = 3e-7
    contraction = Box(defect)+4*Box(radius)*hessian*inverse_norm
    assert contraction.hi < .25 and residual < (1-contraction.hi)*radius
    print("inverse norm, Newton step, linear defect, Hessian bound, contraction:",
          inverse_norm,residual,defect,hessian.hi,contraction.hi)
    print("root in max-norm 3.0e-7 of (6.76470613, 12.96216766)")


if __name__ == "__main__":
    main()
