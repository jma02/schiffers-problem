"""Interval check for the 3D sound-soft unit-frequency canonical-guard example.

F_x(mu)=sum_l (2l+1) b_l(x) P_l(mu), b_l=i J_{l+1/2}(x)/H_{l+1/2}(x).
Writing S_l=1+2i b_l, Legendre orthogonality yields the real guard difference
divided by 4*pi as -sum_l (2l+1) Im(conj(S_l(R))*S_l(r))/2.
"""
from flint import acb, arb, ctx
from math import factorial


def modes(radius, cutoff=60):
    x=arb(radius)
    assert 0 < x <= 20
    hankels=[]
    for l in range(cutoff+1):
        nu=arb(l)+arb(1)/2
        hankels.append(acb(x.bessel_j(nu),x.bessel_y(nu)))
    edge=hankels[-1].imag
    assert edge < hankels[-2].imag < 0 and (2*cutoff+1)/x-1 >= 5
    # The order recurrence gives |Y_{cutoff+1/2+j}| >= |edge| * 5^j.
    # The plane-Legendre integral gives |j_l(x)|<=1, hence
    # |J_{l+1/2}(x)| <= sqrt(2x/pi) < 4. Sum the two geometric moments.
    tail=4/abs(edge)*((2*cutoff+1)*arb(5)/4+arb(10)/16)
    phases=[-h.conjugate()/h for h in hankels[:-1]]
    coefficients=[(2*l+1)*acb(0,1)*h.real/h for l,h in enumerate(hankels[:-1])]
    box=acb(arb(0,tail),arb(0,tail))
    forward=sum(coefficients)+box
    backward=sum((-1)**l*v for l,v in enumerate(coefficients))+box
    # Wronskian: b_l'(x)=2/(pi*x*H_{l+1/2}(x)^2).
    ratio=arb(1)/25
    d_tail=(2/(arb.pi()*x*abs(edge)**2)
            *((2*cutoff+1)/(1-ratio)+2*ratio/(1-ratio)**2))
    back_der=(sum((-1)**l*(2*l+1)*2/(arb.pi()*x*h**2)
                  for l,h in enumerate(hankels[:-1]))
              +acb(arb(0,d_tail),arb(0,d_tail)))
    return phases,forward,backward,tail,back_der


def compare(guard,inner):
    outer_phase,outer_forward,outer_back,outer_tail,_=modes(guard)
    inner_phase,inner_forward,inner_back,inner_tail,back_der=modes(inner)
    difference=-sum((2*l+1)*(a.conjugate()*b).imag/2
                    for l,(a,b) in enumerate(zip(outer_phase,inner_phase)))
    # Since |S_l|=1, |Im(conj(S_R) S_r)| <= |S_R-1| + |S_r-1|,
    # and |S_x-1|=2 |b_l(x)|.
    difference+=arb(0,outer_tail+inner_tail)
    mismatch=abs(inner_back-outer_back)
    print("Guard and inner radii",guard,inner)
    print("L_f(g)-L_f(f), divided by 4pi:",difference.str(15))
    print("F_R(d), F_r(d):",outer_forward.str(13),inner_forward.str(13))
    print("F_R(-d), F_r(-d):",outer_back.str(13),inner_back.str(13))
    print("Complex backscatter mismatch magnitude:",mismatch.str(13))
    slope=2*(inner_back.conjugate()*back_der).real
    print("d |F_r(-d)|^2 / dr:",slope.str(12))
    return difference,mismatch,slope


def multiply_mu(b):
    out=[acb(0) for _ in range(len(b)+1)]
    for l,v in enumerate(b):
        term=v/(2*l+1)
        out[l+1]+=(l+1)*term
        if l>0:
            out[l-1]+=l*term
    return out


def transverse_one():
    """Translate B17 by one perpendicular to d, within B20."""
    a,forward_a,_,ta,_=modes(20)
    b,forward_b,_,tb,_=modes(17)
    A=[(2*l+1)*(v-1)/acb(0,2) for l,v in enumerate(a)]
    B=[(2*l+1)*(v-1)/acb(0,2) for l,v in enumerate(b)]
    ma,mb=sum(abs(v) for v in A),sum(abs(v) for v in B)
    product_error=2*(ma*tb+mb*ta+ta*tb)
    # Azimuthal integration of the translation gives J0(sqrt(1-mu^2)).
    # Integrate its Taylor polynomial exactly using Legendre orthogonality.
    terms=B
    integral=acb(0)
    order=12
    for j in range(order+1):
        integral+=((-1)**j*sum(2*v.conjugate()*u/(2*l+1)
                               for l,(v,u) in enumerate(zip(A,terms)))
                   /(4**j*factorial(j)**2))
        quadratic=multiply_mu(multiply_mu(terms))
        terms=[x-y for x,y in zip(terms+[acb(0),acb(0)],quadratic)]
    # The alternating J0 tail stays below its first omitted term pointwise.
    kernel_error=2*ma*mb/(4**(order+1)*factorial(order+1)**2)
    relative=(forward_a-forward_b).real-integral.imag+arb(0,product_error+kernel_error)
    print("At unit transverse translation, guard difference / (4pi):",relative.str(15))
    assert relative < arb("-3.5079")


if __name__=="__main__":
    ctx.prec=128
    reversal,target,slope=compare(20,17)
    assert reversal > arb("9.22298")
    assert 2 < target < 4
    assert slope>0
    transverse_one()
    ordinary,_,_=compare(10,7)
    assert ordinary < -8
