"""Open C² graph and frequency radii for the all-direction soft trilobe certificate."""
import math
import runpy
from pathlib import Path
import numpy as np

module = runpy.run_path(
    str(Path(__file__).with_name("trilobe-all-incidences-conormal.py")),
    init_globals={"LOW_FREQUENCY": True},
)
arb, C, N, M, scales, k, hankel = (module[s] for s in ("arb", "C", "N", "M", "scale", "k", "hankel"))
radial_min = arb(87) / 100
radial_max = arb(29) / 20
hankel_bounds = list(map(abs, hankel(k * radial_min, N + 4)))
weights = [
    abs(scales[n]) * sum(abs(C[f][n][m]) for f in ("cos", "sin") for m in range(M + 1))
    for n in range(N + 1)
]


def derivatives(j, ell):
    """Sup |∂θ^ell ∂r^j T| for .87≤r≤1.45, all incidences."""
    angle = k * radial_max
    regular = k**j * [1, j + angle, j*j + 2*j*angle + angle + angle**2][ell]
    outgoing = sum(
        weights[n] * n**ell * (k/2)**j
        * sum(math.comb(j,i) * hankel_bounds[abs(n-j+2*i)] for i in range(j+1))
        for n in range(N+1)
    )
    return regular + outgoing


def main():
    nt,nd=1152,1320
    h,g=arb.pi()/nt,arb.pi()/nd
    a=module["A"]
    eps=module["EPS"]
    grid=module["GRID"]
    tiny=arb(1)/10**12
    _,jtail,qtail=module["check_envelopes"]()
    table=np.array(module["incidence_grid"](nd),dtype="int64")
    largest=slope=0
    previous=None
    for j in range(nt+1):
        row,_=module["row"](j,nt,table,jtail,qtail)
        largest=max(largest,module["maxsecond"](row))
        if previous is not None:
            slope=max(slope,module["maxsecond"](row-previous))
        previous=row
    # Independent centered second differences were certified in the three wall logs.
    ct=(1250+4*tiny/h**2)/(1-arb(5)/24*(a*h)**2-(M*g)**2/8)
    cd=(1250+4*tiny/g**2)/(1-arb(5)/24*(M*g)**2-(a*h)**2/8)
    intp=(h*h*ct+g*g*cd)/8+2*tiny
    q0=arb(largest)/grid+2*eps+intp
    q1=((arb(slope)/grid+4*eps+2*tiny)/h+h*ct)/(1-M*g/2)+tiny
    # The incidence remainder after the theta projection has derivative at most
    # 651·325^ell·qtail. The pure theta-strip tail is also evaluated here.
    s=arb(1)/2; eta=arb(3)/25*(3*s).cosh(); zmin=k*(1-eta);y=k*eta
    B=[2*y.exp()+2/(arb.pi()*zmin)]*2
    for m in range(1,N+1): B.append(2*m/zmin*B[-1]+B[-2])
    Qstrip=k*s.cosh()*(k*(1+eta)*s.cosh()).exp()+sum(
        k/2*weights[m]*(m*s).cosh()*(B[abs(m-1)]+B[m+1]) for m in range(N+1))
    assert all(module["cosine_tail"](Qstrip,a,j)+(2*a+1)*a**j*qtail<tiny
               for j in (1,2))
    q2=ct+tiny
    print("wall trial and its first two angular derivatives",*(float(x.upper()) for x in (q0,q1,q2)),flush=True)
    D = {(j,l): derivatives(j,l) for j,l in [(2,0),(2,1),(2,2),(3,0),(3,1),(4,0)]}
    d1,d2=arb(39)/100,arb(117)/100
    b0=D[2,0]
    b1=D[2,1]+d1*D[3,0]
    b2=D[2,2]+2*d1*D[3,1]+d1*d1*D[4,0]+d2*D[3,0]
    radius=arb(25)/10**9
    W = [
        q0 + radius*b0/2,
        q0+q1 + radius*(2*b0+b1)/2,
        q0+2*q1+q2 + radius*(4*b0+4*b1+b2)/2,
    ]
    for jl,x in D.items(): print("trial derivative",jl,float(x.upper()))
    print("three residual deformation constants", *(float(x.upper()) for x in W))
    # Original F_j are bounded by the validated 1e-9 row threshold,
    # hence the published A0 and E0 are still valid before deformation.
    A_increase=(2481*W[0]+358*W[1]+arb(331)/1000*W[2])*radius
    E_increase=(32*W[0]+arb(8).sqrt()/2*(67*W[0]+13*W[1]))*radius
    extra=A_increase+D[2,0]*radius
    print("shape radius",float(radius),"extra divided/derivative error",float(extra.upper()),
          "extra outer field error",float(E_increase.upper()))
    assert extra < arb(25)/10000
    assert E_increase < arb(9)/1000
    assert arb(112)/100+radius<arb(113)/100 and arb(88)/100-radius>radial_min
    near_area=arb.pi()/24*(radial_max**2-(arb(88)/100-radius)**2)
    area=arb.pi()*(1+(arb(3)/25)**2/2+2*(arb(112)/100)*radius+radius**2)
    print("near-sector area", float(near_area.upper()), "perturbed true area",float(area.upper()))
    assert near_area < arb.pi()*(arb(24)/10)**2/k**2
    assert area < 8*arb.pi()*(arb(24)/10)**2/k**2


if __name__=="__main__":
    main()
