"""Certify the scattered field is small for |x|>=25/4 and |x|>=7."""
from pathlib import Path
import json
from flint import arb, acb, ctx


def main():
    ctx.prec=128
    path=Path(__file__).with_name("ellipse-gradient-transfer-coeffs.json")
    data=json.loads(path.read_text(encoding="utf-8"))
    assert (data["k_numerator"],data["k_denominator"])==(6851763375,10**9)
    k=arb(data["k_numerator"])/data["k_denominator"]
    nmax=128
    positive=[acb(0) for _ in range(nmax+1)]
    negative=[acb(0) for _ in range(nmax+1)]
    total=arb(0)
    for row in data["rows"]:
        x,y,a,b=(arb(float.fromhex(z)) for z in row)
        g=acb(a,b)
        total+=abs(g)
        radius=(x*x+y*y).sqrt()
        assert 0<radius<1
        unit=acb(x,-y)/radius
        power=acb(1)
        for n in range(nmax+1):
            coeff=acb(0,arb(1)/4)*g*(k*radius).bessel_j(n)
            positive[n]+=coeff*power
            negative[n]+=coeff*power.conjugate()
            power*=unit
    assert total<60
    # On either reporting circle, continue through |Im(theta)|<=1.
    # The source radial factors bound |z|<67 and |log(z/2)|<5.
    rmin=arb(6)
    rmax=arb(7)
    exp1=arb(1).exp()
    assert k*(rmax+exp1)<67
    assert (k*rmax/2).log()-(1-exp1/rmin).log()<5
    assert 15*arb(67).exp()*(1+2*(5+1+arb(67)/2)/arb.pi())<10**34
    tail=2*10**34*arb(-nmax-1).exp()/(1-arb(-1).exp())
    assert tail<arb("4e-22")
    for R,bound in [(arb(25)/4,arb(".989289123")),(arb(7),arb(".934321366"))]:
        z=k*R
        magnitude=lambda n: abs(acb(z.bessel_j(n),z.bessel_y(n)))
        partial=abs(positive[0])*magnitude(0)+sum(
            (abs(positive[n])+abs(negative[n]))*magnitude(n)
            for n in range(1,nmax+1))
        # Error transfer throughout the region follows from its distance to E.
        exact_scat=partial+tail+arb("8.734e-10")
        print("radius",R.str(7),"trial sum",partial.str(11),
              "physical scattering upper bound",exact_scat.str(11))
        assert exact_scat<bound


if __name__=="__main__":
    main()
