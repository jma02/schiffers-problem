"""Pointwise physical field and gradient transfer for the fixed 2:1 ellipse."""
from pathlib import Path
import importlib.util
import json
import sys


HERE = Path(__file__).resolve().parent
DATA = HERE / "ellipse-gradient-transfer-coeffs.json"


def generate():
    """Select a candidate. Validation subsequently reads only the stored dyadics."""
    spec = importlib.util.spec_from_file_location("trial", HERE/"ellipse-flux-check.py")
    trial = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(trial)
    xs,ys,gs = trial.init(6.851763375)
    rows = [[float(z).hex() for z in (x,y,g.real,g.imag)] for x,y,g in zip(xs,ys,gs)]
    data = {"k_numerator":6851763375,"k_denominator":10**9,
            "columns":["source_x","source_y","weight_real","weight_imag"],"rows":rows}
    with DATA.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=1)
        stream.write("\n")


def verify():
    from flint import arb, acb, ctx
    ctx.prec=100
    data=json.loads(DATA.read_text(encoding="utf-8"))
    assert (data["k_numerator"],data["k_denominator"]) == (6851763375,10**9)
    k=arb(data["k_numerator"])/data["k_denominator"]
    sources=[]
    for row in data["rows"]:
        x,y,a,b=(arb(float.fromhex(z)) for z in row)
        sources.append((x,y,acb(a,b)))
    assert len(sources)==96
    A=sum(abs(g) for _,_,g in sources)
    rs=arb(71)/100
    aa,bb=(3*rs+1/rs)/4,(3*rs-1/rs)/4
    assert all((x/aa)**2+(y/bb)**2<1 for x,y,_ in sources)
    assert A<60 and k<7
    grid=1024
    e=arb(0)
    for j in range(grid):
        t=2*arb.pi()*j/grid
        x,y=t.cos(),t.sin()/2
        f=acb(0,k*x).exp()
        for sx,sy,g in sources:
            z=k*((x-sx)**2+(y-sy)**2).sqrt()
            f+=acb(0,arb(1)/4)*g*acb(z.bessel_j(0),z.bessel_y(0))
        e=e.max(abs(f))
    # Strip and sampling proof in ellipse-gradient-transfer.md.
    n,rho=300,arb(3)/4
    tail=2*10**12*rho**(n+1)/(1-rho)
    tail1=tail*(n+1+rho/(1-rho))
    tail2=tail*((n+1)**2+2*(n+1)*rho/(1-rho)+rho*(1+rho)/(1-rho)**2)
    f0=3*(e+tail)+tail
    f1=3*n*(e+tail)+tail1
    f2=3*n*n*(e+tail)+tail2
    length=2*arb.pi()
    P=length.sqrt()*(2*(4+arb(2).sqrt())*f1+30*f0)
    z=arb(1)/5
    assert sum(z.bessel_j(n)**2+z.bessel_y(n)**2 for n in (0,1))<16
    delta=arb(1)/32
    assert k*delta>z
    outer_value=7*length*f0+length.sqrt()*P
    outer_derivative=294*length*f0+7*length.sqrt()*P
    H=delta-8*delta**2
    B=49*f0+11*f1+4*f2
    wall_normal=(outer_value+f0)/H+B/10
    field_error=f0+wall_normal*H
    derivative_error=(wall_normal+2*f1).max(outer_derivative)/(1-25*delta**2)
    print("Exact source count",len(sources),"weight l1",A.str(10))
    print("Grid residual",e.str(9),"F0",f0.str(9),"F1",f1.str(9),"F2",f2.str(9))
    print("Wall normal L2",P.str(9),"wall normal Linf",wall_normal.str(9))
    print("Outside collar |error|",outer_value.str(9),
          "any unit directional derivative",outer_derivative.str(9))
    print("Global |error|",field_error.str(9),
          "any unit directional derivative",derivative_error.str(9))
    assert field_error < arb("1.2e-9")
    assert derivative_error < arb("5e-8")


if __name__=="__main__":
    if sys.argv[1:]==["--generate"]:
        generate()
    else:
        assert len(sys.argv)==1
        verify()
