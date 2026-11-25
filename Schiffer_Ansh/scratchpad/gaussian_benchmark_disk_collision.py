"""Cover the physical outer Gaussian reading by a two-parameter disk family."""
import importlib.util
from pathlib import Path

from gaussian_location_free_disk_bound import acb, arb, cosines, count, weights

order = 40
zero, one = arb(0), arb(1)
x0, X0 = arb("6.56152"), arb("17.9574")
hx, hX = arb(".012"), arb(".12")
target = acb(arb("6.95992"),arb("-23.57326"))
uncertainty = arb(".011")
inverse = [[arb(".1751"),arb("-.4554")],[arb("5.2839"),arb("-1.3114")]]


def radial_modes(x):
    # The radial ODE gives sharper rigorous argument enclosures than direct
    # interval evaluation of the alternating Bessel series on wide boxes.
    point=x.mid()
    def enclose(method):
        vals=[method(m) for m in range(order+3)]
        result=[]
        for m,v in enumerate(vals[:-1]):
            slope=m*v/point-vals[m+1]
            scale=max(one,arb(m)/6)
            # For state (scale*u,u'), the infinity logarithmic-norm
            # bound scale+1 dominates the full ODE matrix norm for x>6.
            bound=max(abs(scale*v).abs_upper(),abs(slope).abs_upper())
            error=x.rad()*((scale+1)*x.rad()).exp()*bound
            result.append(v+arb(0,error.abs_upper()))
        return result
    js,ys=enclose(point.bessel_j),enclose(point.bessel_y)
    assert ys[-1] < ys[-2] and ys[-2] < arb("-1e25")
    hankel = [acb(j,y) for j,y in zip(js,ys)]
    value = [-4*acb(0,1)*j/h for j,h in zip(js,hankel)]
    derivative = [-8/(arb.pi()*x*h*h) for h in hankel]
    # For m>=41, |Y_m| grows at least geometrically by 2*41/x-1>10.
    # |J_m| <= (x/2)^m/m!, <1 there (and decreases by a factor <.1).
    # Combined positive and negative order contribution is < 1e-24 for
    # values and both first derivatives, including the factor 1-cos <=2.
    assert x > 6 and x < 7
    return value,derivative


def angular_moments(X):
    yz=[weights[j]*acb(0,X*(1-c)).exp() for j,c in enumerate(cosines)]
    yz_derivative=[y*acb(0,1-c) for y,c in zip(yz,cosines)]
    return [[(2 if m else 1)*sum(y[j]*cosines[m*j%count] for j in range(count))
             for m in range(order+1)] for y in [yz,yz_derivative]]


def dot(a,b):
    uncertainty = arb(0,arb("1e-24"))
    return sum(x*y for x,y in zip(a,b))+acb(uncertainty,uncertainty)


def project(row,z):
    return row[0]*z.real + row[1]*z.imag


def panels(center, width, n):
    for i in range(n):
        yield arb(center + width*(2*i+1-n)/n, (width/n).upper())


def cover():
    v,_=radial_modes(x0)
    w,_=angular_moments(X0)
    residual=dot(v,w)-target
    row_widths=[hx,hX]
    step=[(abs(project(row,residual))+
           uncertainty*(row[0]**2+row[1]**2).sqrt())/size
          for row,size in zip(inverse,row_widths)]
    angular=[angular_moments(q) for q in panels(X0,hX,8)]
    worst=zero
    for X in panels(x0,hx,16):
        f,df=radial_modes(X)
        for w,dw in angular:
            derivatives=[dot(df,w),dot(f,dw)]
            for i,(row,size) in enumerate(zip(inverse,row_widths)):
                err=sum(abs((int(i==j)-project(row,column))*r/size)
                        for j,(column,r) in enumerate(zip(derivatives,row_widths)))
                worst=max(worst,(err+step[i]).abs_upper())
    print("Normalized box-preservation bound",worst)
    assert worst < one


def compare_outer_proposal():
    # The companion outer verifier certifies a physical error below .01033
    # for this exact fit. Check its proposed complex center in our frame.
    for parent in Path(__file__).resolve().parents:
        path=parent/"gaussian-beam-certified-ovals.py"
        if path.exists():
            break
    else:
        raise FileNotFoundError("Place the outer verifier in a parent directory.")
    spec=importlib.util.spec_from_file_location("certified_oval",path)
    ref=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ref)
    coeff=ref.fit()
    outer=ref.ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41")))
    p=outer.frame(arb("2.12"))[0]
    src=[arb(".9")*outer.frame(2*j*arb.pi()/ref.SOURCE_COUNT)[0]
         for j in range(ref.SOURCE_COUNT)]
    approx=sum(c*b for c,b in zip(coeff,ref.beam(p,src)))*acb(0,-16*p.real).exp()
    assert sum(map(abs,coeff)) < 600
    assert abs(outer.frame(arb("1.625"))[0]-(p+X0/16))+hX/16 < (x0-hx)/16
    assert (X0-hX)/16 > (x0+hx)/16
    print("MFS center in the disk's frame", approx)
    # Recheck the sampled error for the very same dyadic source vector.
    # The companion proof gives the analytic-strip supremum 3500 whenever
    # these source positions are used and their total mass is below 600.
    n=ref.SAMPLE_COUNT
    total=arb(0)
    for j in range(n):
        z=outer.frame(2*j*arb.pi()/n)[0]
        f=ref.radial(16*z.real)
        for a,s in zip(coeff,src):
            r=16*abs(z-s)
            f-=a*acb(-r.bessel_y(0),r.bessel_j(0))/4
        total+=abs(f)**2
    B=ref.STRIP*(2*ref.STRIP.exp()+sum(j*abs(a)*(j*ref.STRIP).exp()
                                        for j,a in enumerate(outer.terms,1)))
    change=16*(2*B+B*B/arb(".15"))
    strip_bound=(16*B).exp()+sum(map(abs,coeff))*(2*change).exp()/4
    # The squared norm integrand f(theta)*conj(f(conj(theta))) is itself
    # holomorphic. Apply the trapezoid bound before taking a square root.
    alias=2*strip_bound**2/((ref.STRIP*n).exp()-1)
    loss=ref.pressure_constant(arb("2.78"),arb("1.50"),arb("2.53"))*(total/n+alias).sqrt()
    print("Certified physical outer uncertainty",loss,flush=True)
    assert abs(approx-target)+loss < uncertainty
    assert abs(approx)-loss > arb("24.57753")


if __name__=="__main__":
    cover()
    compare_outer_proposal()
