"""Arb validation of the scalar Riemann reflection on the actual cubic.

Pass an installed python-flint path as first argument; 'axes' and 'integrals'
are separate, independent checks. Trial coefficients and geometry are dyadic
or intervals enclosing their prescribed analytic values.
"""
from pathlib import Path
import hashlib
import json
import sys
sys.path.insert(0,sys.argv[1])
from flint import acb,acb_poly,arb,ctx

ctx.prec=220
q=arb
I=acb(0,1)
PI=q.pi()
HERE=Path(__file__).resolve().parent
FROZEN=next(p/"soft-cubic-mfs448-trial.json" for p in (HERE,*HERE.parents)
            if (p/"soft-cubic-mfs448-trial.json").is_file())
assert hashlib.sha256(FROZEN.read_bytes().replace(b"\r\n",b"\n")).hexdigest()==(
    "b339cce002e99313765e9a445fd0cf0784c7c845a5ecca45d75afa9c8537036b")
def pairs(values):
    return [acb(float.fromhex(x),float.fromhex(y)) for x,y in values]
data=json.loads(FROZEN.read_text())
src,coef=pairs(data["sources"]),pairs(data["coefficients"])
rows=list(map(pairs,json.loads((HERE/"cubic_ray_cheb48.json").read_text())[
    "A_left,A_right,B_left,B_right,U"]))
aa,bb,cc=[q(s)*(I*q(a)).exp() for s,a in [(".32",".22"),(".16",".85"),(".045","-.41")]]
root=acb(q(".67425549"),q(".07812340"))
def polyval(z):
    return 2*z**4-aa*z*z-2*bb*z-3*cc
def pder(z):
    return 8*z**3-2*aa*z-2*bb
for _ in range(5):
    root=(root-polyval(root)/pder(root)).mid()
rad=q("1e-54")
assert abs(polyval(root))+rad**2*(abs(12*root**2-aa)+rad*abs(8*root)+2*rad**2)<rad*abs(pder(root))
root+=acb(q(0,rad),q(0,rad))
T=-abs(root).log()
dir0=root/abs(root)
def coord(v,sgn):
    w=dir0*(sgn*T*v).exp()
    u,vv,ww=aa/w,bb/w**2,cc/w**3
    return 2*w+u+vv+ww,T*(2*w-u-2*vv-3*ww)
z0=coord(q(0),1)[0]
def polynomials(row):
    cv=[acb_poly([1]),acb_poly([-1,2])]
    for _ in range(2,len(row)):
        cv.append(2*cv[1]*cv[-1]-cv[-2])
    p=sum((c*t for c,t in zip(row,cv)),acb_poly([]))
    p[0]=0
    return p
P=list(map(polynomials,rows))
def points(n):
    return [(1+(PI*j/n).cos())/2 for j in range(n+1)]
def maxball(*a):
    return max(v.upper() for v in a)
def interp(n,rho,bound,nodal):
    # DCT-I interpolation; its Lebesgue constant <= 1+(2/pi)log(n+1).
    return (1+2*(q(n+1)).log()/PI)*nodal+4*bound*rho**(-n)/(rho-1)


def run_axes():
    # Real positive ray stays beyond all the sources in the +x support.
    assert max(z.real.upper() for z in src)<q("2.224")
    for j in range(128):
        v=q(q(2*j+1)/256,q(1)/256)
        point,d=coord(v,1)
        assert point.real>q("2.46") and abs(point-z0)<q(".76")
    # On ellipse rho=1.15 its v coordinate is within .075 of the real
    # interval. The explicit exponential polynomial gives |dX/ds|<4.3 on
    # the enlarged collar. Thus |z-real_ray|<.126, Re(z−source)>.11.
    rho=q("1.15")
    assert T<q(".388") and T*q(".075")*q("4.3")<q(".126")
    upper=q(".388")*q("1.075")
    speed=2*upper.exp()+q(".32")*(q(".388")*q(".075")).exp()
    speed+=q(".32")*(2*q(".388")*q(".075")).exp()+q(".135")*(3*q(".388")*q(".075")).exp()
    assert speed<q("4.3")
    # Both argh-factors have cosine>.11/6. Thus Re(w)>.02, |w|>1
    # and |Im(w)|<=8 |z−z0|<7.1 for w=16 sqrt((z-y)(conj(z0)-conj(y))).
    assert max(abs(z0-z).upper() for z in src)<q("5.1") and max(abs(z).upper() for z in src)<q("2.28")
    assert (q(".11")*q(".23")).sqrt()*16*(q(".11")/6)>q(".02")
    assert 8*(q(".76")+q(".126"))<q("7.1")
    # The real integration variable in the rotated Hankel integral gives
    # |H1(w)| <= exp(|Im w|)*sqrt(2/(pi Re w))*(1+1/(2 Re w)).
    assert (q("7.1").exp()*(2/(PI*q(".02"))).sqrt()*26)<q("1.8e5")
    assert sum(map(abs,coef))<556
    # |w'| <= 128*4.3*T*6. The plane and trial axis derivatives,
    # plus the polynomial derivatives, are jointly bounded by 1e11.
    assert 556*q("1.8e5")*128*q("4.3")*T*6/4<q("3.3e10")
    assert all(2*sum(abs(c)*n**2*rho**n for n,c in enumerate(row))<q("1e8") for row in rows[:2])
    n=400
    bound=q(0)
    dp=[p.derivative() for p in P[:2]]
    for v in points(n):
        z,d=coord(v,1)
        inc=(8*I*(z+z0.conjugate())).exp()
        cinc=(8*I*(z.conjugate()+z0)).exp()
        l=8*I*d*inc
        r=8*I*d.conjugate()*cinc
        for y,c in zip(src,coef):
            w=16*((z-y)*(z0-y).conjugate()).sqrt()
            j,y1=w.bessel_j(1),w.bessel_y(1)
            fac=128*d*(z0-y).conjugate()/w
            l+=I*c*(j+I*y1)*fac/4
            r+=I*c*(j.conjugate()+I*y1.conjugate())*fac.conjugate()/4
        bound=maxball(bound,abs(l-dp[0](v)),abs(r-dp[1](v)))
    err=interp(n,rho,q("1e11"),bound)
    print("physical trial axis derivative vs polynomial, in v: nodes",bound,"uniform",err,flush=True)
    assert err<q("1e-7")


def run_integrals():
    # For either v on ellipse 2, t real, or t on ellipse 2, v real,
    # u=v*t, v and u satisfy |u|,|v|<=1.125 and |v-u|<=1.125.
    # Uniform meridian |dX/ds|<5, so |x(v)|, |x(v)-x(u)| <=2.19
    # (and likewise for the other coordinates). All phi1 arguments have
    # modulus <310, and |phi1|<=exp(2sqrt(310)).
    assert 2*q(".44").exp()+q(".32")*q(".44").exp()+q(".32")*q(".88").exp()+q(".135")*q("1.32").exp()<5
    assert T*5*q("1.125")<q("2.19")
    assert all(2*sum(abs(c)*2**n for n,c in enumerate(row))<q("1e5") for row in rows)
    bound=q("1e26")
    assert 4*64*5*T*q("2.19")*q("1.125")*(2*q(310).sqrt()).exp()*q("1e5")<bound
    order=96
    quad=[((1+x)/2,w/2) for x,w in [q.legendre_p_root(order,j,weight=True) for j in range(order)]]
    # Difference quadrature-integral norm <= 2 times polynomial approximation
    # error; Chebyshev tail for a degree 2*order−1 approximant <=2M/(rho-1)rho^-degree.
    qerr=4*bound/q(2)**(2*order-1)
    grid=176
    errs=[q(0)]*3
    for v in points(grid):
        zp=coord(v,1)[0]-z0
        zm=z0-coord(v,-1)[0]
        pa,pb,pc,pd,pn=[p(v) for p in P]
        res=[pa+pc,pb+pd,pc+pd-pn]
        for t,w in quad:
            u=v*t
            xp,dp=coord(u,1)
            xm,dm=coord(u,-1)
            xp-=z0
            xm=z0-xm
            ca=64*v*w*dp*zm.conjugate()*(64*(zp-xp)*zm.conjugate()).hypgeom_0f1(2)
            cb=64*v*w*dm.conjugate()*zp*(64*(zm-xm).conjugate()*zp).hypgeom_0f1(2)
            cnc=-64*v*w*dm*zm.conjugate()*(-64*(zm-xm)*zm.conjugate()).hypgeom_0f1(2)
            ra,rb,rc,rd=[p(u) for p in P[:4]]
            res[0]+=ca*ra+cb*rc
            res[1]+=ca.conjugate()*rb+cb.conjugate()*rd
            res[2]+=cnc*rd+cnc.conjugate()*rc
        errs=[maxball(old,abs(new)+qerr) for old,new in zip(errs,res)]
    nodal=max(errs)
    sup=interp(grid,q(2),bound,nodal)
    # Markov on the interpolant in v (length one) and Chebyshev derivative
    # tail; degree n interpolation residual aliases of n+j cost <=2(n+j)^2.
    derivative=2*grid**2*(1+2*q(grid+1).log()/PI)*nodal
    derivative+=16*bound*(grid+1)**2/q(2)**grid
    print("mixed two zero-diagonal residuals and last-output residual",errs,flush=True)
    print("validation sup and v-derivative",sup,derivative,flush=True)
    assert sup<q("2.68e-13") and derivative<q("1.66e-8")


def run_final():
    n=256
    grad=q("5.268e-7")
    wall=q("1.781e-13")
    axis_der=q("1e-7")            # separate physical-axis derivative check
    diag=q("2.68e-13")            # separate integrals check
    diag_der=q("1.66e-8")
    def distance_bounds(sign):
        out=[]
        for j in range(n):
            point,d=coord(q(q(2*j+1)/(2*n),q(1)/(2*n)),sign)
            if sign==1:
                assert abs(point)<4
            out.append((abs(d)/n).upper())
        return out
    pos,neg=distance_bounds(1),distance_bounds(-1)
    def cumsum(seq):
        result=[q(0)]
        for v in seq:
            result.append(result[-1]+v)
        return result
    plen=cumsum(pos)
    variation=[]
    for i in range(n):
        terms=sum(pos[j]*(8*(plen[i+1]-plen[j])).cosh() for j in range(i+1))
        rate=grad+64*(wall+grad*plen[i+1])*terms
        variation.append((rate*pos[i]+axis_der/n).upper())
    av=cumsum(variation)
    counts=[q(0)]*n
    axes=[q(0)]
    for j in range(n):
        coeff=[64*neg[j]*pi for pi in pos]
        old=cumsum([64*pos[i]*counts[i] for i in range(n)])
        budget=[]
        for i in range(n):
            l,r=min(i,j),max(i,j)+1
            budget.append(av[r]-av[l]+old[r]-old[l]+diag)
        cell=[q(0)]*n
        assert max(coeff)<1
        cell[j]=(budget[j]/(1-coeff[j])).upper()
        for indices in (range(j-1,-1,-1),range(j+1,n)):
            prefix=coeff[j]*cell[j]
            for i in indices:
                cell[i]=((budget[i]+prefix)/(1-coeff[i])).upper()
                prefix+=coeff[i]*cell[i]
        for i in range(n):
            counts[i]=(counts[i]+neg[j]*cell[i]).upper()
        axes.append(maxball(axes[-1],cell[0]))
    # At the actual fold h'(1)=0 by the exact critical quartic. Differentiate
    # the mixed integral at s=0,v=1. One endpoint derivative remains; all
    # final-square kernel derivative terms vanish at its terminal corner.
    axis_tip_slope=variation[-1]*n+diag_der+64*pos[-1]*n*counts[-1]
    tip_slope_err=2*axis_tip_slope+diag_der
    trial_tip_slope=P[-1].derivative()(q(1))
    assert trial_tip_slope.real-tip_slope_err>28
    counts=[q(0)]*n
    final=[]
    for j in range(n):
        coeff=[64*neg[j]*v for v in neg]
        old=cumsum([64*neg[i]*counts[i] for i in range(n)])
        prefix=q(0)
        assert max(coeff)<1
        for i in range(n):
            cell=((axes[i+1]+axes[j+1]+old[i+1]+prefix)/(1-coeff[i])).upper()
            prefix+=coeff[i]*cell
            counts[i]=(counts[i]+neg[j]*cell).upper()
            if i==j:
                final.append((cell+diag).upper())
    # At any v in the first interval repeat the same first-cell estimates
    # on the restricted square [0,v]^2. Derivative scale and lengths are
    # bounded linearly in v before solving its two positive inequalities.
    mixed_slope=(variation[0]*n+diag_der)/(1-64*neg[0]*pos[0])
    first_slope=2*mixed_slope/(1-64*neg[0]**2)+diag_der
    # Q(v)=P_native(v)/v, polynomial because its constant at v=0 was
    # set exactly to zero. Compute its Chebyshev coefficients by division.
    row=rows[-1]
    degree=len(row)-1
    quotient=[acb(0)]*(degree+2)
    for i in range(degree,1,-1):
        quotient[i-1]=4*row[i]-2*quotient[i]-quotient[i+1]
    quotient[0]=2*row[1]-quotient[1]-quotient[2]/2
    lip=2*sum(i**2*abs(c) for i,c in enumerate(quotient))
    actual=acb_poly(P[-1].coeffs()[1:])
    # The midpoint interval uses the global Chebyshev Lipschitz bound.
    # The ratio margin is obtained uniformly, including the zero wall.
    good=q(".005")
    boxes=0
    for j in range(n):
        cost=first_slope if j==0 else final[j]*n/j
        pending=[(q(j)/n,q(j+1)/n)]
        while pending:
            l,r=pending.pop()
            mid=(l+r)/2
            if abs(actual(mid))-lip*(r-l)/2-cost>good:
                boxes+=1
            else:
                assert r-l>q("1e-13"), (j,cost,abs(actual(mid)))
                pending.extend([(l,mid),(mid,r)])
    print("first slope, endpoint whole transfer error, global quotient slope",first_slope,final[-1],lip,flush=True)
    print("verified |U(X(-s))|/(s/T) >",good,"on real ray using",boxes,"boxes",flush=True)
    print("true v-derivative at fold: trial and error",trial_tip_slope,tip_slope_err,flush=True)


if __name__=="__main__":
    {"axes":run_axes,"integrals":run_integrals,"final":run_final}[sys.argv[2]]()
