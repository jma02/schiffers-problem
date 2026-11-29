"""Rational boundary and radial derivative enclosures for the local doublet proof."""
import json
import math
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

HERE=Path(__file__).parent
J=F("3.8317059702075123156")
DEN=10**35
L=14
A=42
S=F(1,1000)
S_DER=F(11,10000)
R=F(1,5)
def number(x):return F(x)
def read(name):
    return json.loads((HERE/name).read_text(),parse_float=Decimal)

def j1_sign(x):
    term=x/2
    ans=term
    for k in range(1,A):
        term*=-x*x/(4*k*(k+1))
        ans+=term
    error=2*abs(term)*x*x/(4*A*(A+1))
    return ans-error,ans+error

def bessel_at_center(n):
    term=(J/2)**n/math.factorial(n)
    ans=term
    for k in range(1,A):
        term*=-J*J/(4*k*(k+n))
        ans+=term
    error=2*abs(term)*J*J/(4*A*(A+n))+F(1,10**18)
    return ans-error,ans+error

def polynomial(n):
    w=F(1)
    coeff=[F(0)]*(L+1)
    for a in range(A):
        power=n+2*a
        for ell in range(min(L,power)+1):
            coeff[ell]+=w*math.comb(power,ell)
        w*=-J*J/(4*(a+1)*(a+n+1))
    # On the complex circle |x|=1/5, the full and truncated expansions
    # of n! J_n(J(1+x))/(J/2)^n are bounded by this positive majorant.
    # exp(6)<405 and J^2*(1+R)^2/4<6.
    assert (1+R)**n*405 < 2*10**6
    tail_major=2*abs(w)*(1+R)**(n+2*A)
    assert J*J*(1+R)**2/(4*(A+1)*(A+1+n))<F(1,2)
    assert tail_major < F(1,10**55)
    return coeff

def round_grid(x):
    return int(x*DEN)

def put(poly,key,a,b):
    old=poly.get(key,(0,0));poly[key]=(old[0]+a,old[1]+b)

def mul(a,b):
    new={}
    for i,(ar,ai) in a.items():
        for j,(br,bi) in b.items():
            put(new,i+j,ar*br-ai*bi,ar*bi+ai*br)
    return {i:(u//DEN,v//DEN) for i,(u,v) in new.items()}

def main():
    wall=list(map(number,read("counterexample_peripheral_exact_doublet_candidate.json")[0]["wall"]))
    trial=[(m,number(re),number(im)) for m,re,im in read("counterexample_peripheral_dipole_trial.json")]
    assert max(abs(m) for m,_,_ in trial)<=44
    assert [(m,re,im) for m,re,im in trial if abs(m)==1]==[(1,F(1),F(0))]
    assert sum(abs(re)+abs(im) for _,re,im in trial)<F(11,10)
    assert j1_sign(J-F(1,10**18))[0]>0 and j1_sign(J+F(1,10**18))[1]<0
    assert bessel_at_center(3)[0]>F(2,5)
    a,b=bessel_at_center(0)
    assert max(abs(a),abs(b))<F(41,100)
    deg=(len(wall)-1)//2
    shape={0:(round_grid(wall[0]/J),0)}
    for m in range(1,deg+1):
        re=round_grid(wall[m]/(2*J))
        im=round_grid(-wall[deg+m]/(2*J))
        shape[m]=(re,im)
        shape[-m]=(re,-im)
    height=sum(abs(a) for a in wall)
    assert height<F(35,10000) and (height/J +2*len(shape)/F(DEN))<S
    terms=[{} for _ in range(L+1)]
    correction_derivative=F(0)
    for m,re,im in trial:
        b=polynomial(abs(m))
        for ell,v in enumerate(b):
            terms[ell][m]=(round_grid((J/2)*re*v),round_grid((J/2)*im*v))
        if abs(m)!=1:
            correction_derivative+=(abs(re)+abs(im))/2*sum(i*abs(b[i])*S_DER**(i-1) for i in range(1,L+1))
    ans={}
    for t in terms[::-1]:
        ans=mul(ans,shape)
        for key,(a,b) in t.items():put(ans,key,a,b)
    norm=F(sum(abs(a)+abs(b) for a,b in ans.values()),DEN)
    # Cauchy bound on the omitted Taylor terms, including derivative.
    tail=2*10**6*(S/R)**(L+1)/(1-S/R)
    dtail=2*10**6/R*(L+1)*(S_DER/R)**L/(1-S_DER/R)**2
    assert tail<F(1,10**26) and dtail<F(1,10**22)
    # 89 quantized input modes and <600 output modes at each Horner step,
    # in real and imaginary coordinates. The multiplier l1 norm is <.001.
    quant=(2*89+2*600)/F(DEN)/(1-S)
    # Substituting the quantized shape costs < 3e7 times its l1 error.
    # 3e7 bounds the derivative in x of the entire normalized trial field
    # by the same Cauchy series and its coefficient l1 sum above.
    shape_error=3*10**7*2*len(shape)/F(DEN)
    bound=norm+3*(tail+F(1,10**55))+quant+shape_error
    assert correction_derivative+F(1,10**21)<F(1,1000)
    # Replace the rational expansion center in the base radial profile by j11.
    # The real radial derivative is <=1.001 here (the fundamental J1' is <=1).
    bound+=F(1001,1000)*F(1,10**18)
    print("nominal boundary l1",float(norm),"certified upper bound",float(bound),
          "other-mode radial derivative upper bound",float(correction_derivative+F(1,10**21)))
    assert bound<F(81,10**17)
if __name__=="__main__":main()
