"""Directed-interval example of the forward-value prolate waist bound."""
from pathlib import Path
import math
import sys

try:
    from flint import acb,arb,ctx
except ModuleNotFoundError:
    here=Path(__file__).resolve().parent
    bundled=next((p/'.publication/beam-validation-deps' for p in (here,*here.parents)
                  if (p/'.publication/beam-validation-deps').is_dir()),None)
    if bundled is None:
        raise
    sys.path.insert(0,str(bundled))
    from flint import acb,arb,ctx

ctx.prec=192
one=arb(1)
j=[one.sin(),one.sin()-one.cos()]
y=[-one.cos(),-one.cos()-one.sin()]
last=15
for n in range(1,last):
    j.append((2*n+1)*j[-1]-j[-2])
    y.append((2*n+1)*y[-1]-y[-2])
F=sum(acb(0,2*n+1)*j[n]/acb(j[n],y[n]) for n in range(last+1))
# At x=1, |j_n| <= 1/(2n+1)!! and |y_n| >= cos(1) n! > n!/2.
tail=2*one/(math.factorial(last+1)**2)/(1-one/(last+2)**2)
F+=acb(arb(0,tail),arb(0,tail))
ratio=-F.real/F.imag
f=arb(6)/5
s=arb.pi()/(2*f)
A=(s-1)/(s+1)*(-2*f*ratio).exp()
waist=2*f*A.sqrt()/(1-A)
assert waist>arb('0.16798887') and waist<arb('0.16798889')
print('F',F,'tail',tail,'forward ratio',ratio,'minor semiaxis bound',waist)
hh=[acb(0,1)*u/acb(u,v) for u,v in zip(j,y)]
S=4*arb.pi()*F.imag
moment=8*arb.pi()*sum((n+1)*(hh[n]*hh[n+1].conjugate()).real for n in range(last))
# Uniform far-field tail <tail, and the computed angular amplitude <= its
# sum of coefficient magnitudes. This bounds the intensity moment tail.
partial_sup=sum((2*n+1)*abs(hh[n]) for n in range(last+1))
moment+=arb(0,4*arb.pi()*(2*partial_sup+tail)*tail)
guard=(-4*arb.pi()*F.real)/(S+abs(moment))
A=(s-1)/(s+1)*(-2*f*guard).exp()
all_poses=2*f*A.sqrt()/(1-A)
print('all centers/axes: pressure moment',moment,'minor semiaxis bound',all_poses)
cells=1024
tstep=arb(2)/cells
sum_abs=arb(0)
for jcell in range(cells):
    z=-1+(jcell+arb('0.5'))*tstep
    ps=[one,z]
    for n in range(1,last):
        ps.append(((2*n+1)*z*ps[-1]-n*ps[-2])/(n+1))
    vals=[(2*n+1)*ps[n]*hh[n] for n in range(last+1)]
    sum_abs+=abs(sum(vals))*abs(sum((-1)**n*v for n,v in enumerate(vals)))
partial_derivative=sum((2*n+1)*abs(hh[n])*n*(n+1)/2 for n in range(last+1))
# Each midpoint cell loses at most the mean distance to its midpoint times
# the Lipschitz constant of the finite product. A separate uniform error
# handles the omitted tail without differentiating it.
upper_A=2*arb.pi()*tstep*sum_abs+4*arb.pi()*(tstep*partial_sup*partial_derivative/2
                                              +(2*partial_sup+tail)*tail)
assert upper_A<S
guard=(-4*arb.pi()*F.real)/(S+(S**2-upper_A**2).sqrt())
A=(s-1)/(s+1)*(-2*f*guard).exp()
print('all centers/axes: antipodal overlap upper',upper_A,
      'minor semiaxis bound',2*f*A.sqrt()/(1-A))
group_lower=S+(S**2-upper_A**2).sqrt()
all_choices=[]
for l in range(1571,2001):
    x=arb(l)/1000
    ref=x/f
    M=-x.cos()/x.sin()
    guard=(-4*arb.pi()*F.real+M*S)/group_lower
    A=(ref-1)/(ref+1)*(-2*f*guard).exp()
    trial=2*f*A.sqrt()/(1-A)
    all_choices.append((float(trial.lower()),l,trial))
_,l,result=max(all_choices,key=lambda v:v[0])
print('all centers/axes corrected reference',l/1000,'minor semiaxis bound',result)

def double_factorial(n):
    return math.prod(range(n,0,-2))

for orientation in ('axial','transverse'):
    norms2={}
    for n in range(last+1):
        strength=abs(j[n]/acb(j[n],y[n]))**2
        for m in range(n+1):
            if orientation=='axial':
                val=arb(int(m==0))
            elif (n+m)%2:
                val=arb(0)
            else:
                val=arb(double_factorial(n+m-1))/double_factorial(n-m)
            term=(4 if m==0 else 8)*arb.pi()*(2*n+1)*strength*val**2
            term*=arb(math.factorial(n-m))/math.factorial(n+m)
            key=(m,n%2)
            norms2[key]=norms2.get(key,arb(0))+term
    lower_l1=sum(v.sqrt() for v in norms2.values())
    upper_ratio=-4*arb.pi()*F.real/lower_l1**2
    s=arb.pi()/(2*f)
    A=(s-1)/(s+1)*(-2*f*upper_ratio).exp()
    bound=2*f*A.sqrt()/(1-A)
    print(orientation,'group-norm sum lower',lower_l1,'ratio upper',upper_ratio,
          'minor semiaxis bound',bound)
    monopole=4*arb.pi()*abs(j[0]/acb(j[0],y[0]))**2
    choices=[]
    for i in range(1571,2001):
        x=arb(i)/1000
        s=x/f
        M=-x.cos()/x.sin()
        upper_ratio=(-4*arb.pi()*F.real+M*monopole)/lower_l1**2
        A=(s-1)/(s+1)*(-2*f*upper_ratio).exp()
        trial=2*f*A.sqrt()/(1-A)
        choices.append((float(trial.lower()),i,trial))
    _,i,check=max(choices,key=lambda v:v[0])
    print(orientation,'corrected monopole reference',i/1000,'minor semiaxis bound',check)
