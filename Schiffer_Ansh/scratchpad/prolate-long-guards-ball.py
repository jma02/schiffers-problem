"""All-focal prolate certificates from directed intervals."""
import contextlib
import io
import math
from pathlib import Path
import runpy

with contextlib.redirect_stdout(io.StringIO()):
    data=runpy.run_path(str(Path(__file__).with_name('prolate-forward-waist-ball.py')))
arb=data['arb']; F=data['F']; S=data['S']; group=data['group_lower']
hh=data['hh']; df=data['double_factorial']
pi=arb.pi()

def ein(x):
    term=x; val=term
    for n in range(1,150):
        term*=-x*n/(n+1)**2
        val+=term
    assert x<150
    return val+arb(0,abs(term)*x/151)

def i0(x):
    z=x**2/4; term=arb(1); total=term
    for n in range(1,24):
        term*=z/n**2
        total+=term
    ratio=z/24**2
    assert ratio<1
    return total+arb(0,term*ratio/(1-ratio))

power1=arb(0)
for n,v in enumerate(hh):
    if n%2==1:
        a=arb(df(n))/df(n-1)
        power1+=8*pi*(2*n+1)*abs(v)**2*a*a/(n*(n+1))

for f0 in (4,8):
    c=arb(f0)
    beta=arb('.832')
    cp=(1+1/(1+1/beta**2)).log()/beta
    cap_tau=c/cp
    choices=[]
    for scale in range(1000,2601,5):
        beta=arb(scale)/1000
        tau=(2+1/beta**2)*ein(beta*c)
        choices.append((float(tau.upper()),scale,tau))
    _,scale,tau=min(choices,key=lambda row:row[0])
    h=c/tau.sinh()
    assert h<pi/2
    base=-4*pi*F.real
    H=base/S
    H1=base/group
    print('kf',f0,'optimized m/k',scale/1000,'reference kb',h,
          'diameter-independent reference kb',c/cap_tau.sinh())
    print('forward, crude capacity',c/(cap_tau+c*H).sinh(),
          'intensity-l1, equatorial reference',c/(tau+c*H1).sinh())
    pl=pi*i0(h)**2/2
    print('all poses, Plancherel and forward scalar',c/(tau+pl*H).sinh())
    print('transverse, first azimuthal order',c/(tau+c*base*h*h/(9*power1)).sinh())

# Every compatible geometry lies inside this common scattering radius. For
# l>15 monotonicity of |h_l(r)| for r>=1 lets |h_l(r)|/|h_l(1)| cancel.
R=arb('1.75')
jr=[R.sin()/R,R.sin()/R**2-R.cos()/R]
yr=[-R.cos()/R,-R.cos()/R**2-R.sin()/R]
for n in range(1,len(hh)-1):
    jr.append((2*n+1)*jr[-1]/R-jr[-2])
    yr.append((2*n+1)*yr[-1]/R-yr[-2])
tail=arb(1)/math.factorial(len(hh))/(1-arb(1)/(len(hh)+1))
outer=sum((2*n+1)*abs(hh[n])*((jr[n])**2+(yr[n])**2).sqrt() for n in range(len(hh)))+tail
assert outer<1
print('uniform outer radius',R,'scattered field upper',outer)

# At x<pi, y_l/j_l decreases in l by the adjacent-order Wronskian.
def coarse(foc,x):
    ratio=(float(-4*pi*F.real)+max(0,-1/math.tan(x))*float(S))/float(group)
    z=math.atanh(foc/x)+foc*ratio
    return math.sqrt(1-(float(R)/foc)**2)*foc/math.sinh(z)
best=max((coarse(i/1000,l/1000),i,l) for i in range(1755,2700,5)
         for l in range(i+5,3101,5))
_,i,l=best
foc,x=arb(i)/1000,arb(l)/1000
alpha=(-4*pi*F.real-x.cos()/x.sin()*S)/group
z=((x+foc)/(x-foc)).log()/2+foc*alpha
b=(1-(R/foc)**2).sqrt()*foc/z.sinh()
print('infinite cylinder, any pose: test focal half-length',foc,'spherical reference',x,
      'certified minimum tube radius',b)
