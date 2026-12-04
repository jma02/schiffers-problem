from flint import arb
from math import cos, sin, pi

k=arb('6.45')
coeff=[(1 if n==0 else 2)*1j**n/complex(float(k.bessel_j(n)),float(k.bessel_y(n))) for n in range(36)]
for N in (8,12,16,24,32,48,64,96,128,256,512):
    beta=[1]
    for n in range(1,36):
        beta.append(beta[-1]*(N+1-n)/(N+n))
    vals=[sum(b*c*cos(n*j*pi/180) for n,(b,c) in enumerate(zip(beta,coeff)))
          for j in range(1,180)]
    for thresh in [.02,.04]:
        counts=[]
        for p in range(180):
            rot=complex(cos(pi*p/180),sin(pi*p/180))
            sg=[(rot*z).real>0 for z in vals if abs((rot*z).real)>thresh]
            counts.append(sum(a!=b for a,b in zip(sg,sg[1:])))
        print(N,thresh,min(counts),max(counts))
