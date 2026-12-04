"""Certify a transversal triple Dirichlet frequency on a circular annulus."""
from flint import arb,ctx


def bj(z,n):
    return z.bessel_j(n),z.bessel_y(n)


def jet(a,k,n):
    j,y=bj(a*k,n); J,Y=bj(k,n)
    if n==0:
        jp,yp=[-v for v in bj(a*k,1)]; Jp,Yp=[-v for v in bj(k,1)]
    else:
        jp,yp=[(x-v)/2 for x,v in zip(bj(a*k,n-1),bj(a*k,n+1))]
        Jp,Yp=[(x-v)/2 for x,v in zip(bj(k,n-1),bj(k,n+1))]
    fac=jp*Y-yp*J
    return j*Y-y*J,k*fac,a*fac+j*Yp-y*Jp


def verify():
    ctx.prec=160
    a=arb('0.3709413999227');k=arb('9.95600840849');r=arb('1e-11')
    box=arb(0,r)
    c=[jet(a,k,n) for n in (0,6)]
    wide=[jet(a+box,k+box,n) for n in (0,6)]
    det=c[0][1]*c[1][2]-c[0][2]*c[1][1]
    inverse=[[c[1][2]/det,-c[0][2]/det],[-c[1][1]/det,c[0][1]/det]]
    for i in range(2):
        correction=sum(inverse[i][j]*c[j][0] for j in range(2))
        contraction=sum(abs((1 if i==p else 0)-sum(inverse[i][j]*wide[j][p+1]
                            for j in range(2))) for p in range(2))
        assert contraction<.1 and abs(correction)+r*contraction<r
        print('coordinate',i,'correction',correction.str(7),'Jacobian row error',contraction.str(7))
    a_s=a+box; K=k+box
    slopes=[-x[1]/x[2] for x in wide]
    assert not (slopes[0]-slopes[1]).contains(0)
    print('dk_(0,2)/da',slopes[0].str(9),'dk_(6,1)/da',slopes[1].str(9))
    # Index of the radial branches from 1D potential bounds on (a,1).
    width=1-a_s
    assert arb.pi()**2/width**2<K**2
    assert 9*arb.pi()**2/width**2-1/(4*a_s**2)>K**2
    assert 4*arb.pi()**2/width**2+arb(143)/4>K**2
    print('Radii/frequency: a in 0.3709413999227 +/- 1e-11, k in 9.95600840849 +/- 1e-11.')


if __name__=='__main__':
    verify()
