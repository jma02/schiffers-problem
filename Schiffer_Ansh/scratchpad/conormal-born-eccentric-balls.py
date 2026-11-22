"""Eccentric three-dimensional soft balls. Check the three reciprocal trial
coatings with one prescribed plane, including the backscatter sign calibration.
All table errors are numerical comparisons of independently evaluated formulas.
"""
import math
import numpy as np

k=1.
a,b=2.,.5
center=np.array([.45,-.25,.17])
d=np.array([2.,1.,-2.])/3.
orders=range(21)


def legendre(x):
    last=np.ones_like(x)
    yield last
    cur=x
    yield cur
    for l in range(1,len(orders)-1):
        last,cur=cur,((2*l+1)*x*cur-l*last)/(l+1)
        yield cur


def outgoing(x):
    h0=-1j*np.exp(1j*x)/x
    yield h0
    h1=-np.exp(1j*x)*(1+1j/x)/x
    yield h1
    for l in range(1,len(orders)-1):
        h0,h1=h1,(2*l+1)*h1/x-h0
        yield h1


def ratio(x):
    h=list(outgoing(x))
    out=[]
    for l in orders:
        term=x**l/math.prod(range(1,2*l+2,2))
        total=term
        for j in range(1,24):
            term*=-x*x/(2*j*(2*l+2*j+1))
            total+=term
        out.append(total/h[l])
    return np.array(out)


def angular_grid(n):
    z,w=np.polynomial.legendre.leggauss(n)
    phi=np.arange(2*n)*math.pi/n
    z,phi=np.meshgrid(z,phi,indexing="ij")
    r=np.sqrt(1-z*z)
    return np.column_stack([(r*np.cos(phi)).ravel(),(r*np.sin(phi)).ravel(),z.ravel()]),np.repeat(w,2*n)*math.pi/n


def far(radius,translation,dirs):
    co=ratio(radius)
    shape=1j*sum((2*l+1)*co[l]*p for l,p in zip(orders,legendre(dirs@d)))
    return shape*np.exp(1j*((d-dirs)@translation))


def experiment(n):
    y,weights=angular_grid(n)
    points=a*y
    offset=points-center
    distance=np.linalg.norm(offset,axis=1)
    unit=offset/distance[:,None]
    angular=list(legendre(y@d))
    eta=sum((2*l+1)*1j**l*(-1j)/(a*a*h)*p for l,h,p in zip(orders,outgoing(a),angular))
    modes=ratio(b)
    kernel=np.array([(2*l+1)*1j**l*modes[l]*h for l,h in zip(orders,outgoing(distance))])
    def total(direction):
        scattered=sum(col*p for col,p in zip(kernel,legendre(unit@direction)))
        return np.exp(1j*(points@direction))-np.exp(1j*(center@direction))*scattered
    load=total(d)
    probes=np.array([eta.real,eta.imag,eta.real+eta.imag])
    overlaps=probes@(a*a*weights*load)
    obs=np.array([-d,d,[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    # Mixed reciprocity for the inner-background Green function, calculated
    # as part of the fixed geometry model. Only d is physically incident.
    response=np.array([probes@(a*a*weights*total(-direction))/(4*math.pi) for direction in obs])
    born=-response*overlaps[None,:]
    squares=-4*math.pi*born[0]
    roots=np.sqrt(squares[:2])
    if abs((roots[0]+roots[1])**2-squares[2])>abs((roots[0]-roots[1])**2-squares[2]):
        roots[1]*=-1
    if (roots[0]-1j*roots[1]).imag<0:
        roots*=-1
    recovered=born[:,0]/roots[0]+1j*born[:,1]/roots[1]
    truth=far(a,np.zeros(3),obs)-far(b,center,obs)
    delta_grid=far(a,np.zeros(3),y)-far(b,center,y)
    norm2=np.sum(weights*abs(delta_grid)**2)
    a_model=roots[0]-1j*roots[1]
    # Independent P_D formula uses only the uncoated columns.
    signed=-4*math.pi*truth[1]+2j*np.sum(weights*delta_grid*np.conj(far(a,np.zeros(3),y)))
    bilinear=-4*math.pi*truth[0]
    predicted=np.array([(signed+bilinear)/2,(bilinear-signed)/(2j)])
    assert max(abs(predicted-roots))<2e-11
    err=max(abs(recovered-truth))
    print(n,"norm squared",norm2,"a",a_model,"sample error",err,"optical error",abs(signed-a_model))
    assert max(err,abs(norm2-a_model.imag),abs(a_model-signed))<2e-11


if __name__=="__main__":
    for n in (24,40):
        experiment(n)
