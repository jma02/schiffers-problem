"""Deterministic scan for non-wall zeros on the two axes of a soft sphere.

The two real parameters are x=ka and y=kr. The outgoing ratio recursion
avoids overflow in the individual spherical Hankel functions. This is a
floating-point experiment. The printed per-mode absolute sums diagnose
cancellation in continuation inside the sphere.
"""

import math
import numpy as np


def regular_modes(x, order):
    # Downward Miller recurrence, normalized by the more stable of j0,j1.
    top = order + 50
    vals = np.zeros(top+2)
    vals[top] = 1.0
    for i in range(top,0,-1):
        vals[i-1] = (2*i+1)/x*vals[i] - vals[i+1]
        if abs(vals[i-1]) > 1e180:
            vals[i-1:] *= 1e-180
    h0 = math.sin(x)/x
    h1 = h0/x - math.cos(x)/x
    j = 0 if abs(h0) >= abs(h1) else 1
    return vals[:order+1]*((h0,h1)[j]/vals[j])


def axes(x,y,extra=0):
    y = np.asarray(y, dtype=float)
    order = max(30,math.ceil(max(x,x*x/(2*y.min())) + 11*x**(1/3) + 25)+extra)
    j = regular_modes(x,order)
    ratio = x/y*np.exp(1j*(y-x))
    U = np.array([np.exp(1j*y), np.exp(-1j*y)])
    U -= j[0]*ratio
    phase = np.array([1j,-1j]).reshape((2,)+(1,)*y.ndim)
    rho_x, rho_y = 1/x-1j, 1/y-1j
    cnd = 1 + abs(j[0]*ratio)
    for n in range(1,order+1):
        ratio = ratio*(rho_y/rho_x)
        term = (2*n+1)*j[n]*ratio
        cnd += abs(term)
        U -= phase**(n%4)*term
        rho_x = (2*n+1)/x-1/rho_x
        rho_y = (2*n+1)/y-1/rho_y
    return U,cnd


def grid(xs, zs, region):
    A = []
    C = []
    for x in xs:
        y = x+zs if region == 'out' else x*zs
        u,c = axes(float(x),y)
        # Remove the wall zero and the background incident phase.
        A.append(u*np.array([np.exp(-1j*y),np.exp(1j*y)])/(y-x))
        C.append(c)
    return np.asarray(A).transpose(1,0,2), np.asarray(C)


def zeros_of_grid(a):
    def argdiff(x,y):
        return np.angle(y*x.conj())
    circ = (argdiff(a[:-1,:-1],a[1:,:-1])+argdiff(a[1:,:-1],a[1:,1:])+
            argdiff(a[1:,1:],a[:-1,1:])+argdiff(a[:-1,1:],a[:-1,:-1]))
    return np.argwhere(abs(circ)>4)


def refine(x,y,direction):
    def calc(xx,yy):
        return axes(xx,yy)[0][direction]
    for _ in range(18):
        u = calc(x,y)
        dx,dy = 1e-5*max(1,x),1e-5*max(1,y)
        ux = (calc(x+dx,y)-calc(x-dx,y))/(2*dx)
        uy = (calc(x,y+dy)-calc(x,y-dy))/(2*dy)
        b = np.array([[ux.real,uy.real],[ux.imag,uy.imag]])
        step = np.linalg.solve(b,[u.real,u.imag])
        x,y = x-step[0],y-step[1]
        if max(abs(step)) < 1e-12:
            return x,y,float(np.linalg.det(b)),float(axes(x,y)[1])


def main():
    xs=np.linspace(.3,60,350)
    for reg,zs in [('out',np.linspace(.03,50,320)),('in',np.linspace(.55,.998,300))]:
        vals,c=grid(xs,zs,reg)
        for d in [0,1]:
            hits=zeros_of_grid(vals[d])
            print(reg,('downstream','upstream')[d],len(hits))
            for i,k in hits[:12]:
                x=(xs[i]+xs[i+1])/2
                z=(zs[k]+zs[k+1])/2
                y=x+z if reg=='out' else x*z
                try:
                    r=refine(x,y,d)
                    print('    from',(round(x,4),round(y,4)),'to',r)
                except (ValueError,OverflowError,np.linalg.LinAlgError):
                    print('    failed Newton at x,y =',x,y)


if __name__ == '__main__':
    main()
