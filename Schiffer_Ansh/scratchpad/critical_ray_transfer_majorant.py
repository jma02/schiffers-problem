"""Positive integral majorants for the real characteristic reflection.

This float prototype measures the stability budget. Upper Riemann rectangles
and a native gradient envelope can be rounded outwards for certification.
"""
import numpy as np
from laurent_real_characteristic_path import m


def majorant(n, original_grad, wall=0, critical=None, delta=0, extended=False):
    outer,_=m.geometry(16)
    if critical is None:
        critical=.6742554918109668+.07812339696010268j
    T=-np.log(abs(critical))
    theta=np.angle(critical)
    logs=np.arange(n+1)*T/n
    def speeds(sign):
        w=np.exp(sign*logs+1j*(theta+delta*(1-logs/T)))
        factor=abs(sign-1j*delta/T)
        speed=factor*abs(w*outer.fp(w))
        # |d/ds [dX(s)/ds]|<= 2 exp(T)+sum(j² |a_j| exp(jT)).
        lip=factor**2*(2*np.exp(T)+sum(j**2*abs(a)*np.exp(j*T)
                            for j,a in enumerate(outer.harmonics,1)))
        return (np.minimum(speed[:-1],speed[1:])+lip*T/n)*T/n
    pos,neg=speeds(1),speeds(-1)
    plen=np.r_[0,np.cumsum(pos)]
    grad=original_grad(logs[:-1])
    # Duhamel on the real native Cauchy diagonal. Native angular and radial
    # derivatives are each bounded by |X'| times the common gradient bound.
    native_trace=wall+np.r_[0,np.cumsum(grad*pos)]
    native=np.empty((n,n))
    for i in range(n):
        for j in range(i+1):
            native[i,j]=native_trace[i+1]*np.cosh(8*(plen[i+1]-plen[j]))
    ader=grad*pos
    for i in range(n):
        ader[i]+=64*pos[i]*np.sum(pos[:i+1]*native[i,:i+1])
    acum=np.r_[0,np.cumsum(ader)]
    idx=np.arange(n)
    # The old integral is split off explicitly; the positive same-height
    # band is closed by the maximum row-sum bound for its positive kernel.
    native_integral=np.zeros(n)
    axis=[0.]
    for j in range(n):
        left=np.minimum(j,idx)
        right=np.maximum(j,idx)+1
        budget=acum[right]-acum[left]
        line=np.r_[0,np.cumsum(64*pos*native_integral)]
        budget+=line[right]-line[left]
        coeff=64*neg[j]*pos
        cell=np.empty(n)
        cell[j]=budget[j]/(1-coeff[j])
        for step,ends in [(-1,range(j-1,-1,-1)),(1,range(j+1,n))]:
            prefix=coeff[j]*cell[j]
            for i in ends:
                cell[i]=(budget[i]+prefix)/(1-coeff[i])
                prefix+=coeff[i]*cell[i]
        native_integral+=neg[j]*cell
        axis.append(cell[0])
    axis=np.maximum.accumulate(axis)
    tip_slope=2*n*(ader[-1]+64*pos[-1]*native_integral[-1])
    # Negative square with both inferred axes. Its weighted I0 bound only
    # uses the two-variable past up to the current diagonal.
    dist=np.r_[0,np.cumsum(neg)]
    cheap=2*axis*np.i0(16*dist)
    # Improve by the direct positive integral of the inhomogeneous envelope.
    integ=np.zeros(n)
    final=[0.]
    for j in range(n):
        line=np.r_[0,np.cumsum(64*neg*integ)]
        budget=axis[1:]+axis[j+1]+line[1:]
        coeff=64*neg[j]*neg
        cell=np.empty(n)
        prefix=0.
        for i in range(n):
            cell[i]=(budget[i]+prefix)/(1-coeff[i])
            prefix+=coeff[i]*cell[i]
        integ+=neg[j]*cell
        final.append(cell[j])
    if extended:
        return logs/T, np.asarray(final), tip_slope
    return logs,axis,cheap,np.asarray(final)


if __name__=="__main__":
    t,ax,crude,err=majorant(256,lambda s: np.ones(len(s)))
    for index in (1,5,10,30,60,100,150,200,256):
        print(f"{t[index]:.5f}  mixed_axis={ax[index]:.6g}  "
              f"total={err[index]:.6g}  coarser={crude[index]:.6g}")
