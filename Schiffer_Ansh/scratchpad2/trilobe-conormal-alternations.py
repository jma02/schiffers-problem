"""Verify conormal sign alternations of one scalar phase at every incident angle."""

from pathlib import Path
import runpy
import numpy as np


def verify():
    m = runpy.run_path(str(Path(__file__).with_name('trilobe-all-incidences-conormal.py')))
    nt,nd = 192,1320
    den = m['DEN']
    a, jt, qt = m['check_envelopes']()
    assert a < m['arb'](462)/1000000
    tt = np.array(m['incidence_grid'](nd),dtype=np.int64)
    vals = np.zeros((2*nt,2,2*nd),dtype=np.int64)
    rev=(-np.arange(2*nd))%(2*nd)
    for j in range(nt+1):
        row,unused=m['row'](j,nt,tt,jt,qt)
        vals[j]=row//den
        if j not in (0,nt):
            vals[2*nt-j]=row[:,rev]//den
    # Each real or imaginary part at a node differs by <(282/DEN)
    # from vals/DEN. Between incidence nodes use the independently
    # checked pure-incidence second derivative of the 325 x 38 polynomial.
    pi=m['pi']; arb=m['arb']; h=pi/1152; g=pi/nd
    ld=1-arb(5)/24*(38*g)**2-(325*h)**2/8
    tiny=arb(1)/10**12
    Cd=(1250+4*tiny/g**2)/ld
    err=a+arb(282)/den+Cd*g*g/8+2*tiny
    assert err < arb(2)/1000
    # First third of a half circle suffices by threefold and reflection symmetry.
    num=nd//3
    success=np.zeros(num,dtype=np.int64)
    best=np.zeros(num,dtype=np.int64)
    # Integer projection coefficients, chosen heuristically and checked exactly.
    for beta in np.arange(160)*np.pi/160:
        A,B=round(1000*np.cos(beta)),round(1000*np.sin(beta))
        v=A*vals[:,0,:num+1]+B*vals[:,1,:num+1]
        assert (abs(A)+abs(B))*53*den<2**63
        margin=((abs(A)+abs(B))*den+499)//500
        plus=np.minimum(v[:,:-1],v[:,1:])>margin
        minus=np.maximum(v[:,:-1],v[:,1:])< -margin
        first=np.zeros(num,dtype=np.int8)
        last=np.zeros(num,dtype=np.int8)
        turns=np.zeros(num,dtype=np.int64)
        for p,neg in zip(plus,minus):
            cur=p.astype(np.int8)-neg.astype(np.int8)
            turns+=((last*cur)<0)
            first=np.where(first!=0,first,cur)
            last=np.where(cur!=0,cur,last)
        turns+=((first*last)<0)
        best=np.maximum(best,turns)
    print('Uniform physical plus interpolation error',err.str(8))
    print('440 incidence intervals, minimum and maximum certified alternating counts',int(best.min()),int(best.max()))
    print('Positive-axis and reversed-axis endpoint intervals',int(best[0]),int(best[-1]))
    assert best.min()>=16 and best[-1]>=18


if __name__=='__main__':
    verify()
