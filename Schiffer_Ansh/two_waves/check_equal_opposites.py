"""Check angular cases, side coverage and the shifted Gaussian."""
import mpmath as m
from cmath import exp
from math import pi

def check(n):
    N=2*n
    count=0
    for q in range(1,n):
        groups=[{(sign+u)%N for u in (q,-q)} for sign in [0,n]]
        for s in range(N):
            def dist(a):
                return min((a-s)%N,(s-a)%N)
            keep=[g for g in groups if s not in g]
            if not keep:
                assert 2*q==n and 2*s in (n,3*n)
            elif s%n:
                for g in keep:
                    assert 0<min(map(dist,g))<n
                    assert len(set(map(dist,g)))==2
            else:
                assert len(keep)==2
                for g in keep:
                    assert 0<min(map(dist,g))<n
                    assert len(set(map(dist,g)))==1
            count+=1
    return count

def sides():
    for j in range(720):
        z=.1*exp(1j*pi*j/360)
        if j in (180,540):
            z=1j*z.imag
        S=1j*exp(z)
        sign=1 if z.real>=0 else -1
        h=sign*1j/S
        v=sign*1j*S
        near,far=(h,v) if sign==1 else (v,h)
        assert abs(near)<=1+1.e-13
        assert abs(near-1)>.09 and far.real<-.88
        if z.real==0:
            assert abs(near.imag)>.09

if __name__=="__main__":
    sides()
    m.mp.dps=32
    for u in [0,1,-2,3,4]:
        val=m.quad(lambda t: m.exp(-1j*u*t-t*t/2),[0,1,2,4,8,16,m.inf])
        assert abs(val.real-m.sqrt(m.pi/2)*m.exp(-m.mpf(u)**2/2))<m.mpf("1e-25")
    print(sum(check(n) for n in range(4,51)),"angle tests, both sides and Gaussian passed.")
