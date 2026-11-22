"""Certified Fourier/Chebyshev cell tests for all real incidences at k=16.

Input files and path index use the transfer checker's argument convention.
Each path returns the angular cells where it proves both required tests.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from math import factorial
import numpy as np
from cubic_incidence_transfer_certificate import (
    q,acb,acb_mat,PI,I,T,co,rows,path,deg,L,modes,dy)

NW=512
NA=2048
P=5
ORDER=5
grad=q(os.environ.get("SCHIFFER_NATIVE_GRADIENT",".0001"))
wall=q(".000000001")
axis_der=q("1.1e-7")
diag=q("6e-10")
diag_der=q(".00007")
round_budget=1e-6


def physical_errors():
    n=256
    def lengths(sign):
        out=[]
        for i in range(n):
            z,d=co(q(q(2*i+1)/(2*n),q(1)/(2*n)),sign)
            if sign==1: assert abs(z)<4
            out.append((abs(d)/n).upper())
        return out
    pos,neg=lengths(1),lengths(-1)
    def acc(arr):
        out=[q(0)]
        for z in arr: out.append(out[-1]+z)
        return out
    plen=acc(pos); var=[]
    for i in range(n):
        terms=sum(pos[j]*(8*(plen[i+1]-plen[j])).cosh() for j in range(i+1))
        rate=grad+64*(wall+grad*plen[i+1])*terms
        var.append((rate*pos[i]+axis_der/n).upper())
    av=acc(var); counts=[q(0)]*n; axes=[q(0)]
    for j in range(n):
        c=[64*neg[j]*x for x in pos]
        old=acc([64*pos[i]*counts[i] for i in range(n)])
        b=[]
        for i in range(n):
            l,r=min(i,j),max(i,j)+1
            b.append(av[r]-av[l]+old[r]-old[l]+diag)
        val=[q(0)]*n
        assert max(c)<1
        val[j]=(b[j]/(1-c[j])).upper()
        for inds in (range(j-1,-1,-1),range(j+1,n)):
            pre=c[j]*val[j]
            for i in inds:
                val[i]=((b[i]+pre)/(1-c[i])).upper();pre+=c[i]*val[i]
        for i in range(n): counts[i]=(counts[i]+neg[j]*val[i]).upper()
        axes.append(max(axes[-1],val[0]).upper())
    derivative=2*(var[-1]*n+diag_der+64*pos[-1]*n*counts[-1])+diag_der
    counts=[q(0)]*n;final=[]
    for j in range(n):
        cs=[64*neg[j]*a for a in neg]
        old=acc([64*neg[i]*counts[i] for i in range(n)])
        pre=q(0)
        assert max(cs)<1
        for i in range(n):
            val=((axes[i+1]+axes[j+1]+old[i+1]+pre)/(1-cs[i])).upper()
            pre+=cs[i]*val
            counts[i]=(counts[i]+neg[j]*val).upper()
            if i==j: final.append((val+diag).upper())
    first=2*(n*var[0]+diag_der)/(1-64*neg[0]*pos[0])/(1-64*neg[0]**2)+diag_der
    loss=[]
    for j in range(NW):
        cell=(j*n)//NW
        upper=first if cell==0 else final[cell]*NW/j
        loss.append(float(upper.upper())+1e-10)
    return np.array(loss),float(derivative.upper())+1e-10


def fft(data,tw):
    n=data.shape[-1]
    p=n.bit_length()-1
    assert 2**p==n
    bit=np.array([int(format(j,"0"+str(p)+"b")[::-1],2) for j in range(n)])
    out=data[...,bit].copy()
    for stage in range(p):
        half=2**stage
        t=tw[:n//2:n//(2*half)]
        blk=out.reshape(*out.shape[:-1],n//(2*half),2*half)
        a=blk[...,:half].copy()
        b=blk[...,half:]*t
        blk[...,:half]=a+b;blk[...,half:]=a-b
    return out


def cell_test():
    hv=q(1)/(2*NW);ha=PI/NA
    # Exact coefficient division by v=(t+1)/2 after setting P(0)=0.
    coeff=[[dy(c) for c in row] for row in rows[-1]]
    quotient=[[acb(0)]*len(modes) for _ in range(deg+2)]
    for i in range(deg,1,-1):
        quotient[i-1]=[4*a-2*b-c for a,b,c in zip(coeff[i],quotient[i],quotient[i+1])]
    quotient[0]=[2*a-b-c/2 for a,b,c in zip(coeff[1],quotient[1],quotient[2])]
    quotient=quotient[:deg]
    matrix=acb_mat(quotient)
    tip=acb_mat([[sum(2*n*n*coeff[n][j] for n in range(1,deg+1)) for j in range(len(modes))]])
    norms=[[abs(c) for c in row] for row in quotient]
    # Global normalized Chebyshev derivative bound from T_n^(p)(1).
    def cheb_bound(n,p):
        d=q(1)
        for j in range(p): d*=2*hv*(n*n-j*j)/((2*j+1)*(j+1))
        return d
    angular=[(ha*abs(int(l)))**ORDER/factorial(ORDER) for l in modes]
    remainder=sum(cheb_bound(n,P)*sum(norms[n]) for n in range(len(norms)))
    for p in range(P):
        remainder+=sum(cheb_bound(n,p)*sum(v*w for v,w in zip(norms[n],angular)) for n in range(len(norms)))
    tip_rem=sum(abs(tip[0,j])*angular[j] for j in range(len(modes)))
    # The supplied roundoff allowance is also checked below from actual
    # coefficient sums for every derivative array.
    loss,tip_loss=physical_errors()
    err=float(remainder.upper())+round_budget
    terr=float(tip_rem.upper())+round_budget
    def rounded(z,tol):
        out=complex(float(z.real),float(z.imag))
        assert abs(dy(out)-z)<tol
        return out
    tw=np.array([rounded((-2*PI*I*j/NA).exp(),q("1.4e-16")) for j in range(NA)])
    weighted=[]
    for d in range(ORDER):
        weighted.append([(-I*l*ha)**d/factorial(d)*(-I*l*ha).exp() for l in map(int,modes)])
    def transforms(mat):
        out=[]
        for weights in weighted:
            arr=np.zeros((mat.nrows(),NA),complex)
            total=q(0)
            for i in range(mat.nrows()):
                items=[mat[i,j]*w for j,w in enumerate(weights)]
                total=max(total,sum(abs(z) for z in items).upper())
                arr[i,modes%NA]=[rounded(z,q("1e-12")) for z in items]
            # Complex-coefficient conversion costs at most 225·10^-12;
            # 11 binary butterfly stages cost <=((1+12u)^11−1) times l1.
            # Additions in the real summed modulus loss cost <1e-9.
            assert total<q("1e5") and len(modes)<240
            out.append(fft(arr,tw))
        return out
    term=transforms(tip)
    tip_raw=abs(term[0][0])-sum(abs(a[0]) for a in term[1:])-terr
    tip_margin=tip_raw-tip_loss
    result=tip_margin.copy()
    raw=[]
    for start in range(0,NW,16):
        nq=min(16,NW-start)
        mats=[[] for _ in range(P)]
        for j in range(start,start+nq):
            w=2*q(2*j+1)/(2*NW)-1
            vals=[[q(1),w]]+[[q(0),2*hv if p==1 else q(0)] for p in range(1,P)]
            for k in range(2,deg):
                for p in range(P-1,-1,-1):
                    vals[p].append(2*w*vals[p][k-1]-vals[p][k-2]+(4*hv*vals[p-1][k-1] if p else 0))
            for p in range(P): mats[p].append(vals[p])
        sub=None
        for p in range(P):
            term=transforms(acb_mat(mats[p])*matrix)
            if p==0: sub=abs(term[0])-sum(abs(v) for v in term[1:])
            else: sub-=sum(abs(v) for v in term)
        sub-=err
        raw.append(sub.copy())
        sub-=loss[start:start+nq,None]
        result=np.minimum(result,np.min(sub,axis=0))
    print("path",path,"global Taylor remainders, tip cost",remainder,tip_rem,tip_loss,flush=True)
    print("angle cells with positive path AND tip margin",int(np.sum(result>0)),"of",NA,
          "worst selected-cell value",np.min(result[result>0]),flush=True)
    return result,np.vstack(raw),tip_raw


if __name__=="__main__":
    dest=str(__import__("sys").argv[3])+".path"+str(path)
    if __import__("sys").argv[4]=="reuse":
        data=np.load(dest+".raw.npz")
        import hashlib
        assert data["trial_sha256"].item()==hashlib.sha256(open(__import__("sys").argv[3],"rb").read()).hexdigest()
        loss,tip_loss=physical_errors()
        scores=np.minimum(data["tip"]-tip_loss,np.min(data["values"]-loss[:,None],axis=0))
        print("reweighted angle cells",int(np.sum(scores>0)),"of",NA,flush=True)
    else:
        scores,values,tip=cell_test()
        import hashlib
        if os.environ.get("SCHIFFER_SAVE_CELL_CACHE")=="1":
            np.savez_compressed(dest+".raw.npz",values=values,tip=tip,trial_sha256=hashlib.sha256(open(__import__("sys").argv[3],"rb").read()).hexdigest())
    if path==0 and grad<=q(".0001"):
        assert np.min(scores)>.0004
    print("minimum joint path and terminal margin",np.min(scores),flush=True)
    if os.environ.get("SCHIFFER_SAVE_CELL_CACHE")=="1":
        np.save(dest+".npy",scores)
