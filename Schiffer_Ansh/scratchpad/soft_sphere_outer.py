"""Certify the outer meridian for k*a <= 5 with outward-rounded boxes.

Requires NumPy with IEEE binary64 arithmetic and gradual underflow.
The only transcendental operation is implemented by Taylor bounds below.
"""
import math
import numpy as np


def down(a):
    return np.nextafter(a, -np.inf)


def up(a):
    return np.nextafter(a, np.inf)


class I:
    def __init__(self, l, h=None):
        self.l = l
        self.h = l if h is None else h

    @staticmethod
    def box(a):
        return a if isinstance(a, I) else I(a)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, a):
        a = self.box(a)
        return I(down(self.l+a.l), up(self.h+a.h))

    __radd__ = __add__

    def __sub__(self, a):
        return self + (-self.box(a))

    def __rsub__(self, a):
        return self.box(a) + (-self)

    def __mul__(self, a):
        a = self.box(a)
        t1, t2 = self.l*a.l, self.l*a.h
        t3, t4 = self.h*a.l, self.h*a.h
        return I(down(np.minimum(np.minimum(t1,t2), np.minimum(t3,t4))),
                 up(np.maximum(np.maximum(t1,t2), np.maximum(t3,t4))))

    __rmul__ = __mul__

    def __truediv__(self, a):
        a = self.box(a)
        assert np.all(np.asarray(a.l) > 0)
        return self*I(down(1./a.h), up(1./a.l))

    def __rtruediv__(self, a):
        return self.box(a)/self

    def maxabs(self):
        return np.maximum(np.abs(self.l), np.abs(self.h))

    def bounded(self, a, b):
        return I(np.maximum(self.l, a), np.minimum(self.h, b))


def sincos(v):
    mid = (v.l+v.h)*.5
    rad = up(np.maximum(up(mid-v.l),up(v.h-mid)))
    z = I(mid)/128
    assert np.all(z.maxabs()<1)
    zz = -(z*z)
    st, ct = z, I(1.)
    s, c = st, ct
    for n in range(1,10):
        ct = ct*zz/((2*n-1)*(2*n))
        st = st*zz/((2*n)*(2*n+1))
        s, c = s+st, c+ct
    # Taylor degrees 19 (sin) and 18 (cos), with |z|<1.
    e = I(-2.**-55, 2.**-55)
    s, c = s+e, c+e
    for n in range(7):
        s,c = 2*s*c, c*c-s*s
    radius = I(-rad, rad)
    return (s+radius).bounded(-1,1), (c+radius).bounded(-1,1)


def sph_j(l, x):
    lead = I(1.)
    for n in range(1,l+1):
        lead = lead*x/(2*n+1)
    # The first term is x^l/(2l+1)!!.
    term, total = lead, lead
    for n in range(1,11):
        term = term*(-x*x)/(2*n*(2*l+2*n+1))
        total = total+term
    # Alternating remainder between 0 and the entire next term.
    rem = (term*x*x)/(22*(2*l+23))
    return total+I(-rem.maxabs(), 0.)


def hankel_poly(l, t):
    # Riccati-Hankel factor p_l = sum c_m (i*t)^m.
    re, im = I(0.), I(0.)
    for m in reversed(range(l+1)):
        cm = math.factorial(l+m)//(2**m*math.factorial(m)*math.factorial(l-m))
        re,im = cm-t*im,t*re
    return re,im


def norm_poly(l,t):
    # |p_l|^2 = sum b_m*t^(2m), a positive polynomial.
    bs = [1]
    for m in range(l):
        bs.append(bs[-1]*(2*m+1)*(l*(l+1)-m*(m+1))//(2*(m+1)))
    v = I(0.)
    for b in reversed(bs):
        v = v*(t*t)+I(down(float(b)),up(float(b)))
    return v


def unresolved(b):
    x,y,m = (I(b[:,i],b[:,i+1]) for i in (0,2,4))
    rx,ry = 1/x,1/y
    sr,si = I(0.),I(0.)
    p0,p = I(0.),I(1.)
    for l in range(12):
        ax,bx = hankel_poly(l,rx)
        ay,by = hankel_poly(l,ry)
        rr,ri = ay*ax+by*bx, by*ax-ay*bx
        if l%4 == 1:
            rr,ri = -ri,rr
        elif l%4 == 2:
            rr,ri = -rr,-ri
        elif l%4 == 3:
            rr,ri = ri,-rr
        v = (2*l+1)*sph_j(l,x)*p/norm_poly(l,rx)
        sr,si = sr + v*rr, si + v*ri
        p0,p = p, (((2*l+1)*m*p-l*p0)/(l+1)).bounded(-1.,1.)
    sr,si = sr*x/y, si*x/y
    # Modulus of the omitted complex scattered tail is < 1/512.
    e = 2.**-9
    small = up(up(sr.maxabs()**2)+up(si.maxabs()**2)) < (1-e)**2
    cs,cc = sincos(x-y*(1-m))
    ur,ui = cc-sr, cs-si
    return (~small) & (ur.l<=e) & (ur.h>=-e) & (ui.l<=e) & (ui.h>=-e)


def check():
    grids = [np.arange(32,161)/32, np.arange(16,161)/4, np.arange(-16,17)/16]
    starts = np.stack(np.meshgrid(*[g[:-1] for g in grids], indexing="ij"), axis=-1)
    starts = starts.reshape((-1,3))
    boxes = np.empty((len(starts),6))
    boxes[:,::2] = starts
    boxes[:,1::2] = starts+np.array([1/32,1/4,1/16])
    for level in range(10):
        # y>=x+pi implies y>=x+3. All endpoints here are exact dyadics.
        boxes = boxes[boxes[:,3]>=boxes[:,0]+3]
        pending = np.concatenate([batch[unresolved(batch)] for batch in
                                  np.array_split(boxes, 1+len(boxes)//8192)])
        print(f"level {level}: {len(boxes)} boxes, {len(pending)} unresolved", flush=True)
        if not len(pending):
            return
        boxes = pending
        for i in (0,2,4):
            mid = .5*(boxes[:,i]+boxes[:,i+1])
            other = boxes.copy()
            boxes[:,i+1] = mid
            other[:,i] = mid
            boxes = np.concatenate([boxes,other])
    raise AssertionError("subdivision depth exhausted")


if __name__ == "__main__":
    check()
