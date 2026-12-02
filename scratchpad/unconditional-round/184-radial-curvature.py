"""Certify that a farthest matching wall cannot lie at kr >= 32."""
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("184-far-guard")
jets = import_module("172-jet-cert")
Iv, Cx, const, ia = base.Iv, base.Cx, base.const, base.ia
N = base.N
RADIUS = F("2.4048255")
conj = jets.conj


def scaled_symbols(u):
    """Return z_n, v_n and (H'_0/H_0-i)/u without cancellation at u=0."""
    # z_n = i^n sqrt(r) exp(-ir) H_n(r), z_j = z_* (1 + u a_j), j=0,1.
    a = []
    for n in (0,1):
        coeff = [Cx(const(ia._ak(k,n))).timesi(k) for k in range(1,10)]
        pol = coeff[-1]
        for c in reversed(coeff[:-1]):
            pol = pol*u + c
        rem = Iv(1)
        for _ in range(9):
            rem = rem*u
        dx = const(2*abs(ia._ak(10,n)))*rem
        dy = const(2*abs(ia._ak(11,n)))*rem*u
        a.append(pol+Cx(Iv(-dx.hi,dx.hi),Iv(-dy.hi,dy.hi)))
    lead = Cx(Iv(1),Iv(-1))/ia.PI.sqrt()
    one = Cx(Iv(1))
    z = [lead*(one+aa*u) for aa in a]
    ratio = (a[1]-a[0])/(one+a[0]*u)
    excess = ratio.timesi()
    # v_n = -u z_0 (z_n/z_0)' where the prime differentiates in u.
    # For n=1 the adjacent-order formula is v_1=-z_1+i z_0(1-(z_1/z_0)^2)/u.
    v = [Cx(Iv(0)), -z[1]-z[0].timesi()*ratio*(one+one+ratio*u)]
    for n in range(1,N):
        v.append(v[-2]+(v[-1]-z[n]).timesi()*(2*n*u))
        z.append(z[-2]+z[-1].timesi()*(2*n*u))
    return z,v,excess


def multiplier_rows(radius):
    trace = base.trace
    (jl,_),(_,yh) = trace.bessel_rows(radius,1)[0]
    pivot = max(1,(yh/jl).__ceil__())
    factors = (F(9,8),F(5,4),F(3,2),F(7,4),F(2),F(5,2),F(3),F(4),F(6),
               F(8),F(12),F(16),F(24))
    return trace.trace_data(radius,[pivot*s for s in factors],F(32),N)


def anchor_caps(rows,tails):
    anchor = base.hankel.point_enclosure(32,N)
    mags = [const(base.trace.usqrt(F(max(map(abs,x))**2+max(map(abs,y))**2,
                                      base.hankel.SCALE**2))) for x,y in anchor]
    mags[0] = (2/(ia.PI*32)).sqrt()
    # For all r>=32, sqrt(r/32) M_n(r) <= mags[n], also on the entire tail.
    estimates = []
    for j in (0,1):
        costs = []
        for lam,weights,total in rows:
            s1 = sum((w*m*(n**j) for n,(w,m) in enumerate(zip(weights,mags))),Iv(0))
            s2 = sum((w*(m*(n**j)).sqr() for n,(w,m) in enumerate(zip(weights,mags))),Iv(0))
            s1 += tails[1,j]*(32**j)
            s2 += tails[2,2*j]*(32**(2*j))
            val = (1+lam.sqr()).sqrt()/2*(s1+(total*s2).sqrt())
            costs.append(float(val.hi))
        estimates.append(Iv(min(costs)))
    return estimates


def test_boxes(radius, radial=512, angles=128):
    rows,tails = multiplier_rows(radius)
    far,angular = anchor_caps(rows,tails)
    assert far.sqr().hi < 8            # 256/32 = 8.
    extra = jets.tail_table(radius,F(32))
    # In 162 the entire j-th tail is proportional to the j-th power of the
    # seed M_N(32). Replace its monotone-from-radius-four bound by the
    # fixed-point Hankel enclosure at 32 itself, retaining the same ratios.
    old = base.trace.hankel2_upper(F(32),N)[N]
    re,im = base.hankel.point_enclosure(32,N)[N]
    new = F(max(map(abs,re))**2+max(map(abs,im))**2,base.hankel.SCALE**2)
    for key in tuple(extra):
        if key[0] == 1:
            extra[key] = extra[key]*const(base.trace.usqrt(new)/base.trace.usqrt(old))
        elif key[0] == 2:
            extra[key] = extra[key]*const(new/old)
    left = np.arange(radial)
    u = Iv(1/256+(1/32-1/256)*left/radial,1/256+(1/32-1/256)*(left+1)/radial)
    # radial is a power of two; the displayed endpoints are exact.
    assert radial > 0 and radial & (radial-1) == 0
    assert angles > 0 and angles & (angles-1) == 0
    u = Iv(u.lo[:,None],u.hi[:,None])
    z,v,excess = scaled_symbols(u)
    assert np.all((excess*u+Cx(Iv(0),Iv(1))).absup()<2)
    alpha = Iv(np.arange(angles)[None,:]/angles,(1+np.arange(angles))[None,:]/angles)
    j = angular.sqr()*32*u*alpha                    # r^2 sin^2 theta
    sint = u*j.sqrt()
    assert np.all(sint.hi < 1)
    c = (1-sint.sqr()).sqrt()
    d = j*u/(1+c)                                  # r(1-cos theta), forward cone
    sn,cs = jets.wall.trig(-d)
    wave = Cx(cs,sn)
    phase = Cx(c,sint)
    powers = [Cx(Iv(1))]
    for _ in range(N):
        powers.append(powers[-1]*phase)
    h = [w*(-n*n)*u for n,w in enumerate(z)]
    good_f = np.zeros((radial,angles),bool)
    good_b = good_f.copy()
    for lam,weights,total in rows:
        factor = Cx(lam,Iv(1))*0.5
        b = (1+lam.sqr())*total/4
        cenh, cenv, rearh, rearv = [Cx(Iv(0)) for _ in range(4)]
        rearp, frontp, fronta, reara = [Cx(Iv(0)) for _ in range(4)]
        gh, gv, gp, ga = [Iv(0) for _ in range(4)]
        cross, hp, vp = [Cx(Iv(0)) for _ in range(3)]
        for n,(w,hn,vn,zn,angle) in enumerate(zip(weights,h,v,z,powers)):
            cw = angle.re*w
            sh,sv = hn*cw,vn*cw
            sign = (-1)**n
            cenh += sh
            cenv += sv
            rearh += sh*sign
            rearv += sv*sign
            frontp += zn*cw
            rearp += zn*cw*sign
            da = zn*w*angle.im*(-n)
            fronta += da
            reara += da*(-sign)
            hp += (hn*conj(zn))*w
            vp += (vn*conj(zn))*w
            ga += w*zn.abs2()*(n*n)
            gh += w*hn.abs2()
            gv += w*vn.abs2()
            gp += w*zn.abs2()
            cross += (hn*conj(vn))*w
        # Finite symbols acquire sqrt(u); the tail bounds refer to physical H_n(r).
        # At 32<=r<=256: n^2/r <=32(1+n/32)^2; r|H'-T0 H| <=768(1+n/32)M_n.
        eh = extra[1,2]*32
        ev = extra[1,1]*768
        ab = (1+lam.sqr()).sqrt()/2
        mh = wave*Cx(-j*u,-c) - factor*cenh*u.sqrt()
        mv = wave*(-Cx(Iv(0),d)-excess) - factor*cenv*u.sqrt()
        mh = jets.inflate(mh,eh*ab)
        mv = jets.inflate(mv,ev*ab)
        gh = gh*u+extra[2,4]*(32**2)
        gv = gv*u+extra[2,2]*(768**2)
        gp = gp*u+extra[2,0]
        cov = jets.inflate(cross*u,extra[2,3]*(32*768))
        dh = (mh.abs2()-b*gh).lo
        dv = (mv.abs2()-b*gv).lo
        ch = ((mh*conj(mv)).re-b*cov.re).hi
        root = (Iv(np.maximum(0,dh))*Iv(np.maximum(0,dv))).sqrt().lo
        good_f |= (dh>0)&(dv>0)&(ch<root)
        # On the rear cone the incident phase is arbitrary. The scaled second
        # angular derivative and the radial reading must have the same sign
        # of imaginary part after division by that phase.
        hrad = (Iv((rearh*factor).absup())*u.sqrt()+eh*ab+(b*gh).sqrt())
        vrad = (Iv((rearv*factor).absup())*u.sqrt()+ev*ab+(b*gv).sqrt())
        good_b |= (c.lo>hrad.hi)&(((1+c)/u+excess.im).lo>vrad.hi)
        erad = Iv((rearp*factor).absup())*u.sqrt()+extra[1,0]*ab+(b*gp).sqrt()
        good_b |= erad.hi<1
        if good_f.all() and good_b.all():
            break

        # Pressure and the angular derivative are orthogonal observation
        # rows (opposite signed angular orders cancel). The two curvature
        # rows are also orthogonal to the angular derivative.
        unit = u.sqrt()
        damp = extra[1,0]*ab
        daerr = extra[1,1]*(32)*ab
        ga = ga*u + extra[2,2]*(32**2)
        hp = jets.inflate(hp*u,extra[2,2]*32)
        vp = jets.inflate(vp*u,extra[2,1]*768)
        rh,rv = hp/gp,vp/gp
        # The true covariance denominator is positive and lies in gp.
        gh1 = gh - hp.abs2()/gp
        gv1 = gv - vp.abs2()/gp
        cross1 = cov - (hp*conj(vp))/gp
        cp,ca = frontp*factor*unit,fronta*factor*unit
        mp = jets.inflate(wave-cp,damp)
        ma = jets.inflate(-wave.timesi()*j.sqrt()-ca,daerr)
        remain = b-mp.abs2()/gp-ma.abs2()/ga
        hr,vr = mh-rh*mp,mv-rv*mp
        dh1 = (hr.abs2()-remain*gh1).lo
        dv1 = (vr.abs2()-remain*gv1).lo
        ch1 = ((hr*conj(vr)).re-remain*cross1.re).hi
        root1 = (Iv(np.maximum(0,dh1))*Iv(np.maximum(0,dv1))).sqrt().lo
        good_f |= (remain.hi<0)|((dh1>0)&(dv1>0)&(ch1<root1))
        cp,ca = rearp*factor*unit,reara*factor*unit
        mpmin = Iv(np.maximum(0,(1-Iv(cp.absup())-damp).lo))
        mamin = Iv(np.maximum(0,(j.sqrt()-Iv(ca.absup())-daerr).lo))
        remain = b-mpmin.sqr()/gp-mamin.sqr()/ga
        # Negative remaining budget already excludes both zero readings.
        rem = Iv(np.maximum(0,remain.hi))
        noise_h = Iv((rearh*factor*unit-rh*cp).absup())+eh*ab+Iv(rh.absup())*damp
        noise_v = Iv((rearv*factor*unit-rv*cp).absup())+ev*ab+Iv(rv.absup())*damp
        hpos = c-rh.im-noise_h-(rem*gh1).sqrt()
        vneg = (1+c)/u+excess.im+rv.im-noise_v-(rem*gv1).sqrt()
        good_b |= (remain.hi<0)|((hpos.lo>0)&(vneg.lo>0))
    print(f"a={radius}, angular bound {angular.hi:.6f}, exterior anchor {far.hi:.6f}, "
          f"forward/rear boxes unresolved {np.sum(~good_f)}/{np.sum(~good_b)} "
          f"of {good_f.size} (bounds rounded for display).",flush=True)
    return good_f.all() and good_b.all()


@lru_cache(maxsize=16)
def certify_far_guard(radius=RADIUS):
    assert 0 < F(radius) <= RADIUS
    assert test_boxes(RADIUS)
    return True


if __name__ == "__main__":
    radius = F(sys.argv[1]) if len(sys.argv)>1 else RADIUS
    radial = int(sys.argv[2]) if len(sys.argv)>2 else 512
    angles = int(sys.argv[3]) if len(sys.argv)>3 else 128
    assert test_boxes(radius,radial,angles)
