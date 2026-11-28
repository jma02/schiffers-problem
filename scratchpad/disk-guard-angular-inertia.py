"""Validated disk guard, k=1, radial data from MPFR; NumPy + mpmath needed.

Print interval certificates for the normalized quadratic form (divide by 2*pi*r).
The 2-by-2 sign-split compression uses u and v+|u|, bounding the defect
from above by dropping the interior DtN multipliers at orders >=4.
"""
import ctypes as ct
import math
import numpy as np
from mpmath import iv

iv.dps = 40
I = iv.mpf
R, r = 35/8, 59/16
L, N = 24, 65536
lib = ct.CDLL('libmpfr.so.6')
class MPFR(ct.Structure):
    _fields_ = [('precision', ct.c_long), ('sign', ct.c_int),
                ('exponent', ct.c_long), ('mantissa', ct.POINTER(ct.c_ulong))]
P = ct.POINTER(MPFR)
for name, args, result in [('init2',[P,ct.c_long],None),('set_d',[P,ct.c_double,ct.c_int],ct.c_int),('get_d',[P,ct.c_int],ct.c_double),('jn',[P,ct.c_long,P,ct.c_int],ct.c_int),('yn',[P,ct.c_long,P,ct.c_int],ct.c_int),('const_pi',[P,ct.c_int],ct.c_int),('mul_d',[P,P,ct.c_double,ct.c_int],ct.c_int),('cos',[P,P,ct.c_int],ct.c_int)]:
    op = getattr(lib,'mpfr_'+name); op.argtypes=args; op.restype=result
X,Y,PI=MPFR(),MPFR(),MPFR()
for value in [X,Y,PI]: lib.mpfr_init2(value,160)
lib.mpfr_const_pi(PI,0)
def bessel(name,l,x):
    lib.mpfr_set_d(X,x,0)  # r and R are dyadic, represented exactly.
    op=getattr(lib,'mpfr_'+name); op(Y,l,X,3); lo=lib.mpfr_get_d(Y,3)
    op(Y,l,X,2); hi=lib.mpfr_get_d(Y,2); return I([lo,hi])

def rotate(a,b,l):
    return [(a,b),(-b,a),(-a,-b),(b,-a)][l%4]

coeff=[]; mu=[]
for l in range(L+1):
    j,y=[bessel(s,l,R) for s in ['jn','yn']]
    z,w=[bessel(s,l,r) for s in ['jn','yn']]
    zd=l*z/r-bessel('jn',l+1,r); wd=l*w/r-bessel('yn',l+1,r)
    s=j*j/(j*j+y*y); t=-j*y/(j*j+y*y)
    def wall(z,w): return rotate(z-s*z+t*w,-s*w-t*z,l)
    coeff.append((*wall(z,w),*wall(zd,wd)));mu.append(zd/z)

# For m>L, |a_m| <= 2 A^m/m!, |b_m| <= 3(2+m/r) A^m/m!, A=R^2/(2r).
# J_m>0 on [r,R] by its alternating series, |J_m(x)|<= (x/2)^m/m!.
# At each endpoint Y_{m+1}<Y_m<-1 inductively by the Bessel recurrence.
# Same negativity between endpoints follows from (sqrt(x)Y_m)'' =
# ((m^2-1/4)/x^2-1)sqrt(x)Y_m and the maximum principle. Thus
# (x^m J_m)'=x^m J_{m-1}>0 and (x^m Y_m)'=x^m Y_{m-1}<0, giving
# |H_m(r)/H_m(R)| <= (R/r)^m. |H_{m-1}(r)|<2|H_m(r)| bounds H'_m.
for x in [r,R]: assert bessel('yn',L,x) < bessel('yn',L-1,x) < -1
A=I(R)**2/(2*r); m=L+1
# This dominates all four Fourier tail bounds, including one angular derivative.
# Successive majorants have ratio <=(A/(m+1))((m+1)/m)^2 < 1/8.
assert A/(m+1)*(I(m+1)/m)**2 < I(1)/8
um=6*m*(2+I(m)/r)*A**m/math.factorial(m)*8/7
assert um < I('1e-9')
for j,lim in [(0,3),(1,3),(2,5),(3,5)]:
    assert sum((1+(l>0))*abs(c[j]) for l,c in enumerate(coeff))+um < lim
for j,lim in [(0,10),(1,10),(2,16),(3,16)]:
    assert sum(2*l*abs(c[j]) for l,c in enumerate(coeff))+um < lim

# Rigorous point-sample error control for the low Fourier moments. MPFR
# evaluates cos to 160 bits at the nearest 160-bit value of 2*pi*j/N.
# Both pre-rounding errors are <2^-150; binary64 round-to-nearest adds <2^-52.
theta_cos=[]
for j in range(N):
    lib.mpfr_mul_d(X,PI,2*j/N,0);lib.mpfr_cos(Y,X,0)
    theta_cos.append(lib.mpfr_get_d(Y,0))
cos=np.array(theta_cos);idx=np.arange(N)
point=np.zeros((4,N))
for l,cs in enumerate(coeff):
    for j,c in enumerate(cs):
        midpoint=float(c.mid); assert abs(c-I(midpoint)) < I('1e-13')
        point[j]+=(1+(l>0))*midpoint*cos[(l*idx)%N]
# Truncation <1e-9; 25 rounded bounded additions/products, coefficient errors
# and cosine errors add <1e-10. Each physical sample error is <2e-9.
u,v,p,q=point

def mean_bound(samples,lipschitz):
    assert np.max(abs(samples))<200
    # Worst-case sequential roundoff of a length-N floating sum divided by N
    # is < 200*N*2^-52. The sample/product errors for these formulas are <2e-7.
    # Each sample represents its midpoint cell, average distance pi/(2N)<2/N.
    margin=I('1e-5')+I(2)*lipschitz/N
    return I(float(np.mean(samples)))+I([-1,1])*margin
# |u|,|v|<=3, |p|,|q|<=5 and angular derivatives <=10,16. Thus 98
# controls the Lipschitz constant of each primal trace-times-conormal product.
e11=mean_bound(u*p,98); e12=mean_bound(u*q+abs(u)*p,196)
e22=mean_bound(v*q+2*abs(u)*q+u*p,392)
for l in range(4):
    cos_l=cos[(l*idx)%N]; a=mean_bound(u*cos_l,10+3*l)
    b=mean_bound((v+abs(u))*cos_l,20+6*l); factor=(1+(l>0))*mu[l]
    e11-=factor*a*a; e12-=factor*a*b; e22-=factor*b*b
# Omitted multipliers at angular degrees >=4 are positive: their radial
# shifted energy is positive since l^2/r^2>1; they only lower this matrix.
assert e11 < 0 and e22 < 0 and e11*e22-e12**2>0
# A positive ordinary two-phase direction uses the smooth v-channel. For
# m>L, 0<mu_m<=m/r by testing its coercive radial variational problem with
# the harmonic radial extension. The absolute tail below is <1e-9 by the
# preceding coefficient bounds (each of their full l-weighted sums <1e-9).
vv=sum((1+(l>0))*(a[1]*a[3]-mu[l]*a[1]**2) for l,a in enumerate(coeff))+I(['-1e-9','1e-9'])
assert vv>0
for name,x in [('split_u_u',e11),('split_u_v+abs_u',e12),('split_v+abs_u_v+abs_u',e22),('ordinary_v_v',vv)]: print(name,float(x.a),float(x.b))

# An independent analytic angular test, f=1+sqrt(2/3)cos(2 theta).
# f'^2-f^2 has zero mean and primitive B=-b sin(2theta)-(5/12)sin(4theta).
# Use the two channels u, v+rho*f. The scalar boundary energies involving
# a native channel are ordinary Green identities. The last term uses B.
rho=np.sqrt(u*u+v*v); assert np.min(rho)>.01
cth=u/rho; sth=v/rho; c2=cth*cth-sth*sth; s2=2*cth*sth
beta=math.sqrt(2/3); f=1+beta*c2; B=-beta*s2-5/6*s2*c2
z=rho*f
energy=(u*p+v*q)*f*f+(u*q-v*p)*B
a11=mean_bound(u*p,98);a12=mean_bound(u*q+z*p,558)
a22=mean_bound(v*q+2*z*q+energy,4600)
for l in range(4):
    cl=cos[(l*idx)%N]; a=mean_bound(u*cl,10+3*l)
    b=mean_bound((v+z)*cl,70+13*l); factor=(1+(l>0))*mu[l]
    a11-=factor*a*a; a12-=factor*a*b; a22-=factor*b*b
assert a11<0 and a22<0 and a11*a22-a12**2>0
for name,x in [('analytic_u_u',a11),('analytic_cross',a12),('analytic_diagonal',a22)]:
    print(name,float(x.a),float(x.b))

# The alternating J_m series is positive on (0,R] for m>=4. Recursing
# (J_m/x^m)'=-J_{m+1}/x^m now proves positivity for m=3,2 on (0,R].
assert bessel('jn',3,R)>0 and bessel('jn',2,R)>0
assert bessel('jn',1,r)>0 and bessel('jn',1,R)<0
assert bessel('jn',0,r)<0 and bessel('jn',0,R)<0

# On the full closed annulus certify the continuous extension of
# G(s,phi)=U(s,phi)/(R-s), with wall limit -partial_s U(R,phi).
# For a radial coefficient A_m(s) put x=log(R/s), Z(x)=A_m(Re^-x).
# Z''=(m^2-s^2)Z, Z(0)=0 and |Z'(0)|=2/(pi |H_m(R)|) by the Wronskian.
# Volterra comparison with Z''=gamma^2 Z, gamma=max(m,R), bounds the
# radial gradient of G by half sup|U_ss|, and its angular gradient by sup|U_sphi|.
outer_bessel_j = []
outer_bessel_y = []
phase_factors = []
angular_bound = I(0)
radial_bound = I(0)
log_radius_ratio = iv.ln(I(R) / r)
for order in range(L + 1):
    j = bessel('jn', order, R)
    y = bessel('yn', order, R)
    outer_bessel_j.append(j)
    outer_bessel_y.append(y)
    norm_squared = j*j + y*y
    phase_factors.append(rotate(j / norm_squared, -y / norm_squared, order + 1))

    wall_derivative = 2 / (iv.pi * iv.sqrt(norm_squared))
    gamma = max(order, R)
    exponential = iv.exp(gamma * log_radius_ratio)
    cosh = (exponential + 1 / exponential) / 2
    sinh = (exponential - 1 / exponential) / 2
    multiplicity = 1 + (order > 0)
    angular_bound += multiplicity * order * wall_derivative * cosh / r
    radial_bound += multiplicity * wall_derivative * (gamma*sinh + cosh) / (2*r*r)

# The outer derivative recurrence and |H_{m-1}(R)|<2|H_m(R)| give
# |A'_m(R)| <= 3(2+m/R)(R/2)^m/m!. For m>=25, exp(m*x0)=(R/r)^m.
# The inequalities R/r<2 and R(m+1)/(2r^2)<2m give the same tail
# majorant for both derivatives and for the normalized field itself.
derivative_tail = 2 * um
assert derivative_tail < I('2e-9')
assert angular_bound + derivative_tail < 21
assert radial_bound + derivative_tail < 4

radial_cells = 512
angle_cells = 16384
angular_indices = np.arange(angle_cells) * (N // angle_cells)
cos_table = np.array([cos[(order * angular_indices) % N] for order in range(L + 1)])
observed_min = float('inf')
for row in range(radial_cells):
    # Both radii and every radial midpoint are represented exactly in binary64.
    radius = r + (R - r) * (row + .5) / radial_cells
    amplitudes = np.zeros((2, L + 1))
    for order, factors in enumerate(phase_factors):
        j = bessel('jn', order, radius)
        y = bessel('yn', order, radius)
        radial_factor = (j*outer_bessel_y[order] - y*outer_bessel_j[order]) / (R - radius)
        for coordinate, phase_factor in enumerate(factors):
            interval = (1 + (order > 0)) * radial_factor * phase_factor
            midpoint = float(interval.mid)
            assert abs(interval - I(midpoint)) < I('1e-12')
            amplitudes[coordinate, order] = midpoint
    assert np.max(np.sum(abs(amplitudes), axis=1)) < 10
    samples = np.einsum('jm,mt->jt', amplitudes, cos_table, optimize=False)
    row_min = np.min(np.sqrt(np.sum(samples * samples, axis=0)))
    observed_min = min(observed_min, float(row_min))

# Truncation (<2e-9), the 25 coefficient errors, bounded dot-product and
# cosine roundoff and the square root contribute less than 1e-7 in modulus.
# Every point of the closed annulus is within half a cell in each coordinate.
certified = (I(observed_min) - I('1e-7') - 4*I(R-r)/(2*radial_cells)
             - 21*iv.pi/angle_cells)
assert certified > I(1)/64
print('annular sampled minimum', observed_min, 'uniform lower bound', float(certified.a))
