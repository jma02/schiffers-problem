# Figure 1 has a singleton one-wave list

At \(k=1\), for **every single incident plane direction**, the nonsymmetric obstacle in Figure 1 is the only bounded planar sound-soft obstacle with \(C^2\) boundary and connected exterior yielding its full calibrated complex far field. A competing obstacle may have several components, and its size and location are unrestricted. For the true obstacle we prove the uniform bound
\[
       |U(x)-e^{id\cdot x}|<0.945\qquad (|x|\ge 3.75,\ |d|=1).
\]
The experiment uses \(d=(1,0)\). Its finite microphone samples illustrate the full-aperture datum. The uniqueness assertion uses the exact full far field. [Figure geometry](../../numerics/finite_list_setup_field.py)

## A geometric certificate for a star-shaped reference

Scale coordinates so \(k=1\). Let a \(C^2\) reference obstacle be strictly star-shaped about the origin, with boundary \(\Gamma\), outer normal \(\nu\), and \(h=y\cdot\nu>0\). Write \(r=|y|\), \(d\mu=ds/h\) and let \(0<b\le r\le a\) on \(\Gamma\). Take \(b\le\rho\le a<R\). Define
\[
 A_d^2=\int_\Gamma [1/4+(r-d\cdot y)^2]\,d\mu,\qquad
 B=\int_\Gamma r^2\,d\mu,\qquad D=\int_\Gamma(r-\rho)^2\,d\mu.
\]
Using \(H_j=H^{(1)}_j\), set \(\gamma=|H_0(R)|/|H_0(\rho)|\). The exact physical scattered field satisfies
\[
 \sup_{|x|\ge R}|U(x)-e^{id\cdot x}|
 \le \gamma+\frac{A_d}{2}
 \left[ |H_1(R-a)|\sqrt B+\gamma |H_1(b)|\sqrt D \right].             \tag{1}
\]
If this bound is below one and \(R<j_{1,1}\), the reference is uniquely determined among all the stated obstacles at that incidence.

To prove (1), let \(q=\partial_\nu U\). The exterior Morawetz–Ludwig estimate with star center zero gives \(\|\sqrt h\,q\|_2\le 2A_d\). Briefly, for the incident \(P=e^{id\cdot y}\) put \(MP=(y\cdot\nabla+1/2-ir)P\), so \(\|MP/\sqrt h\|_2=A_d\). Integrate the divergence of the Morawetz flux for the scattered field across the exterior and for \(P\) across the solid. The outgoing flux at infinity vanishes. Both bulk integrals are nonnegative, giving \(\int h|q|^2\,ds\le2\Re\int q\overline{MP}\,ds\); weighted Cauchy–Schwarz gives the estimate. The full flux and signs are derived in [the star-shaped wall estimate](../../Schiffer_Ansh/scratchpad/mfs-beam-residual-validation.md).

The zero extension of the native total through the material is \(P-Sq\), where \(S\) uses \(\Phi(x,y)=iH_0(|x-y|)/4\). In particular \(\int_\Gamma\Phi(0,y)q(y)\,ds=1\). For each exterior point put \(c_x=H_0(|x|)/H_0(\rho)\). Subtract \(c_x\Phi(0,y)\) from the integration kernel for the scattered field and retain the known scalar \(c_x\) separately. Nicholson's positive integral makes \(|H_0|,|H_1|\) decreasing on the positive radius axis. Since \(H'_0=-H_1\), the ordinary one-dimensional mean-value bound applied first between \(|x-y|\) and \(|x|\), then between \(r\) and \(\rho\), gives
\[
 4|\Phi(x,y)-c_x\Phi(0,y)|
 \le |H_1(R-a)| r+\gamma |H_1(b)|\,|r-\rho|
 \qquad(|x|\ge R).
\]
Here \(|c_x|\le\gamma\). The weighted Cauchy–Schwarz and triangle inequalities now give (1). The subtraction uses one interior value fixed by the physical Dirichlet representation. It requires no approximation to the wall conormal. [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

If (1) is below one, the total is nonzero everywhere on \(|x|\ge R\). This entire exterior belongs to the unbounded nonzero chamber, so the intrinsic data enclosure is contained in \(\overline B_R\). Equivalently, a competitor reaching radius \(R\) or farther has a farthest wall point there. Its outward radial ray is in the unbounded joint exterior, where Rellich equality and continuity would make the native total zero at that point. Thus both candidates lie in \(B_R\). A distinct candidate would furnish a bounded discrepancy component \(C\subset B_R\) with two independent real Dirichlet eigenfunctions at eigenvalue one. The independence follows by continuation of the two native quadratures and their nonzero standing-plane asymptotics. The min–max principle gives \(1\ge\lambda_2(C)\ge\lambda_2(B_R)=j_{1,1}^2/R^2>1\). This argument includes crossing rivals and buried components. [General discrepancy argument](../../finite_list_short.tex#L292) · [First positive \(J_1\) zero](109-disk-sign.md)

## Numerical inequalities with rigorous enclosure

Set \(R=3.75,\rho=0.36,a=0.502,b=0.22\). The true wall is
\[
 y(t)=f(t)(\cos t,\beta\sin t),\qquad
 f=0.38[1+0.20\cos(3t+0.3)+0.12\sin(2t)],\quad\beta=0.86.
\]
In particular \(0.86(0.38)(0.68)\le r\le0.38(1.32)\). Its positive radial determinant gives \(d\mu=|y'|^2dt/(\beta f^2)\). To bound \(A_d\) simultaneously on the unit circle use \(v=\int r y\,d\mu,\ T=\int yy^{\mathsf T}\,d\mu\). Then \(A_d^2\le\int d\mu/4+B+2|v|+\max(T_{11},T_{22})+|T_{12}|\). Outward interval integration and Bessel series enclose all quantities as follows.

| Quantity | Upper bound |
| --- | ---: |
| \(A_d^2\), every unit \(d\) | 3.659 |
| \(B\) | 0.98535 |
| \(D\) | 0.028442 |
| \(\gamma\) | 0.34683 |
| \(|H_1(R-a)|\) | 0.45001 |
| \(|H_1(b)|\) | 3.04364 |

Their substitution gives \(0.944338\) as an upper bound in (1), while \(\lambda_2(B_R)>1.0440\). Strictness and continuity of all six inputs also give singleton lists for sufficiently small \(C^2\) perturbations of this reference and sufficiently small changes of frequency, uniformly in the incident angle after rescaling. No regularity or smallness condition beyond the original obstacle class is imposed on a rival.

The following standalone Python check uses mpmath interval arithmetic. Each angular panel encloses the integrand on its whole width. In the Bessel series the next ordinary coefficient after the 40 retained terms has modulus \(e\), with all successive ratios below \(4/41^2\). The harmonic weight at future index \(40+j\) is at most \(2(41+j)\), so the ordinary and weighted tails are bounded by \(2e\) and \(200e\). [Integer-order series](https://dlmf.nist.gov/10.8.E1)

```python
from mpmath import iv

iv.dps = 30
Q = iv.mpf
N = 4096
w = 2*iv.pi/N
beta = Q('.86')
mom = [Q(0) for _ in range(8)]
for i in range(N):
    t = Q([i,i+1])*w
    c,s = iv.cos(t),iv.sin(t)
    f = Q('.38')*(1+Q('.20')*iv.cos(3*t+Q('.3'))+Q('.12')*iv.sin(2*t))
    fp = Q('.38')*(-Q('.60')*iv.sin(3*t+Q('.3'))+Q('.24')*iv.cos(2*t))
    x,y = f*c,beta*f*s
    speed2 = (fp*c-f*s)**2 + (beta*(fp*s+f*c))**2
    mass = w*speed2/(beta*f**2)
    r2 = x**2+y**2
    r = iv.sqrt(r2)
    for j,u in enumerate([Q(1)/4,r2,(r-Q('.36'))**2,r*x,r*y,x*x,x*y,y*y]):
        mom[j] += mass*u
B0,B2,D2,v1,v2,xx,xy,yy = mom
A2 = B0+B2+2*iv.sqrt(v1**2+v2**2)+max(xx.b,yy.b)+abs(xy)
assert A2<Q('3.659') and B2<Q('.98535') and D2<Q('.028442')

def hankel_abs(n,z):
    x=Q(z)/2
    term=x**n
    j=Q(0)
    weighted=Q(0)
    harm=Q(0)
    for ell in range(40):
        j += term
        weighted += term*(2*harm+(Q(1)/(ell+1) if n==1 else 0))
        harm += Q(1)/(ell+1)
        term *= -x**2/((ell+1)*(ell+1+n))
    j += Q([-2,2])*abs(term)
    weighted += Q([-200,200])*abs(term)
    y=(2*(iv.log(x)+iv.euler)*j-weighted-(1/x if n==1 else 0))/iv.pi
    return iv.sqrt(j**2+y**2)

gamma=hankel_abs(0,'3.75')/hankel_abs(0,'.36')
h1=hankel_abs(1,'3.248')
h2=hankel_abs(1,'.22')
assert gamma<Q('.34683') and h1<Q('.45001') and h2<Q('3.04364')
upper=gamma+iv.sqrt(A2)/2*(h1*iv.sqrt(B2)+gamma*h2*iv.sqrt(D2))
print(upper)
assert upper<Q('.945')
```
