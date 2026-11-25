# A three-dimensional constant-ball transmission field has no interior zero wall

Let \(k>\kappa>0\) be the exterior and interior wave numbers of a penetrable ball in \(\mathbb R^3\) with standard transmission of the field and its normal derivative. The incidence is a real traveling plane wave. In any plane containing its axis, the entire continuation of the interior field has locally finitely many real zeros. By axial symmetry, a real nodal wall cannot occur in the open ball. The proof below gives the meridional assertion for the full class of regular partial-wave multipliers (1), including an integrable correction to the leading multiplier. The radial coefficient calculation for the ball is the separate transmission input.

Choose axial coordinate \(x\) and a signed transverse coordinate \(y\) in a meridian plane. Use the regular spherical partial waves of the axial plane wave at \(\kappa\), with incident coefficients \((2l+1)i^l\) for \(j_l(\kappa r)P_l(x/r)\). Write \(U\) for the field multiplied in these modes by
\[
   a_l=c\rho^l+\int_0^{\log\rho} g(t)e^{lt}\,dt+h_l,\qquad
   \rho=k/\kappa>1,\quad c\ne0,\quad g\in L^1.                         \tag{1}
\]
Here the field with multipliers \(h_l\) is an \(L^1\) Herglotz field at \(\kappa\). In particular exponentially decaying sequences qualify by their uniformly convergent Legendre density series. The terms in the radial Laplace correction with multiplier \(R^l\), \(0\le R<1\), also qualify for any finite mixing measure, by the spherical Poisson kernel of integral one for each \(R\). Coefficients in (1) may be complex. All these fields extend holomorphically in the two meridian variables; the factorial decay of the regular radial waves gives locally uniform convergence after any bounded exponential multiplier. We consider its joint zeros with \(U^\#(x,y)=\overline{U(\bar x,\bar y)}\). At real points these are precisely the real zeros of \(U\).

For the transmission input, the three-dimensional regular radial solution normalized to \(r^l\) at zero is \(r^l H_l(r)\), where
\[
 H_l(r)=1-\int_0^r s\,q(s)^2 H_l(s)\frac{1-(s/r)^{2l+1}}{2l+1}\,ds ,
\]
with piecewise wave number \(q\). This is exactly the [planar radial Volterra equation](constant-penetrable-disk-zero-set.md) at order \(m=l+1/2\). Thus at a fixed exterior radius \(b\), the free-to-transmitted ratio \(H_l^0(b)/H_l(b)\) is \(1+\int_0^\infty G(t)e^{-(l+1/2)t}\,dt\) for all large \(l\), where \(G\) is integrable with a fixed exponential weight. The incident radial normalizations \(k^l/(2l+1)!!\) and \(\kappa^l/(2l+1)!!\) give the factor \(\rho^l\). If \(\beta_l\) is the outgoing spherical Hankel coefficient relative to the incident regular mode, then \(|\beta_l|\le C D^l/[(2l+1)!!]^2\) with \(D\) independent of \(b\). Apply the bounded volume scattering inverse on the physical ball to a single unit-normalized spherical harmonic times \(j_l(kr)\), then project the resulting volume source against the same regular radial mode. Each such factor contributes at most \(C D_1^l/(2l+1)!!\). The free partial-wave Green kernel in this normalization has prefactor \(ik\), independent of \(l\). At fixed \(kb\), the ratio of the outgoing to the regular spherical Bessel function is bounded for large \(l\) by \(C_b(2l-1)!!(2l+1)!!/(kb)^{2l+1}\). Matching at sufficiently large fixed \(b\) therefore changes the approximate coefficient \(\rho^l H_l^0(b)/H_l(b)\) by an exponentially decaying sequence. Finally truncate the Laplace integral beyond any \(T>\log\rho\), incurring another exponentially decaying sequence. Use the spherical Poisson densities for the remaining \(R=\rho e^{-t}<1\) terms. This proves (1) with \(c=1\), with finitely many low modes absorbed into the density. [Fixed-argument Bessel asymptotics](https://dlmf.nist.gov/10.19)

## Inverting the angular average

Fix \(t>0\), write \(A=\kappa\cosh t\), \(B=\kappa\sinh t\), \(b_s=\sqrt{s^2-\kappa^2}\), \(a=A-\kappa\), and \(C_t=\sqrt{\kappa}\sinh(t)/\sqrt2\). For the original or conjugate field take \(p=ix\) or \(p=-ix\), respectively. The average of the complex incident waves with axial wave number \(s\) over all transverse rotations is
\[
                      E_s(p,y)=e^{sp} I_0(b_s y).
\]
Its multiplier on the corresponding axial plane wave is \(P_l(s/\kappa)\). This follows by azimuthal averaging of the spherical-harmonic addition formula, first for real directions, then by analytic continuation. The Mehler–Dirichlet formula continued to imaginary angle is
\[
   P_l(\cosh t)=\frac{\sqrt2}{\pi}
        \int_0^t\frac{\cosh((l+1/2)v)}{\sqrt{\cosh t-\cosh v}}\,dv .
\]
Inverting this Abel integral and integrating by parts gives the field with multiplier \(\cosh((l+1/2)t)\):
\[
 \mathcal D_t(p,y)=C_t e^{Ap}\left[
   \frac{I_0(By)}{\sqrt a}+\frac12\int_0^a
   \frac{I_0(By)-e^{-hp}I_0(b_{A-h}y)}{h^{3/2}}\,dh\right].               \tag{2}
\]
For the inverse, multiply the first Abel integral in the variable \(z=\cosh t\) by the complementary kernel, use \(\int_u^z[(s-u)(z-s)]^{-1/2}ds=\pi\), and differentiate in \(t\). After \(s=\kappa z\) this is \(C_t[E_\kappa/\sqrt a+\int_\kappa^A \partial_sE_s/\sqrt{A-s}\,ds]\), which gives (2). The apparent lower endpoint singularity of \(\partial_s I_0(b_s y)\) is removable by the even Taylor expansion of \(I_0\). The identity can also be proved on each mode, then summed locally uniformly. [NIST DLMF, Mehler–Dirichlet formula](https://dlmf.nist.gov/14.12.E1)

The identity \(e^{lt}=2e^{-t/2}\cosh((l+1/2)t)-e^{-(l+1)t}\) reduces (1) to one nonzero multiple of \(\mathcal D_{t_0}\), an \(L^1(0,t_0)\) superposition of \(\mathcal D_t\) with \(t_0=\log\rho\), and an \(L^1\) Herglotz wave. The new remainder has uniformly bounded angular \(L^1\) norm before superposition, since \(e^{-(l+1)t}\) uses the spherical Poisson kernel times \(e^{-t}\).

## Uniform estimates on the real transverse line

Choose the original or conjugate field so that \(\operatorname{Re}p\ge0\). Put \(Y=|y|\) when \(y\) is real. At the fixed outer endpoint \(t=t_0\), there are constants \(c_0,C_0>0\) such that
\[
 |\mathcal D_{t_0}(p,Y)|\ge c_0 e^{A_0\operatorname{Re}p} I_0(B_0Y)
                                 \sqrt{1+|p|+Y},
 \qquad
 |\mathcal D_t(p,Y)|\le C_0e^{A_t\operatorname{Re}p} I_0(B_tY)
                                 \sqrt{1+|p|+Y}                             \tag{3}
\]
for every \(0<t\le t_0\). Here \(A_0,B_0\) denote the parameters of \(t_0\).

For the lower bound divide the bracket in (2) by \(I_0(BY)>0\). With \(r_h=I_0(b_{A-h}Y)/I_0(BY)\in[0,1]\), the real part of the integrand numerator is
\[
          1-e^{-h\operatorname{Re}p}r_h\cos(h\operatorname{Im}p)\ge0 .
\]
The constant term gives a positive lower bound. For large \(|\operatorname{Im}p|\) integrate over \(h|\operatorname{Im}p|\in[\pi/2,\pi]\), giving a constant times \(\sqrt{|\operatorname{Im}p|}\). For large \(\operatorname{Re}p\), integrate over \(h\operatorname{Re}p\in[1,2]\). For large \(Y\) take \(hY\in[L,2L]\) with \(L\) large and fixed. The positive real asymptotic \(I_0(u)\sim e^u/\sqrt{2\pi u}\), with \(b_{A-h}\to B>0\) and \(B-b_{A-h}\ge h\), gives \(r_h\le1/2\) throughout that interval. This proves the three required square-root bounds without an oscillatory lower estimate.

For the upper bound and \(h\le a/2\), one has \(b'_s=s/b_s\le C/t\) on \([A-h,A]\), uniformly for \(0<t\le t_0\). The angular integral for \(I_0\) gives \(0\le I'_0(u)\le I_0(u)\) for \(u\ge0\). Hence
\[
       |1-e^{-hp}r_h|\le \min(2, h(|p|+CY/t)).
\]
Its integral against \(h^{-3/2}\) is bounded by \(C\sqrt{|p|+Y/t}\). The remaining part and the constant term are \(O(a^{-1/2})\). Since \(C_t=O(t)\) and \(a\asymp t^2\) on the fixed parameter range, (3) follows. For \(t<t_0\), the ratio \(I_0(B_tY)/I_0(B_0Y)\) is at most one and tends to zero as \(Y\to\infty\). Dominated convergence now makes the correction superposition in (1) small compared with the leading field, uniformly in all complex \(x\) after the sign choice. The Herglotz remainder is bounded by its density norm times \(e^{\kappa\operatorname{Re}p}\). Thus for all sufficiently large real \(|y|\) the two fields have no common zero at **any** complex \(x\).

## Compact complex transverse parameters

For every compact set of complex \(y\) one has, uniformly in \(0<t\le t_0\) and \(\operatorname{Re}p\ge0\),
\[
  \mathcal D_t(p,y)=e^{A_t p}
       \left[C_t\sqrt\pi\sqrt p\,I_0(B_t y)+O(1)\right].                  \tag{4}
\]
The square root uses its determination on the right half-plane. The functions \(s\mapsto I_0(b_s y)\) have bounded derivatives on the full compact \(s\)-interval. Replacing \(I_0(b_{A-h}y)\) by \(I_0(By)\) in (2) therefore costs \(O(C_t\sqrt a)\) inside the exponential. The remaining scalar kernel satisfies
\[
 a^{-1/2}+\tfrac12\int_0^a(1-e^{-hp})h^{-3/2}dh
 =\sqrt\pi\sqrt p+\tfrac12\int_a^\infty e^{-hp}h^{-3/2}dh .
\]
The last integral costs \(O(a^{-1/2})\), including on the imaginary axis by absolute convergence. Multiplication by \(C_t\) bounds this uniformly.

Let \(Y_* = \mathbb C\setminus\{y:I_0(B_0 y)=0\}\), a connected punctured plane containing the real line. On any compact subset of \(Y_*\), the first term in (4) for \(t_0\) dominates the corrections when \(|x|\to\infty\), again after choosing the growing sign. If \(\operatorname{Re}p\to\infty\), normalize by \(\sqrt{|p|}e^{A_0\operatorname{Re}p}\) and use dominated convergence since \(A_t<A_0\) at every smaller \(t\). For bounded \(\operatorname{Re}p\) and \(|\operatorname{Im}p|\to\infty\), the leading integral in (4), divided by \(\sqrt p\), goes to zero by Riemann–Lebesgue after the change of variables \(s=A_t\). Its derivative is positive on the open interval. The weighted densities form a compact subset of \(L^1(ds)\) as bounded \(\operatorname{Re}p\) and compact \(y\) vary, which gives uniform decay. The remainder in (4) and the Herglotz field are bounded in this case. These alternatives cover every sequence attempting to escape over the compact set.

Consequently the projection in \(y\) of \(\{U=U^\#=0\}\subset\mathbb C\times Y_*\) is proper and has analytic image by the proper mapping theorem. This image misses large real \(y\), so it is discrete. Over each remaining \(y\) its fiber is a compact analytic subset of the complex line and hence finite. The real meridian zeros are locally finite. Axial rotations take such a zero to a circle, or to a single point on the axis; locally their union contains no two-dimensional real wall. The complex proof only needs (1) and does not impose a reality condition on its correction densities.

The same conclusion holds in a central constant-\(\kappa\) core surrounded by any bounded real radial potential supported in a larger ball. The core supplies the same regular-wave normalization at zero. The Volterra formula accepts the entire bounded radial profile out to the free matching radius, and the bounded physical volume inverse and the two factorial factors hold on its full support. The statement then applies to the regular interior determination in the central homogeneous region. In its closed core there are only finitely many real zero orbits by compactness and meridional local finiteness.

This coating corollary includes \(\kappa=k\). Indeed \(\rho=1\) now leaves a single original plane wave and an \(L^1\) Herglotz correction, by the same Laplace formula and Poisson kernels. For \(|\operatorname{Im}x|\to\infty\), the growing plane wave dominates the correction uniformly in real \(y\): after normalization the directional integrand is bounded in absolute value by its \(L^1\) density times \(e^{-k|\operatorname{Im}x|(1-\omega_1)}\) in the growing determination, with a harmless bounded factor for compact complex \(y\). For bounded \(\operatorname{Im}x\) and real \(|(\operatorname{Re}x,y)|\to\infty\), the Herglotz correction goes uniformly to zero by spherical Fourier decay; approximate its density by smooth densities and apply stationary phase, uniformly over the compact weights from \(\operatorname{Im}x\). The same holds when \(y\) stays in a complex compact set and \(|\operatorname{Re}x|\to\infty\). The projection argument thus applies directly on all of \(\mathbb C\) in the transverse variable. [Traveling-atom argument](traveling-atom-range.md)
