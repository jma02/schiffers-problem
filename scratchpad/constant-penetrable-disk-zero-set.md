# A traveling wave has no interior nodal wall in a homogeneous repulsive disk

Let \(a,k>0\), \(V>0\), and consider the whole-plane scattering solution
\[
 (-\Delta+V{\bf1}_{B_a})U=k^2U,\qquad U=e^{ikx}+U^s ,
\]
where \(x\) is along the incident direction, \(y\) is transverse, and \(U^s\) is outgoing. At \(0<V<k^2\) the **entire Helmholtz continuation of the interior field** has only isolated real zeros in the \((x,y)\)-plane. The exterior field has only isolated zeros on and outside the wall, using its exterior analytic continuation. The nonzero set of the physical field in the whole plane is connected, for every \(V>0\), including \(V\ge k^2\). The disk is a penetrable reference medium in this statement. A consequence for the original impenetrable obstacles is proved separately. [Transfer to sound-soft obstacles](bulk-potentials-and-one-wave-uniqueness.md)

## Representation of the interior wave for \(0<V<k^2\)

Put \(\kappa=\sqrt{k^2-V}\), \(\rho=k/\kappa>1\), \(u_0=\log\rho\). In polar coordinates write the interior partial waves as \(i^{|m|} A_{|m|}J_{|m|}(\kappa r)e^{im\theta}\) for \(m\in\mathbb Z\). This is the usual plane-wave convention since \(i^{-m}J_{-m}=i^mJ_m\) for positive integer \(m\). Define
\[
       A(t)=\kappa\cosh t,\qquad B(t)=\kappa\sinh t,\qquad
       E_t(x,y)=2e^{iA(t)x}\cosh(B(t)y).
\]
There exist a complex \(g\in L^1(0,u_0)\) and a complex \(L^1\) angular density \(h\) such that the entire interior field equals
\[
       E_{u_0}(x,y)+\int_0^{u_0} E_t(x,y)g(t)\,dt
        +\int_{S^1} e^{i\kappa(x\omega_1+y\omega_2)}h(\omega)\,d\omega . \tag{1}
\]
There is a nonzero atom at the two end directions of the evanescent waves. The other evanescent terms have strictly smaller longitudinal frequency and transverse growth.

Here are details establishing the measure representation, including the high-order error estimate. For integer \(m\ge1\), normalize the radial regular solution for \(q^2(r)=k^2-V{\bf1}_{r<a}\) to \(P_m(r)\sim r^m\) at zero. Continue it by matching value and radial derivative at \(a\). Write \(P_m=r^m h_m\) and use superscript \(0\) for the free \(q^2=k^2\) solution. Integrating \((r^{2m+1}h'_m)'=-r^{2m+1}q^2h_m\) twice gives
\[
 h_m(r)=1-\int_0^r s q^2(s)h_m(s)
               \frac{1-(s/r)^{2m}}{2m}\,ds .
\]
For each fixed \(b>a\), this is a Volterra equation with values in the unitized convolution algebra of measures \(c\delta_0+g(t)\,dt\) with norm \(|c|+\int_0^\infty e^{-m_0t}|g(t)|dt\). Replace the last factor by the density \(\tfrac12{\bf1}_{0<t<2\log(r/s)}\), whose Laplace transform at \(m\) is exactly that factor. Its weighted norm is at most \(1/(2m_0)\). On \(0\le r\le b\), the resulting integral operator has sup-norm at most \(b^2\|q^2\|_\infty/(4m_0)\). Choose \(m_0\) sufficiently large that the solution is uniformly within \(1/2\) of \(\delta_0\). Neumann iteration in the algebra gives the solution and division at \(b\) by its converging geometric inverse. There is therefore an exponentially weighted integrable \(G\) satisfying
\[
              \frac{h_m^0(b)}{h_m(b)}
                  =1+\int_0^\infty G(t)e^{-mt}\,dt,\qquad m\ge m_0 .
\]
In particular \(h_m(b)\to1\) at fixed \(b\).

For the exterior total, let \(\beta_m\) be the outgoing coefficient relative to the regular incident \(J_m(kr)\). There are constants independent of \(b\) such that \(|\beta_m|\le C D^m/(m!)^2\). In fact the incident angular channel on \(B_a\) has \(L^2\) norm at most \(C D_1^m/m!\) by the Bessel power series. The outgoing volume integral inverse for the fixed real bounded potential is bounded on \(L^2(B_a)\) by compactness and scattering uniqueness. Rotation invariance preserves the angular channel. The radial Green formula for that channel makes \(\beta_m\) a constant multiple of the integral of its total against \(V J_m(ks)\,s\,ds\), supplying the second factorial. Equivalently this follows from separation and the regular/outgoing radial Wronskian.

Matching at the exterior radius \(b\) gives
\[
    A_m/\rho^m=
       \frac{h_m^0(b)}{h_m(b)}
        \left(1+\beta_m\,\frac{H_m^{(1)}(kb)}{J_m(kb)}\right)
\]
for all large \(m\). Indeed the origin normalizations of the two regular Bessel waves are \((\kappa/2)^m/m!\) and \((k/2)^m/m!\). At fixed \(kb>0\) the large-order asymptotics give \(|H_m^{(1)}(kb)/J_m(kb)|\le C_b(m!)^2(4/(kb)^2)^m\) for all large \(m\). Choose \(b\) so large that \(4D\rho/(kb)^2<1\), and only then choose \(m_0\) in the Volterra construction. Thus replacing \(A_m\) by \(\rho^m h_m^0(b)/h_m(b)\) costs an exponentially decaying sequence. [Fixed-argument large-order Bessel estimates](https://dlmf.nist.gov/10.19)

Choose \(T>u_0\). The tail \(t>T\) of \(\rho^m\int G(t)e^{-mt}dt\) costs \(O((\rho e^{-T})^m)\) by the weighted integrability. On the remaining compact interval set \(R=\rho e^{-t}\). For \(R>1\) the multipliers on signed angular index \(m\) satisfy
\[
                          R^{|m|}=R^m+R^{-m}-R^{-|m|}.
\]
The first two are exactly incident waves at the two complex angles \(\pm i\log R\), with sum \(E_{\log R}\). The multiplier \(R^{-|m|}\) is produced by the ordinary circular Poisson density of radius \(1/R<1\), whose \(L^1\) norm with normalized angular measure is one. For \(0<R<1\), \(R^{|m|}\) itself is such a Poisson multiplier. The integrated term has no atom at \(R=1\), so all these density contributions are in \(L^1\), even when \(R\) approaches one. The unweighted endpoint \(\rho^{|m|}\) gives \(E_{u_0}\) and its own Poisson correction. Finite low modes and the exponential errors are Fourier coefficients of an \(L^1\) density. This proves (1) by angular expansion in the disk and then entire continuation. Compactness of the integration parameter sets ensures the integrals are entire in the two independent Cartesian variables.

## Proper projection of the joint zeros

Put \(A=A(u_0)\), \(B=B(u_0)>0\) and \(U^\#(x,y)=\overline{U(\bar x,\bar y)}\) for the entire interior solution. For \(y\) real and \(x\) complex choose \(U\) or \(U^\#\) so its endpoint exponential grows like \(e^{A|\Im x|}\). Its endpoint modulus is \(2e^{A|\Im x|}\cosh(By)\). Each \(t<u_0\) has \(\cosh(B(t)y)/\cosh(By)\to0\) as \(|y|\to\infty\), with ratio at most one; \(A(t)\le A\). The angular density is bounded in modulus after integration by \(\|h\|_1 e^{\kappa|\Im x|}\). Dominated convergence shows that **for all sufficiently large real \(|y|\), no complex \(x\) gives a joint zero**.

Let \(Y=\mathbb C\setminus\{y:\cosh(By)=0\}\). On compact subsets of \(Y\), the two endpoint multipliers are bounded away from zero. As \(|\Im x|\to\infty\), the growing choice again dominates uniformly: the ratios of the evanescent integrands have \(e^{-(A-A(t))|\Im x|}\), and the angular term has the strict gap \(A-\kappa>0\). For bounded \(\Im x\), the two integral corrections tend uniformly to zero as \(|\Re x|\to\infty\). To see this, push \(g(t)\,dt\) to the \(A(t)\)-coordinate. This yields an \(L^1\) density by strict positivity of \(A'(t)\) on the open interval and change of variables. The projection of \(h\,d\omega\) to \(\omega_1\) is also absolutely continuous by the two ordinary angular charts up to null endpoints. The additional factors depending on \(y,\Im x\) vary in a compact family in \(L^1\) by dominated convergence, so the Riemann–Lebesgue estimate is uniform. The endpoint stays bounded below on this strip.

Consequently the joint complex zero set over \(Y\) projects properly onto its image in \(Y\) and has finite fibers. For clarity, each fiber is an analytic subset of the \(x\)-line confined to a compact set. A positive-dimensional irreducible component cannot have constant \(y\), and its proper image would be both closed and open in connected \(Y\), by the open mapping theorem on its normalization. Large real \(y\) have empty fibers, a contradiction. Thus the joint zeros are discrete over \(Y\), which contains all real \(y\). This proves the real interior assertion.

## Exterior and high barriers

For any bounded radial nonnegative potential supported in \(B_a\), the exterior outgoing angular coefficients obey the squared-factorial bound above. On the logarithmic radial cover this gives the entire-in-angle growth and the far-strip radiation estimates used in the angular-fiber proof for the soft ball. That argument applies to the exterior native formula, regardless of how its coefficients were produced. It gives only isolated joint zeros in the radial and angle-cosine coordinates, apart from possible whole zero spheres. A physical zero sphere at radius \(r_0\ge a\) is impossible: angular components of arbitrarily high degree are nontrivial regular solutions in \(B_{r_0}\) with zero outer trace if the total vanishes there, while their angular Dirichlet energy alone exceeds \(k^2\) times their squared norm. This also excludes the interface radius. In the plane the two-to-one angular projection therefore gives only isolated zeros up to the interface. [Angular-fiber proof, including the far-strip estimates](../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

At \(0<V<k^2\) the interior field is analytic across the circle on its own determination. The physical field is continuous across the circle, so the discrete zeros from the two sides cannot separate the plane. At \(V\ge k^2\) the exterior nonzero set is still connected and reaches infinity. A bounded connected component of \(\{U\ne0\}\) must lie inside \(B_a\), by continuity at the interface. Restricting a nonzero real quadrature to this component gives a Dirichlet eigenfunction with energy \(\int(|\nabla v|^2+V|v|^2)=k^2\int |v|^2\), by truncation at positive and negative levels. This is impossible for \(V\ge k^2\). The case \(V=0\) is the incident plane wave itself.
