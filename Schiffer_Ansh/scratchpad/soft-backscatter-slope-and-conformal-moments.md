# Angular backscatter slope bounds the shape of every buried soft rival

Fix \(k>0\), one traveling plane wave \(e^{ikd\cdot x}\) and its full complex far field \(F(\omega)=F(\omega,d)\) in dimension \(n\ge2\). A nonzero receiver derivative of the *magnitude* of backscatter gives an explicit lower bound on the angular logarithmic slope of any star-shaped generator of this datum. The center of that generator may be unknown. For a strictly nested soft pair the bound uses only the known outer wall and its physical field. There is no shape symmetry requirement for either wall.

Let \(a=a_{n,k}\ne0\) be the far coefficient of the outgoing fundamental solution with pole at zero, in the normalization \(w=r^{-(n-1)/2}e^{ikr}(F+o(1))\). Put \(F_b=F(-d)\) and define
\[
 g=\max_{\eta\perp d,\ |\eta|=1}\operatorname{dist}_{\mathbb C}
       \big(\partial_\eta F(-d),\,i\mathbb R F_b\big).
\]
For \(F_b\ne0\), \(g=|\nabla_S |F|(-d)|\). For \(F_b=0\) the definition uses the full complex receiver derivative, even when \(|F|\) is nondifferentiable. All receiver directions and derivatives concern the prescribed single column.

## 1. Cancel the unknown center and the hidden wall pressure

For a soft candidate \(K\), set \(q=\partial_{\nu_K}U\) with the normal out of its solid. Translation of the obstacle differentiates the phase \(e^{ikt(d-\omega)\cdot v}F(\omega,d)\). Rotation by \(e^{tJ}\), \(J^\mathsf T=-J\), differentiates \(F(e^{-tJ}\omega,e^{-tJ}d)\). The standard Dirichlet shape derivative is \(-a\int h q_d q_{-\omega}\) for outward speed \(h\), by Green's formula for the outgoing derivative with boundary trace \(-hq_d\). Reciprocity identifies the two simultaneous angular derivatives at \(\omega=-d\). Thus
\[
 \int_{\partial K}\nu_K q^2=-2ikF_b d/a,\qquad
 \int_{\partial K} (Jx\cdot\nu_K)q^2=2\partial_{J(-d)}F(-d)/a .
\]
For any unit tangent \(\eta\) at \(-d\), take the norm-one skew rotation on its two-plane for which \(J(-d)=\eta\), zero on the orthogonal complement. The complex torque centered at any \(b\) is \(2[\partial_\eta F(-d)+ik(b\cdot\eta)F_b]/a\). Varying \(b\) can only move this value parallel to \(iF_b/a\). Therefore some centered torque has modulus at least \(2g/|a|\) at *every* possible center.

Suppose now that \(K\) has a strictly star-shaped radial graph \(b+r(\theta)\theta\), and write \(L=\|\nabla_S\log r\|_\infty\). Its outward normal is parallel to \(\theta-\nabla_S\log r\), giving the pointwise inequality
\[
 |J(x-b)\cdot\nu_K|\le L\,(x-b)\cdot\nu_K .
\]
On a known strictly larger soft wall \(\partial D\) define \(Q_D(b)=\int_{\partial D}((x-b)\cdot\nu_D)|q_D|^2\). Dilation of the scalar stress, or integration of it on the physical shell, gives
\[
 Q_D(b)=\int_{\partial K}((x-b)\cdot\nu_K)|q|^2+
              2k^2\int_{D\setminus\bar K}|U|^2 .
\]
The last term is strictly positive. Hence for \(g>0\) any strictly nested matching radial core satisfies
\[
   \boxed{\quad
   L>\frac{2g}{|a|\,\sup_{b\in\bar D}Q_D(b)} .
   \quad}
\]
If the denominator's supremum is nonpositive there is no such core. It is the supremum of an explicitly known affine function on \(\bar D\). Optimizing the center-dependent derivative \(\max_{|\eta|=1}|\partial_\eta F+ik(b\cdot\eta)F_b|\) against \(Q_D(b)\) can strengthen the displayed bound.

A wholly data-defined version does not require a proposed outer obstacle. Choose any data-certified enclosing ball \(B\) with a measured free collar where the outgoing continuation determines \(U,\nabla U\). In the same formula use the center supremum on \(\bar B\) and
\[
 Q_B(b)=\int_{\partial B}\nu\cdot\left[
  2\Re\big(((x-b)\cdot\nabla\bar U)\nabla U\big)
 +(x-b)(k^2|U|^2-|\nabla U|^2)+(n-2)\Re(\bar U\nabla U)\right].
\]
Its divergence is \(2k^2|U|^2\). The flux on a zero wall is exactly the radial pressure, so this \(Q_B\) is a strict upper bound on the unknown radial pressure of *every* compatible star-shaped generator. One can subtract \(2k^2\int |U|^2\) over any known open free subset of \(B\) as long as a positive-volume free portion remains unaccounted for when a strict wall bound is required. The enclosing ball can be obtained from the measured spherical wave tail. [Enclosure and dilation flux](soft-far-field-volume-certificate.md)

The matrix form retains all real phases. On the outer Dirichlet wall set \(v=(\Re q_D,\Im q_D)^\mathsf T\), and form \(R_D(b)=\int ((x-b)\cdot\nu_D)vv^\mathsf T\) and \(T_{D,J}(b)=\int (J(x-b)\cdot\nu_D)vv^\mathsf T\). At a star-shaped nested coincidence \(R_D(b)\succ0\) and
\[
 \|R_D(b)^{-1/2}T_{D,J}(b)R_D(b)^{-1/2}\|_{\rm op}<L
\]
for every \(\|J\|_{\rm op}\le1\) if \(L>0\). Rotation stress gives exactly the same torque matrix on both walls, and the difference of the radial matrices is \(2k^2\) times the positive-definite interior Gram matrix of the two traveling phases. For a round center the torque matrices must vanish. The scalar receiver-gradient test bypasses the search over \(b\) for a nonzero condition.

**Outcome.** Backscatter phase changes under translation, but the component detected by the angular derivative of its magnitude cannot be canceled by moving a candidate's center. This gives wavelength- and datum-dependent exclusions of entire \(C^1\) radial classes of strictly buried shapes without computing any shell eigenfunction. It does not establish a lower bound on Hausdorff distance from a sphere, since small-amplitude radial oscillations can still have large slope.

**Convex Hausdorff consequence.** Write \(c_0>0\) for the displayed measured lower bound. For a convex generator with \(B_\rho(b)\subset K\subset B_R(b)\), every supporting plane gives \((x-b)\cdot\nu_K\ge\rho\) and \(|x-b|\le R\). Thus \(L\le\sqrt{(R/\rho)^2-1}\) and \(R/\rho>\sqrt{1+c_0^2}\). Equivalently for every ball \(B_s(b)\),
\[
 \frac{d_H(\bar K,\bar B_s(b))}{s}>
 \frac{\sqrt{1+c_0^2}-1}{\sqrt{1+c_0^2}+1}.
\]
Indeed a relative Hausdorff error \(\delta<1\) between the convex solids implies the concentric sandwich of radii \(s(1-\delta),s(1+\delta)\) by the support-function description of convex bodies. This bounds \(C^0\) shape distance without assuming positive curvature.

## 2. The receiver derivative is nonzero for actual nonsymmetric analytic data

In the plane start with the unit disk and incident direction of polar angle \(\phi\). Perturb the unit radius by \(t\cos2\theta+t^2(\cos3\theta+\sin3\theta)\). The profiles are strictly convex and analytic for all sufficiently small \(|t|\). For small nonzero \(t\) the area covariance has two distinct principal axes near the coordinate axes by the first-order degree-two term. The centered cubic moments on both axes have nonzero leading terms of order \(t^2\), from \(\int\cos^3\theta\cos3\theta\) and \(\int\sin^3\theta\sin3\theta\), respectively. The centroid shift is \(O(t^3)\) by Fourier orthogonality, and the centered cubic tensor vanishes for the even first-order profile. Thus a Euclidean symmetry would have to fix both ordered principal axes and the sign of each, so it is the identity.

For \(\phi=0\) the disk conormal has Fourier coefficients \(q_{-m}=q_m=-2i\,i^m/[\pi H_m^{(1)}(k)]\). Set \(\ell=\log(2/k)-\gamma\). As \(k\downarrow0\),
\[
 q_0=(1+o(1))/\ell,\qquad q_1=ik(1+o(1)),\qquad
 q_2=-\tfrac12k^2(1+o(1)).
\]
For \(m\ge1\) the bound \(|q_m|\le Ck^m/(m-1)!\) holds uniformly for small \(k\). Indeed \(-Y_1(k)\gtrsim k^{-1}\), \(-Y_2(k)\ge -Y_1(k)/k\), and induction in the three-term Bessel recurrence gives \(-Y_{m+1}\ge(m/k)(-Y_m)\). The disk formulas and the small-argument expansions follow from the [Bessel Wronskian](https://dlmf.nist.gov/10.5.E3) and [integer-order Bessel series](https://dlmf.nist.gov/10.8).

The square conormal has second Fourier coefficient \(\sum_m q_mq_{2-m}=q_1^2+2q_0q_2+O(k^4)=-k^2(1+o(1))\). The normalized disk backscatter \(f_0=F_0(-d,d)/a\) is \(-\int e^{ikd\cdot x}q\,ds=-2\pi(1+o(1))/\ell\). By the real normal-shape derivative the coefficient of \(t\) in \(F_t(-d,d)/a\) is \(-2\pi\cos(2\phi)\sum_m q_mq_{2-m}\). In particular the coefficient in \(|F_t(-d,d)/a|^2\) is
\[
      -8\pi^2 k^2\ell^{-1}(1+o(1))\,\cos(2\phi).
\]
Fix any sufficiently small positive \(k\) and \(\phi=\pi/4\). Smooth dependence in shape and direction gives a nonzero derivative of the monostatic intensity in \(\phi\) at all sufficiently small nonzero \(t\). Reciprocity makes this derivative twice the receiver derivative of the same intensity, with the incident direction held fixed. Thus \(g>0\) on the observed single column. Dilation gives such profiles at any prescribed positive physical wave number.

The [standalone disk check](soft_backscatter_slope_check.py) calculates this shape derivative at \(\phi=0\) by Fourier convolution and by separate angular quadrature. For \(k=0.05,0.01,0.001\) it gives \(-0.0658126332,-0.00182299949,-0.0000122301419\), respectively, for intensity normalized by \(|a|^2\). Calculations through orders 10 and 16 agree in displayed accuracy. The small-\(k\) argument proves the physical nonvanishing without reliance on floating point.

**Outcome.** The measurable numerator is compatible with actual connected analytic soft walls having no Euclidean symmetry. The calculation uses a shape derivative only to construct examples. Evaluating the exclusion on an observed pair needs one fixed frequency and one fixed incident direction.

## 3. Why finite planar conformal stress moments do not give general sign exclusion

There is a tempting way to eliminate the unobserved inner pressure even when it has no star center. For a planar shell \(C=D\setminus\bar K\) with analytic walls, choose a holomorphic vector field \(X\) smooth through the inner wall, tangent there. For \(u,v\) any two real phases the conformal Rellich identity reduces to
\[
  \int_{\partial D}(X\cdot\nu_D)q_u q_v
       =2k^2\int_C (\Re X')uv .
\]
The planar trace-free stress cancels its angular part exactly. There are many such fields using the exterior conformal chart \(z=f(w)\) of \(K\). For example \(X(f(w))=iw f'(w)(w^m+w^{-m})\) is tangent on \(|w|=1\).

Every nonzero weight \(h=\Re X'\) must change sign in every inner collar. To see this, parametrize the inner wall by arclength, with unit complex tangent \(\tau\), inward-left curvature convention \(\tau'=i\kappa\tau\), and write \(X=t\tau\), \(t\) real. Then \(X'=t'+i\kappa t\) on the wall. If \(h\) has one sign in an inner collar, \(t'\) has that sign on the closed curve, forcing \(t\) constant. For \(t=0\) the identity theorem gives \(X=0\). Otherwise \(h=0\) everywhere on the wall, and Cauchy–Riemann gives \(\partial_\nu h=\pm t\kappa'\) there. One-sidedness of \(h\) again forces \(\kappa'\) to have a fixed sign, hence \(\kappa\) is constant. Both Cauchy traces of \(h\) now vanish on the wall, so \(h\equiv0\). Holomorphic fields with \(h\equiv0\) are rotations plus translations. Tangency to the whole compact wall for a nonzero such field requires a circle.

More strongly fix any finite set of linearly independent weights \(h_j=\Re X_j'\) of this type. For **arbitrary** specified real symmetric \(2\times2\) matrices \(M_j\), there are two smooth real functions with vector \(V=(v_1,v_2)^\mathsf T\) compactly supported in an arbitrarily thin shell collar satisfying \(\int h_j VV^\mathsf T=M_j\) for every \(j\). Indeed the image \(x\mapsto(h_1(x),\dots,h_N(x))\) has zero in the ordinary interior of its convex hull in that collar. Otherwise a separating nonzero linear functional supplies a one-signed weight, contradicting the previous paragraph and independence. Finitely many points suffice with the origin in the interior of their convex hull. Take three sets of nearby distinct points and disjoint smooth bumps around all of them. The averages against the normalized *squares* of each set of bumps still have zero in the interior of their convex hull. Their positive cone is the entire \(\mathbb R^N\). Use three independent real rank-one symmetric matrices, from \(e_1,e_2,e_1+e_2\). Decompose \((M_j)_j\) in that basis, realize each coefficient vector by a positive bump-square combination, and take \(V\) to be the sum of the bumps times the square roots of these coefficients and the respective real vector. Disjoint support verifies the moments with a rank-one matrix density. One can prescribe arbitrary smooth Dirichlet conormals on a separate outer collar first and represent the remaining moment differences in the inner collar.

**Outcome.** Without an independent bulk normalization or a differential constraint, positivity of the two-phase intensity leaves all finite conformal pressure moments compatible, including the rank-one constraint at each point. These smooth matching fields provide an obstruction to that proof strategy. They are not Helmholtz fields or colliding scattering obstacles.
