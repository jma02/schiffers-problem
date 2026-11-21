# Coaxial arrays of prolate soft spheroids against arbitrary rivals

Fix \(n\ge3\), \(k>0\), and a prescribed plane wave whose direction is not parallel to the line \(L\). Let the true obstacle be any finite union of pairwise disjoint coaxial solid prolate hyperspheroids with positive gaps, allowing balls as components. Every center lies on \(L\), and each nonspherical component has one longer semiaxis along \(L\) and all its \(n-1\) transverse semiaxes equal. Different components may have different focal lengths, axis ratios, and radii. Its single complex far-field column identifies it among all bounded admissible \(C^2\) sound-soft rivals with connected exterior. All geometric parameters and the number of components can be unknown to the inverse problem.

The [sphere-array proof](soft-spheres-in-affine-subspaces.md) reduces the task to continuation of the azimuthal characters to off-axis compact sets, with an exponential times inverse factorial bound. Ordinary spheroidal meridional degree is not factorially small in a multiple-scattering field. Instead retain the **transverse rotation degree** common to every component.

## Experiment 1. A prolate reflection that costs at most exponential in transverse degree

Near one prolate component centered at axial coordinate \(z_i\), write

\[
    z=z_i+f_i\cosh t\cos\theta,\qquad
    x_\perp=f_i\sinh t\sin\theta\,\Omega,
    \quad 0<t<\infty,\quad 0<\theta<\pi,\quad\Omega\in S^{n-2}.
\]

Its zero wall is \(t=t_i>0\). These coordinates are unique off the rotation axis; the focal segment is the collapsed \(t=0\) set. Put \(c_i=kf_i\). The Euclidean metric is \(f_i^2(\sinh^2t+\sin^2\theta)(dt^2+d\theta^2)+f_i^2\sinh^2t\sin^2\theta\,d\Omega^2\). The Laplacian coefficient of \(\Delta_\Omega\) in the multiplied equation is \(\operatorname{csch}^2t+\csc^2\theta\). Project the total field onto a spherical harmonic of degree \(\ell\) in \(\Omega\), with \(-\Delta_\Omega\) eigenvalue \(\Lambda=\ell(\ell+n-3)\). For \(n=3\) use the two circle characters \(m=\pm\ell\), including the constant at \(\ell=0\). Write \(a=(n-2)/2\) and multiply the amplitude by \((\sinh t)^a\). Its equation and zero boundary are exactly

\[
 v_{tt}+L_{\theta,\ell}v+q_\ell(t)v=0,\qquad v(t_i,\theta)=0,
\]
\[
 \begin{aligned}
 L_{\theta,\ell}&=\partial_\theta^2+(n-2)\cot\theta\,\partial_\theta
                    +c_i^2\sin^2\theta-\Lambda\csc^2\theta,\\
 q_\ell(t)&=c_i^2\sinh^2t-a^2-
                [\Lambda+a(a-1)]\operatorname{csch}^2t .
 \end{aligned}
\]

On \(0\le T<t_i\) the reflection is

\[
 v(t_i-T,\theta)=-v(t_i+T,\theta)
                     -\int_0^T K_\ell(T,s)v(t_i+s,\theta)\,ds .
\]

The [spherical transmutation proof](two-circles-reflection.md) applies with \(q(t_i+s),q(t_i-T)\) in place of its two potentials: the kernel solves
\[
   K_{TT}-K_{ss}=[q_\ell(t_i+s)-q_\ell(t_i-T)]K,\qquad
   K(T,0)=0,\qquad K(T,T)=g(T)=\tfrac12\int_0^T
         [q_\ell(t_i+s)-q_\ell(t_i-s)]\,ds.
\]
It commutes with \(L_{\theta,\ell}\). The joined solution has matching value and first normal derivative at the seam, hence solves Helmholtz and is real analytic there. This is local in \(\theta\) wherever the full outgoing reflected coordinate segment exists in the prior domain.

For a compact interval \(0\le T\le T_*<t_i\), the potential differences have sup norm \(M_\ell\le C_{T_*}(1+\ell)^2\). Write \(\alpha=(T+s)/2,\ \beta=(T-s)/2\). The characteristic integral equation has free term \(g(\alpha)-g(\beta)\) and integral over \(\beta\le u\le\alpha,\ 0\le v\le\beta\) of the potential difference times \(K(u,v)\). Iteration shrinks **both** coordinate variables. Enlarge each successive integration rectangle to \([0,\alpha]\times[0,\beta]\) with the successive upper endpoints inherited from its parent. The \(j\)-th integral is bounded by \(\|g(\cdot)-g(\cdot)\|_\infty(M_\ell\alpha\beta)^j/(j!)^2\). Its sum is at most \(C(1+\ell)^2\exp(2\sqrt{M_\ell\alpha\beta})\), hence \(C_{T_*}^{\,\ell+1}\). The compact radial gauge ratio stays bounded. A one-factorial iteration would have given \(e^{C\ell^2}\) and lost the incident factorial. Balls use the log-radius kernel of the sphere argument, independent of degree.

For nonspherical prolate components the exponential upper cost is even of the right order for this particular kernel. At high \(\ell\), \(q_\ell\) is increasing on every positive radial interval. Both the Goursat coefficient and the free term are nonnegative throughout the triangle. Fix \(0<v_0<\bar\beta<u_0<\bar\alpha\), \(\bar\alpha+\bar\beta<T_*\). On \([u_0,\bar\alpha]\times[v_0,\bar\beta]\) the difference \(q_\ell(t_i+u-v)-q_\ell(t_i-u-v)\) and the free term \(g(u)-g(v)\) are each bounded below by \(c\ell^2\) for sufficiently large \(\ell\), since \(u_0>\bar\beta>0\). Restricting all ordered integration rectangles to this smaller rectangle gives \(K(\bar\alpha,\bar\beta)\ge c\ell^2\sum_{j\ge0}[c\ell^2(\bar\alpha-u_0)(\bar\beta-v_0)]^j/(j!)^2\). Taking a single term with \(j\) a sufficiently small positive multiple of \(\ell\) gives an \(e^{c'\ell}\) lower bound. Thus an order-independent norm for this reflection kernel would be false; the factorial incident estimate absorbs the necessary loss.

**What worked.** The degree-dependent term has the correct quadratic size for the double Picard iteration. No estimate for a high, nonconserved spheroidal meridian eigenmode is needed. **Limit.** Constants grow as \(T_*\uparrow t_i\). The continuation statement uses compact sets away from the axis.

## Experiment 2. Iterate the confocal characteristic rays and control their shadows

The initial omitted sets \(E_i^0\) are the closed true components. Given the prior compact sets, for each prolate component retain its focal segment and all points \(X_i(s,\theta,\Omega)\) with

\[
   0\le s\le 2t_i-u,\qquad t_i\le u\le2t_i,\qquad
   X_i(u,\theta,\Omega)\in\bigcup_{j\ne i}E_j^p .
\]

Call the resulting compact set \(E_i^{p+1}\). This is a closed image of a compact parameter set after adding the focal segment and allowing polar angles. For a ball use the analogous retained central segments from inversion, or the original sphere convex hull. The updates are monotone under inclusion, lie in their original components, and after the first step are strictly inside the true walls by the positive gaps. Each omitted prolate set is downward closed along its own confocal coordinate rays, beginning at \(t=0\).

Off the axis, an inner point \(X_i(t,\theta,\Omega)\) outside \(E_i^{p+1}\), \(t<t_i\), has its entire required exterior segment \(t_i\le s\le2t_i-t\) disjoint from the old omitted sets of all other components. This remains true in an angular and radial neighborhood by compactness. Applying Experiment 1 gives an actual local continuation. It agrees with the old field in the intersection: move outward along the same ray from that point to the zero wall; the former inner domain persists along this path by the downward-closure property, and the new reflection is defined along the path as well. Start with the matched wall collar. Distinct component interiors are disjoint, so these glue to a single-valued solution at each enlarged stage. Excluding the whole axis throughout avoids coordinate poles; a confocal ray with \(0<\theta<\pi,\ t>0\) stays off the axis.

Set \(\rho(x)=\mathrm{dist}(x,L)\). Because every other original component has positive distance from the \(i\)-th wall, its exterior prolate coordinate \(u\) obeys \(u\ge t_i+\gamma_i\) there for some \(\gamma_i>0\), including the endpoints on the axis by continuity of the confocal radius. At each retained point arising from a source \(x\) the transverse distance ratio obeys

\[
       \frac{\rho(X_i(s,\theta,\Omega))}{\rho(x)}
       \le \frac{\sinh(2t_i-u)}{\sinh u}
       \le \frac{\sinh(t_i-\gamma_i)}{\sinh(t_i+\gamma_i)}<1
\]

whenever any source \(u\le2t_i\) exists; axial sources have zero transverse distances on both sides. If \(\gamma_i>t_i\), there are no such sources. A ball has a uniform strictly subunit ratio by Kelvin inversion. All focal segments and ball centers have transverse distance zero, and taking a convex hull in the ball update preserves an upper bound on distance to a line. Thus a single \(\kappa<1\) suffices across the finite array to give \(\sup_{\cup E_i^{p+1}}\rho\le\kappa\sup_{\cup E_i^p}\rho\). Every compact subset of \(\mathbb R^n\setminus L\) enters a free domain after finitely many steps.

For a given compact off-axis subpatch the union of the coordinate segments used at each of its finitely many stages is compact, off-axis, and avoids the previous omitted sets, with wall endpoints covered by the existing collar or the original smooth projected boundary estimate. A finite subcover and induction propagate any bound \(C^{\ell+1}/\ell!\) through the stages, since each kernel costs at most \(C_*^{\ell+1}\) on those compact ranges.

**What worked.** The relevant distances are transverse to the common axis. The axial coordinate itself need not follow a Kelvin line and the focal lengths of different components need not match. **Limit.** An oblate body's focal disk extends a positive distance off the axis. The same shrinking-tube argument does not remove it.

## Experiment 3. Recover the full azimuthal estimates and apply the one-wave comparison

The entire array is invariant under the same \(O(n-1)\) acting on \(x_\perp\), since its components are coaxial. Its physical exterior solution operator commutes with projection onto each transverse spherical degree. On fixed real compact sets and in fixed boundary Sobolev norms the incoming degree-\(\ell\) projection is at most \(C^{\ell+1}/\ell!\). One way to see this is to expand \(e^{ikd_\perp\cdot x_\perp}\) in powers of \(x_\perp\); all terms below degree \(\ell\) have zero projection. The degree projection is a rotation average with at most polynomial-in-\(\ell\) operator norm on fixed rotation-invariant compact \(C^p\) norms, by the addition formula and polynomial spherical multiplicity; differentiating a fixed number of Taylor terms costs only polynomial degree factors. The axial incident exponential is rotation invariant. Exterior estimates for the fixed smooth array therefore give the same bound for the total degree-\(\ell\) field on exterior compacts and in the smooth true-wall collar from the exterior side. Reflection acts identically on the whole finite-dimensional transverse angular degree, so the bound persists on every off-axis compact by Experiment 2. Summing in \(\ell\) gives a continued full Helmholtz field. Interior Helmholtz estimates on compact Cartesian neighborhoods control the derivatives and local complex extensions of each term without new \(\ell\)-loss.

Choose a transverse two-plane \(P\) containing \(d_\perp\) and use its rotations fixing \(A=P^\perp\) (translated to contain \(L\)). The \(m\)-th azimuthal projection of transverse degree \(\ell\) is zero for \(\ell<|m|\), since homogeneous degree-\(\ell\) polynomials restrict to trigonometric polynomials of degree at most \(\ell\) under this circle subgroup. On a compact full rotation orbit off \(A\), the projected block otherwise costs at most its sup norm. Thus the summed azimuthal character satisfies \(C^{|m|+1}/|m|!\) there, including local complex radial continuations for the horizontal slices. Indeed the real bounds hold on an orbit of larger real neighborhoods and the continued projected field solves the same fixed Cartesian Helmholtz equation, so interior Green representation on a real sphere extends it to a smaller complex neighborhood with a fixed constant. The projected scattered Cauchy data on a far physical sphere enjoy the same factorial bound directly from the original exterior estimates.

Experiments 2–3 of the [sphere-array comparison](soft-spheres-in-affine-subspaces.md) now apply with their exact hypotheses. On each slice \(y+P\), \(y\in A\), \(\rho=|x-y|>0\), the analytically continued azimuthal Fourier series has linear exponential growth in \(w=e^{i\phi}\) and \(1/w\). The projected outgoing representation from a fixed large sphere gives the same sector estimate independent of \(\rho\), and the transverse incidence magnitude is positive. The horizontal holomorphic trace lemma makes any real simultaneous zero arc on the slice circular about \(y\). The connected exterior of an arbitrary equal-data rival stays connected after removing the codimension-two \(A\); there the continued true field equals its own field. The regular slice intersections force the rotation vector to be tangent to every rival wall, so its walls and exterior are rotation invariant. If there were a bounded discrepancy, its nontrivial \(m\)-th character, with zero Dirichlet trace, would satisfy \(k^2\int|U_m|^2=\int|\nabla U_m|^2\ge m^2R^{-2}\int|U_m|^2\), with \(R\) the maximum transverse radius of that discrepancy. Every \(m\) occurs in the prescribed nonaxial plane wave. Taking \(|m|>kR\) proves equality.

**What worked.** Transverse degrees are common to all components, while each meridian operator and its focal length may be different. The factorial estimate for the required two-plane characters follows by summing the tail of these common degrees. **Limit.** At axial incidence there is only transverse degree zero. The theorem gives all positive frequencies of nonaxial incidence and unrestricted sound-soft rivals.
