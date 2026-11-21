# A single plane wave detects a bounded homogeneous penetrable cell

## Experiment 1. Rotation and translation in the cell

Let \(D\subset\mathbb R^n\) be a nonempty bounded connected smooth open set, \(n\ge2\). Suppose \(k,p>0\), \(d\in S^{n-1}\), and \(U\) satisfies

\[
 (\Delta+p^2)U=0\text{ in }D,\quad U=I,\quad \partial_\nu U=\partial_\nu I\text{ on }\partial D,
 \qquad I=e^{ikd\cdot x}.
\]

Then \(p=k\). For a bounded homogeneous transmission inclusion with connected background, zero far field of this one incident plane wave gives the two boundary equalities by Rellich, unique continuation and transmission. Here the transmission compares the ordinary normal derivatives, corresponding to a scalar potential in the Helmholtz equation with the same principal part on both sides.

The shortest proof, found independently by the spheroid audit, uses one translation and one rotation. For a unit \(e\perp d\), choose a constant real skew matrix \(B\) with \(B^Td=e\), put \(X(x)=Bx\), and let \(L=\Delta+p^2\). Define

\[
 v=\partial_e U,\qquad W=X\cdot\nabla U-ik(d\cdot X)U.
\]

The Cauchy matching gives \(\nabla U=ikdI\) on the boundary. Thus \(v\) and \(W\) both have zero boundary trace. The rotation and the translation commute with \(L\). The function \(d\cdot X=e\cdot x\) is linear, so

\[
 Lv=0,\qquad LW=-2ikv.
\]

Testing the second equation against \(\bar v\) and using the first and the two zero traces gives \(\int_D |v|^2=0\). Fix any one transverse \(e\). On each component of \(D\cap (x+\mathbb R e)\), \(U-I\) is constant and vanishes at the finite endpoints by its trace. Thus \(U=I\) in \(D\), forcing \(p=k\).

The argument requires only that the two test fields have the Dirichlet Sobolev regularity, e.g. \(U\in H^2(D)\) and \(D\) Lipschitz with the stated classical data. With this regularity the displayed operator equations and Green testing can be taken weakly, and zero extension of \(U-I\in H^1_0(D)\) proves the last step directly from \(\partial_e(U-I)=0\). The smooth statement above avoids trace qualifications.

**What worked.** The same incident field supplies two Dirichlet test functions. A rotation followed by subtraction of its action on the plane-wave phase has a source exactly parallel to an eigenfunction at the same real eigenvalue. Orthogonality forces that eigenfunction to vanish. The argument is exact at every contrast and frequency under the stated assumptions.

**What fails for direct application to the obstacle problem.** The common exterior field of two impenetrable obstacles generally contains a nonzero outgoing component. A shell between two soft or hard walls supplies only one boundary condition of the same type on each wall. Neither property gives the plane-wave Cauchy matching used to put both fields in \(H^1_0(D)\). For penetrable inclusions with inaccessible holes, physical Cauchy matching on hidden hole walls also needs its own justification. Piecewise constant internal layers introduce jumps in these differentiated equations.

## Experiment 2. Independent second-order boundary check

For smooth data put \(V_j=(\partial_j-ikd_j)U\). The fields solve \(LV_j=0\) and vanish on the boundary. Since \(U-I\) and its gradient vanish there, its Hessian has only a normal-normal component, equal to its Laplacian. Hence

\[
 q_j=\partial_\nu V_j=(k^2-p^2)I\nu_j.
\]

Suppose \(p\ne k\). For any infinitesimal Euclidean isometry \(X\), Green's identity for \(\bar V_i,X\cdot\nabla V_j\) gives

\[
 \int_{\partial D}(X\cdot\nu)\nu_i\nu_j=0 .
\]

Use \(X=(d\cdot x)e-(e\cdot x)d\) and constant \(Y=e\cdot\nabla\). The fields \(X\cdot\nabla(YV_j)\) also solve the homogeneous equation. Green's identity for each of them tested against \(\bar V_j\) gives

\[
 0=\sum_j\operatorname{Im}\int_{\partial D}\bar q_j\,\nabla^2V_j(X,e).
\]

On the boundary the tangential-tangential Hessian and normal-normal Hessian of a Dirichlet solution are real curvature multiples of \(q_j\), by differentiating its trace and using \(\Delta V_j=0\) there. The mixed Hessian equals the tangential derivative of \(q_j\). Since

\[
 \sum_j\operatorname{Im}(\bar q_j\nabla_\Gamma q_j)
 =k(k^2-p^2)^2\,[d-(d\cdot\nu)\nu],
\]

the last Green identity divided by the positive constant reads

\[
 0=\int_{\partial D}\big[(X\cdot\nu)(d\cdot e)+(e\cdot\nu)(d\cdot X)
       -2(d\cdot\nu)(e\cdot\nu)(X\cdot\nu)\big].
\]

The first term vanishes by perpendicularity. The cubic integral vanishes by the preceding isometry identity. The remaining integral is \(-\int_{\partial D}(x\cdot e)(e\cdot\nu)=-|D|\), a contradiction.

**What worked.** Summation in the Cartesian directions removes the unknown distribution of boundary normals. The first-order proof above obtains the same conclusion under weaker smoothness.

**What failed.** The normal traces on a general shell have unknown phase and modulus. Their products do not simplify to the real normal tensor used in this check.

## Experiment 3. What happens when a slab is cut to finite width

For a flat homogeneous infinite slab of thickness \(L\) and normal incidence, the interior normal factor forced by left Cauchy matching is \(v(s)=\cos(ps)+(ik/p)\sin(ps)\). If \(p\ne k\), right Cauchy matching holds exactly when \(pL=m\pi\), \(kL=n\pi\), with \(m,n\) of the same parity. This follows by adding and subtracting \(v'(L)/(ik)\) and \(v(L)\). Such examples lack a bounded transverse section.

More generally let the local interior wavenumber squared be \(k^2+Q(s)\), where \(s=x\cdot a\), \(a\) real unit, and \(Q\) bounded and real. Let a bounded connected smooth cell have an open planar boundary patch \(s=s_0\) exposed to the homogeneous background. After Cauchy matching on this patch, unique continuation forces the separated interior form \(U=e^{ik d_T\cdot y}v(s)\), where \(d_T=d-(d\cdot a)a\) and \(v\) is the scalar ODE solution with incident Cauchy data at \(s_0\). Indeed, extend the difference from this separated candidate by zero locally through the patch and use unique continuation for the bounded potential, then continue along the connected cell. If all outer traces are \(I\), each nonempty bounded cross section at each interior \(s\) has a transverse boundary point. Evaluating the trace there yields \(v(s)=e^{ik(d\cdot a)s}\) for every such \(s\). Substitution gives \(Q=0\) almost everywhere in the projected interval. This permits arbitrarily many layers with jumps.

**What worked.** A bounded lateral wall imposes the incident phase on the entire longitudinal interval, and a single flat end suffices to select the separated branch.

**What failed.** Arbitrary spatially varying coefficients need not preserve the separated branch. In the absence of a planar patch there is no initial selection of this branch in the layered argument.

## Experiment 4. Smooth nonradial transparent scalar media

In two dimensions fix \(k>0\), and choose \(f(r)=r+\varepsilon b(r)\) with a nonzero real smooth bump \(b\) supported strictly inside \(0<r_0<r<R\). For small \(\varepsilon\), \(f'>0\). Define \(\sigma>0\) by

\[
 (\log\sigma)'=\frac{f/r-f'-rf''}{rf'},\qquad \sigma=1\quad(r\ge R).
\]

Then \(\sigma\) is constant near zero and \(A=\sqrt\sigma\) is smooth on the whole plane. The phase \(\phi=f(r)\cos\theta\) equals \(x_1\) near zero and outside \(R\). The defining ODE gives \(\nabla\cdot(A^2\nabla\phi)=0\). Set

\[
 Q=k^2\left[(f')^2\cos^2\theta+(f/r)^2\sin^2\theta-1\right]-\Delta A/A.
\]

The real compactly supported \(Q\) makes \(A e^{ik\phi}\) an exact solution of \((\Delta+k^2+Q)U=0\), equal to \(e^{ikx_1}\) throughout the exterior. It is genuinely nonradial for every sufficiently small nonzero \(\varepsilon\), since \(b'-b/r\) cannot vanish identically for a nonzero bump. Moreover \(k^2+Q>0\) everywhere for small \(\varepsilon\). The contrast \(Q\) changes sign: its first variation \(2k^2\partial_{x_1}(b(r)\cos\theta)-\Delta(\partial_\varepsilon A|_0)\) is a divergence with zero planar integral, and its second angular harmonic is \(k^2(b'-b/r)\), nonzero somewhere. It therefore takes both signs at fixed locations, which persist for all sufficiently small nonzero \(\varepsilon\).

**What worked.** A positive real scalar refractive index with spatially varying, sign-changing contrast can have identically zero scattered field for a single plane wave even in a bounded annulus and even without radial symmetry.

**What failed for positive contrast.** The sign change is forced for this small bump family. Positivity of \(k^2+Q\) permits both signs of the contrast \(Q\). This family does not provide a sign-definite or piecewise constant invisible cell.

## Experiment 5. Two positive material constants and a Lipschitz boundary

Let \(D\) be a bounded Lipschitz domain with connected exterior. Inside let the medium have constants \(a,q>0\), with pressure and the conormal flux \(a\partial_\nu U\) continuous across the interface. Write \(p=k\sqrt{q/a}\). If the far field vanishes for a plane wave, integration against \(e^{-ip\omega\cdot x}\) and Green's formula give

\[
 \big[k^2(1/a-p^2/k^2)-(1/a-1)kp\,d\cdot\omega\big]\,
 \int_D e^{i(kd-p\omega)\cdot x}\,dx=0
 \qquad(\omega\in S^{n-1}).
\]

Indeed the boundary Green identity for the two interior waves uses \(U=I\) and \(\partial_\nu U=\partial_\nu I/a\); the two resulting boundary integrals are evaluated by integration by parts on the smooth plane waves. The coefficient is affine in \(d\cdot\omega\) and nonidentically zero unless \(a=q=1\). Continuity then forces the integral to vanish on the entire sphere. When \(p=k\), taking \(\omega=d\) gives \(|D|=0\), even if the original prefactor vanishes in that direction.

When \(p\ne k\), solve in all space with the outgoing fundamental solution

\[
 (\Delta+p^2)z=-(p^2-k^2)\mathbf1_D I.
\]

The outgoing far field of \(z\) is a nonzero multiple of the sphere integral, hence vanishes identically. Rellich and connectedness of the exterior give \(z=0\) in the exterior. Local elliptic regularity gives \(z\in H^2_{\rm loc}\), so \(z\) and its first derivatives have zero interior trace. The auxiliary \(U_*=I+z\) solves \((\Delta+p^2)U_*=0\) in \(D\) with *ordinary* Cauchy matching. Experiment 1 rules this out. In particular, for every such \(D\) and every \(b\in\mathbb R^n\setminus\{0\}\), the Fourier transform of its indicator cannot vanish on an entire real sphere of positive radius centered at \(b\).

**What worked.** The Fourier condition discards the material prefactor and restores ordinary Cauchy matching for an auxiliary field even with a density jump. Its proof works for every dimension \(n\ge2\). The Lipschitz trace theorem supplies all the Sobolev regularity needed for Experiment 1.

**What is inherited.** Hovsepyan and Vogelius give this Fourier condition in Lemma 2.1 and equations (2.7)–(2.8). Their planar Theorem 3.1 covers all wave numbers when \(p\le k\); Theorems 3.3 and 3.7 and Corollaries 3.11 and 3.12 give parameter and geometry criteria when \(p>k\). Section 3.3 also describes the infinite-slab counterexample in Experiment 3. The new deduction in this note is the commutator contradiction for general \(p>k\) under the hypotheses above. [Scattering of plane waves](https://sites.math.rutgers.edu/~vogelius/papers/57pp.pdf)

## Experiment 6. A limit of fine mixtures defeats a uniform Fourier margin

Fix \(p>k>0\), unit \(d\), and \(c=p^2-k^2\). Define the real fourth-order operator

\[
 P=(\Delta+c)^2+4k^2\partial_{dd}.
\]

Its Fourier symbol factors as \((p^2-|\xi+kd|^2)(p^2-|\xi-kd|^2)\). For integer \(m\ge6\) set \(g_R(x)=(1-|x|^2/R^2)_+^m\) and \(f_R=Pg_R\). For sufficiently large fixed \(R\), \(f_R>0\) in \(B_R\). To check this write \(t=1-|x|^2/R^2\) and \(s=1-t\). With \((m)_j=m(m-1)\cdots(m-j+1)\),

\[
 R^4\Delta^2g_R=
 16(m)_4s^2t^{m-4}-16(n+2)(m)_3s t^{m-3}
 +4n(n+2)(m)_2t^{m-2},
\]

\[
 R^2(2c\Delta g_R+4k^2\partial_{dd}g_R)
 \ge 8c(m)_2s\,t^{m-2}-(4cn+8k^2)m\,t^{m-1}.
\]

Both right sides are positive for \(0<t<\delta\) with some fixed \(\delta>0\). For \(t\ge\delta\), \(c^2g_R\ge c^2\delta^m\) dominates the uniformly \(O(R^{-2})\) derivative terms. The decay at the boundary ensures there are no surface distributions from the four derivatives. Thus \(f_R\) is nonnegative and nonzero, and its Fourier transform vanishes on both translated spheres. Positive normalization makes \(0\le f_R\le1/4\). Convolution with a nonnegative compactly supported mollifier would also preserve these conclusions.

In the plane, approximate \(f_R\,dx\) weakly by indicators of smooth simply connected cells inside one fixed ball. On each square of a mesh take a centered disk of area equal to the integral of \(f_R\) over that square. The disks lie strictly inside their squares because of the bound \(f_R\le1/4\). To connect them, include the centers of all squares in a rectangular grid covering the support. Join these centers by a grid-edge spanning tree. Each segment avoids third disks and each disk intersects only its incident segments. A sufficiently thin regular neighborhood of this tree and its attached disks is a simply connected Lipschitz domain, smoothable with arbitrarily small additional symmetric difference and still simply connected. The connecting neighborhoods and smoothing can have total added area tending to zero. Hence the indicators converge weakly to \(f_R\,dx\). Their Fourier transforms converge uniformly on the fixed frequency sphere by equicontinuity from their common bounded support.

**What worked.** At fixed \(p>k\) and sufficiently large fixed enclosure, the supremum of the translated-sphere Fourier modulus can tend to zero through simply connected smooth cells of uniformly positive area, although no individual cell has exact vanishing. The proof also gives the exact prescribed area \(\int f_R\) after rescaling each cell by a factor tending to one and slightly enlarging the common enclosure.

**What fails.** The approximating boundaries have no controlled reach or Sobolev norm. This example tests the shifted Fourier necessary condition. It does not estimate the far fields of the original penetrable inclusions.

## Experiment 7. Invariance in a two-dimensional plane

Take orthogonal coordinates \((s,t,y)\in\mathbb R\times\mathbb R\times\mathbb R^{n-2}\). Suppose the interior operator is \(L=\Delta+k^2+Q(y)\), with real bounded potential independent of \(s,t\), and an entire incident wave has form \(I=e^{i\kappa s}H(y)\), with \(\kappa\ne0\). Both \(X=t\partial_s-s\partial_t\) and \(\partial_t\) commute with \(L\) distributionally. Under ordinary Cauchy matching the fields \(v=\partial_t U\), \(W=XU-i\kappa tU\) are in \(H^1_0(D)\) by the same trace argument as above. Then \(Lv=0\), \(LW=-2i\kappa v\), and the preceding proof gives \(U=I\). Therefore \(QI=0\) in \(D\), which forces \(Q=0\) almost everywhere for a nonzero analytic incident field.

For a medium stratified along one fixed axis in three dimensions, a plane-wave incidence with nonzero projection onto the orthogonal two-plane satisfies the hypotheses. This allows arbitrarily many layers and arbitrary bounded real stratification, with a bounded Lipschitz cell of arbitrary shape and connected exterior. In the constant-contrast case and in \(n\ge3\), any linear combination of two non-antipodal plane waves also has the requisite form: take the \(s\)-axis along their bisector, and the \(t\)-axis perpendicular to both. For opposite directions in \(n\ge2\) with unequal coefficient moduli, real coefficients imply that the complex span of \(I,\bar I\) is also non-scattering; this span contains a single plane wave, impossible by Experiment 1. The unequal-amplitude argument also works for real flux contrast using Experiment 5.

**What worked.** The crucial symmetry is coexistence of a translational invariance and a nonzero phase gradient along a transverse straight direction. This permits exact heterogeneous cells in arbitrary geometry, and several non-plane incident fields.

**What fails.** A standing wave with equal counterpropagating amplitudes has linearly dependent \(I,\bar I\). For a normally incident wave on a layered medium the conserved tangential phase gradient is zero.

## Experiment 8. An exposed junction of scalar contrasts

Suppose a bounded cell with connected exterior has a \(C^1\) outer wall near zero. Two constant scalar contrasts \(Q_+\ne Q_-\) meet across an interior \(C^1\) interface which terminates transversely on that wall. In a neighborhood suppose these are the only two interior materials, with background contrast zero outside. A non-scattering incident Helmholtz field must vanish at the junction. The same proof permits bounded coefficients with the indicated distinct one-sided limits at zero.

Indeed, the scattered field \(z=U-I\) is zero in the exterior, globally \(C^{1,\alpha}\) locally for \(0<\alpha<1\) by bounded right-hand side elliptic regularity, and \(\Delta z=-k^2z-QU\) is bounded near zero. We first obtain \(\sup_{B_r}|z|\le C r^2\) there. If this failed, take record-high dyadic radii for \(M(r)/r^2\) as \(r\downarrow0\), where \(M(r)=\sup_{B_r}|z|\). For those radii \(M(2r)/M(r)\le4\) and \(M(r)/r^2\to\infty\). The normalized functions \(z(rx)/M(r)\) would have uniformly bounded supremum on \(B_2\) and vanishing Laplacian in \(L^\infty(B_2)\) in the limit. Interior estimates give a harmonic limit on \(B_{3/2}\), of supremum one on \(\overline B_1\), which vanishes on the open exterior half-ball. This contradicts uniqueness for harmonic functions.

We may now take a \(C^1_{\rm loc}\) subsequential limit \(Z\) of \(z(rx)/r^2\). The limit is zero on the exterior halfspace, and its Laplacian on either of the two interior sectors equals \(-I(0)Q_\pm\). This follows by dominated convergence for the scaled coefficient times the uniformly converging total field. Let \(\nu\) be the outer wall normal at zero. On each interior sector, the solution

\[
 Z(x)=-\tfrac12 I(0)Q_\pm\,(\nu\cdot x)^2
\]

is forced by its zero Cauchy data on the adjacent exterior hyperplane face. Subtract this polynomial, extend harmonically across an open flat face by zero, and continue throughout the connected sector. Continuity across the separating interface gives \(I(0)(Q_+-Q_-)=0\), because \(\nu\cdot x\) is nonzero on some interior interface ray. A plane wave never vanishes.

**What worked.** The two quadratic profiles are directly measured by the blow-up of the scattered field, and their incompatibility is independent of the wavelength, shape away from the junction, and layer thickness. It handles normal incidence and smooth curved outer boundaries.

**What fails.** At a tangential interface one sector can disappear under this scaling. For two crossing outer boundaries of competing cells, a difference of two halfspace quadratics realizes the corresponding local forcing and vanishes on the common exterior wedge. The local contradiction needs the two distinct contrasts on a single smooth outer face.

## Experiment 9. Tangentially exposed interfaces on an analytic wall

Let the common outer wall \(\Gamma\) and incident field be real analytic near an exposed interior junction. Suppose two constant interior materials have distinct values \(p_+^2,p_-^2\), and each adjacent material component touches an exterior open patch accumulating at the junction. Suppose the two components meet along a material interface at interior points arbitrarily close to the junction. For either material the analytic Cauchy problem on \(\Gamma\) with data \(I,\partial_\nu I\) has a local analytic solution \(U_\pm\) across \(\Gamma\). By Cauchy uniqueness and interior continuation it agrees with the physical solution in the relevant local connected component. Its difference \(U_+-U_-\) has zero Dirichlet and first derivative traces along the entire local analytic wall. Its second normal derivative at the junction is \((p_-^2-p_+^2)I(0)\). If \(I(0)\ne0\), analytic normal coordinates therefore give

\[
 U_+-U_-=\rho_\Gamma^2 A,\qquad A(0)\ne0,
\]

where \(\rho_\Gamma\) is a defining function for the wall. Continuity of the physical solution across the *interior* interface contradicts this factorization. No angle condition is needed.

Consequently a nonconstant finite piecewise constant layering \(Q(x\cdot a)\) restricted to a bounded cell with connected analytic outer wall and connected exterior is detected by every plane wave, at every incidence. For any layer level within the projection of the cell, the height on the outer wall attains values on both sides. Its zero level has empty relative interior by analyticity and boundedness of the connected wall. Connectedness gives a common closure point of the two strict-sign subsets. At a transverse point Experiment 8 applies. At a tangency write the local wall as a graph over the layer plane, with interior \(x_n<f(x')\) and layer plane \(x_n=0\). The function \(f\) takes both signs arbitrarily near zero. The lower material component is locally connected beneath the graph of \(\min(f,0)\) and touches outer patches \(f<0\). For any nearby point with \(f>0\), the region \(0<x_n<f(x')\) touches its own outer patch and the internal plane below. These give the two continuations whose equality on \(x_n=0\), \(f>0\), contradicts the factorization. If a nominal layer level separates equal contrasts one may simply omit it.

**What worked.** Analytic Cauchy matching forces the actual outer hypersurface to be the complete local zero set of the difference of the two continued Cauchy solutions. An interior interface can approach to arbitrarily high order and still contradict this.

**What fails.** A material interface buried entirely inside the cell supplies no second continuation from the known exterior traces.

## Experiment 10. A genuinely affine contrast on an arbitrary smooth cell

Let \(Q=q_0+cs\) inside \(D\), with \(c\ne0\), \(s\) a Cartesian coordinate, \(t\) another orthogonal coordinate, and exterior contrast zero. Define \(\alpha=k d\cdot e_s\), \(\beta=k d\cdot e_t\). For Cauchy-matching fields put

\[
 v=U_t-i\beta U,\quad
 W=tU_s-sU_t-i(\alpha t-\beta s)U,\quad L=\Delta+k^2+Q.
\]

Then \(v,W\) have zero trace, \(Lv=0\), and \(LW=-ctU-2i\alpha U_t+2i\beta U_s\). Taking the imaginary part of \(\int_D\bar v LW=0\) yields

\[
 2\alpha\operatorname{Re}\int_D\bar vU_t
 -2\beta\operatorname{Re}\int_D\bar vU_s
 =-c\operatorname{Im}\int_D t\bar vU .
\]

In the normal-incidence case \(\beta=0\), the right side is \(c\int tJ_t=0\), where \(J=\operatorname{Im}(\bar U\nabla U)\). Indeed \(J-kd\) is divergence-free with zero boundary normal trace; test by \(t^2/2\). Thus \(v=0\).

For oblique incidence use also the stress tensor

\[
 T_{ij}=2\operatorname{Re}(U_i\bar U_j)
 -\delta_{ij}\big(|\nabla U|^2-(k^2+Q)|U|^2\big).
\]

Here \(\partial_jT_{ij}=Q_i|U|^2\) and \(T=2k^2d\otimes d+Q\,\mathrm{Id}\) at the boundary. The following three integrations are exact.

1. Integrate the divergence of the \(s\) row to obtain \(c\int_D(|U|^2-1)=0\).
2. Multiply by the rotation \(t e_s-s e_t\) and integrate. Its skew derivative contracts to zero with the symmetric tensor. Evaluating the same boundary integral using \(2k^2d\otimes d+Q\,\mathrm{Id}\) gives \(c\int_D t(|U|^2-1)=0\).
3. Multiply by the shear \(s e_t\) and integrate. The forcing \(s Q_t\) vanishes. Therefore \(\operatorname{Re}\int_D U_t\bar U_s=\alpha\beta|D|\).

The current also gives \(\int J_t=\beta |D|\), \(\int J_s=\alpha |D|\), and \(\int t J_t=\beta\int t\). Consequently \(\operatorname{Im}\int t\bar vU=0\), \(\operatorname{Re}\int\bar vU_s=0\), and \(\operatorname{Re}\int\bar vU_t=\int|v|^2\). If \(\alpha\ne0\), we obtain \(v=0\). The difference \(e^{-i\beta t}(U-I)\) is then independent of \(t\), and boundedness and zero boundary trace force it to vanish. This contradicts \(Q\not\equiv0\).

**What worked.** Every affine stratification on an arbitrary bounded smooth cell with connected exterior scatters in all incidence directions in dimension at least three. Experiment 7 covers directions tangential to the layers there. In the plane, this calculation covers every direction with nonzero normal component, including normal incidence.

**What fails.** At exactly tangential planar incidence, \(\alpha=0\) and no positive term is left in this identity.
