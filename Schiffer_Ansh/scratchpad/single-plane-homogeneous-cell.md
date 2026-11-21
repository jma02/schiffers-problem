# A single plane wave detects a bounded homogeneous penetrable cell

## Experiment 1. Rotation and translation in the cell

Let (D\subset\mathbb R^n) be a nonempty bounded connected smooth open set, (n\ge2). Suppose (k,p>0), (d\in S^{n-1}), and (U) satisfies

\[
 (\Delta+p^2)U=0\text{ in }D,\quad U=I,\quad \partial_\nu U=\partial_\nu I\text{ on }\partial D,
 \qquad I=e^{ikd\cdot x}.
\]

Then (p=k). For a bounded homogeneous transmission inclusion with connected background, zero far field of this one incident plane wave gives the two boundary equalities by Rellich, unique continuation and transmission. Here the transmission compares the ordinary normal derivatives, corresponding to a scalar potential in the Helmholtz equation with the same principal part on both sides.

The shortest proof, found independently by the spheroid audit, uses one translation and one rotation. For a unit (e\perp d), choose a constant real skew matrix (B) with (B^Td=e), put (X(x)=Bx), and let (L=\Delta+p^2). Define

\[
 v=\partial_e U,\qquad W=X\cdot\nabla U-ik(d\cdot X)U.
\]

The Cauchy matching gives (\nabla U=ikdI) on the boundary. Thus (v) and (W) both have zero boundary trace. The rotation and the translation commute with (L). The function (d\cdot X=e\cdot x) is linear, so

\[
 Lv=0,\qquad LW=-2ikv.
\]

Testing the second equation against (\bar v) and using the first and the two zero traces gives (\int_D |v|^2=0). Fix any one transverse (e). On each component of (D\cap (x+\mathbb R e)), (U-I) is constant and vanishes at the finite endpoints by its trace. Thus (U=I) in (D), forcing (p=k).

The argument requires only that the two test fields have the Dirichlet Sobolev regularity, e.g. (U\in H^2(D)) and (D) Lipschitz with the stated classical data. With this regularity the displayed operator equations and Green testing can be taken weakly, and zero extension of (U-I\in H^1_0(D)) proves the last step directly from (\partial_e(U-I)=0). The smooth statement above avoids trace qualifications.

**What worked.** The same incident field supplies two Dirichlet test functions. A rotation followed by subtraction of its action on the plane-wave phase has a source exactly parallel to an eigenfunction at the same real eigenvalue. Orthogonality forces that eigenfunction to vanish. The argument is exact at every contrast and frequency under the stated assumptions.

**What fails for direct application to the obstacle problem.** The common exterior field of two impenetrable obstacles generally contains a nonzero outgoing component. A shell between two soft or hard walls supplies only one boundary condition of the same type on each wall. Neither property gives the plane-wave Cauchy matching used to put both fields in (H^1_0(D)). For penetrable inclusions with inaccessible holes, physical Cauchy matching on hidden hole walls also needs its own justification. Piecewise constant internal layers introduce jumps in these differentiated equations.

## Experiment 2. Independent second-order boundary check

For smooth data put (V_j=(\partial_j-ikd_j)U). The fields solve (LV_j=0) and vanish on the boundary. Since (U-I) and its gradient vanish there, its Hessian has only a normal-normal component, equal to its Laplacian. Hence

\[
 q_j=\partial_\nu V_j=(k^2-p^2)I\nu_j.
\]

Suppose (p\ne k). For any infinitesimal Euclidean isometry (X), Green's identity for (\bar V_i,X\cdot\nabla V_j) gives

\[
 \int_{\partial D}(X\cdot\nu)\nu_i\nu_j=0 .
\]

Use (X=(d\cdot x)e-(e\cdot x)d) and constant (Y=e\cdot\nabla). The fields (X\cdot\nabla(YV_j)) also solve the homogeneous equation. Green's identity for each of them tested against (\bar V_j) gives

\[
 0=\sum_j\operatorname{Im}\int_{\partial D}\bar q_j\,\nabla^2V_j(X,e).
\]

On the boundary the tangential-tangential Hessian and normal-normal Hessian of a Dirichlet solution are real curvature multiples of (q_j), by differentiating its trace and using (\Delta V_j=0) there. The mixed Hessian equals the tangential derivative of (q_j). Since

\[
 \sum_j\operatorname{Im}(\bar q_j\nabla_\Gamma q_j)
 =k(k^2-p^2)^2\,[d-(d\cdot\nu)\nu],
\]

the last Green identity divided by the positive constant reads

\[
 0=\int_{\partial D}\big[(X\cdot\nu)(d\cdot e)+(e\cdot\nu)(d\cdot X)
       -2(d\cdot\nu)(e\cdot\nu)(X\cdot\nu)\big].
\]

The first term vanishes by perpendicularity. The cubic integral vanishes by the preceding isometry identity. The remaining integral is (-\int_{\partial D}(x\cdot e)(e\cdot\nu)=-|D|), a contradiction.

**What worked.** Summation in the Cartesian directions removes the unknown distribution of boundary normals. The first-order proof above obtains the same conclusion under weaker smoothness.

**What failed.** The normal traces on a general shell have unknown phase and modulus. Their products do not simplify to the real normal tensor used in this check.

## Experiment 3. What happens when a slab is cut to finite width

For a flat homogeneous infinite slab of thickness (L) and normal incidence, the interior normal factor forced by left Cauchy matching is (v(s)=\cos(ps)+(ik/p)\sin(ps)). If (p\ne k), right Cauchy matching holds exactly when (pL=m\pi\), (kL=n\pi\), with (m,n) of the same parity. This follows by adding and subtracting (v'(L)/(ik)) and (v(L)). Such examples lack a bounded transverse section.

More generally let the local interior wavenumber squared be (k^2+Q(s)), where (s=x\cdot a), (a) real unit, and (Q) bounded and real. Let a bounded connected smooth cell have an open planar boundary patch (s=s_0) exposed to the homogeneous background. After Cauchy matching on this patch, unique continuation forces the separated interior form (U=e^{ik d_T\cdot y}v(s)), where (d_T=d-(d\cdot a)a) and (v) is the scalar ODE solution with incident Cauchy data at (s_0). Indeed, extend the difference from this separated candidate by zero locally through the patch and use unique continuation for the bounded potential, then continue along the connected cell. If all outer traces are (I), each nonempty bounded cross section at each interior (s) has a transverse boundary point. Evaluating the trace there yields (v(s)=e^{ik(d\cdot a)s}) for every such (s). Substitution gives (Q=0) almost everywhere in the projected interval. This permits arbitrarily many layers with jumps.

**What worked.** A bounded lateral wall imposes the incident phase on the entire longitudinal interval, and a single flat end suffices to select the separated branch.

**What failed.** Arbitrary spatially varying coefficients need not preserve the separated branch. In the absence of a planar patch there is no initial selection of this branch in the layered argument.

## Experiment 4. Smooth nonradial transparent scalar media

In two dimensions fix (k>0), and choose (f(r)=r+\varepsilon b(r)) with a nonzero real smooth bump (b) supported strictly inside (0<r_0<r<R). For small (\varepsilon), (f'>0). Define (\sigma>0) by

\[
 (\log\sigma)'=\frac{f/r-f'-rf''}{rf'},\qquad \sigma=1\quad(r\ge R).
\]

Then (\sigma) is constant near zero and (A=\sqrt\sigma) is smooth on the whole plane. The phase (\phi=f(r)\cos\theta) equals (x_1) near zero and outside (R). The defining ODE gives (\nabla\cdot(A^2\nabla\phi)=0). Set

\[
 Q=k^2\left[(f')^2\cos^2\theta+(f/r)^2\sin^2\theta-1\right]-\Delta A/A.
\]

The real compactly supported (Q) makes (A e^{ik\phi}) an exact solution of ((\Delta+k^2+Q)U=0), equal to (e^{ikx_1}) throughout the exterior. It is genuinely nonradial for every sufficiently small nonzero (\varepsilon), since (b'-b/r) cannot vanish identically for a nonzero bump. Moreover (k^2+Q>0) everywhere for small (\varepsilon). The contrast (Q) changes sign: its first variation (2k^2\partial_{x_1}(b(r)\cos\theta)-\Delta(\partial_\varepsilon A|_0)) is a divergence with zero planar integral, and its second angular harmonic is (k^2(b'-b/r)), nonzero somewhere. It therefore takes both signs at fixed locations, which persist for all sufficiently small nonzero (\varepsilon).

**What worked.** A positive real scalar refractive index with spatially varying, sign-changing contrast can have identically zero scattered field for a single plane wave even in a bounded annulus and even without radial symmetry.

**What failed for positive contrast.** The sign change is forced for this small bump family. Positivity of (k^2+Q) permits both signs of the contrast (Q). This family does not provide a sign-definite or piecewise constant invisible cell.
