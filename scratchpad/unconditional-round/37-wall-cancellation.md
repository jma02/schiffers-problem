# Which rigid-motion fluxes retain the phase at one incident plane

Fix a nonempty bounded sound-soft solid with one-sided \(C^2\) walls and connected exterior, a wavenumber \(k>0\), and a real incident direction \(d\). Write \(F\) for the complex scattered far field. Its forward value is nonzero by the optical theorem, since a nonempty soft solid cannot be transparent to a plane. Translating the solid and applying an orthogonal map \(R\) fixing \(d\) gives the following far field, known from the original column,

\[
 (T_{a,R}F)(\omega)=e^{ik(d-\omega)\cdot a}F(R^{-1}\omega).
\]

This follows by transforming the physical total field. The calculations below include reflection about the incident axis in dimension two. In higher dimensions rotations about the axis act transitively on each latitude. Two scalar pairings of interest are

\[
 H(f,g)=\int\overline{f(\omega)}g(\omega)\,d\sigma,
 \qquad B(f,g)=\int f(\omega)g(-\omega)\,d\sigma .
\]

The first is the outgoing Hermitian flux up to normalization. The second pairs with the conjugate antipodal amplitude through \(H\). Consider all \(H(T_{a,R}F,T_{b,S}F)\), optionally together with all the corresponding \(B\)'s. These include every mixed derivative in continuous rigid-motion parameters at the original position. They determine more than the force and stress tensor. One can nevertheless realize equality of the whole family on different walls with different complex columns, even when both private chambers have a Dirichlet doublet at the measured frequency. A rotation moving the incident axis becomes available after one Cartesian differentiation cancels the incident wave. The resulting outgoing fluxes recover the missing phase and give a finite formula for every translation. [Wall momentum tensors](../../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md) · [Earlier force comparisons](07-momentum.md) · [Translation law for one plane](https://arxiv.org/abs/1610.05879)

## The undetermined phase depends only on scattering angle

Two physical columns \(F_1,F_2\) have equal \(H\)-pairings precisely when

\[
 F_2(\omega)=m(d\cdot\omega)F_1(\omega)
 \qquad (|m(t)|=1,\ -1\le t\le1).
 \tag{1}
\]

The multiplier has a meromorphic continuation to the whole complex \(t\)-plane. On adding all the \(B\)-pairings the additional condition is precisely \(m(t)m(-t)=1\). Equality of the separate complex forward amplitudes imposes \(m(1)=1\).

Indeed, vary \(b\) in \(H(F,T_{b,R}F)\). Fourier uniqueness for finite measures on the sphere gives equality of \(\overline{F_i(\omega)}F_i(R^{-1}\omega)\) pointwise, for each \(R\). Taking \(R=I\) first gives equality of moduli. On any latitude where the columns are nonzero somewhere, all their nonzero values therefore share one quotient of modulus one. Varying one translation in \(B(T_{a,I}F,F)\) gives equality of \(F_i(\omega)F_i(-\omega)\). That product is nonzero on a dense open set by real analyticity. Conversely (1) and the stated scalar conditions give equality directly in the integrals.

To see the meromorphic extension, fix a real unit \(e\perp d\) and define

\[
 L_i(t)=F_i(td+\sqrt{1-t^2}\,e)+F_i(td-\sqrt{1-t^2}\,e).
\]

The far field extends holomorphically to the complex quadric \(\zeta\cdot\zeta=1\). A compact-surface representation by the outgoing solution and its conormal on a reporting sphere gives exponential growth in \(|\operatorname{Im}\zeta|\) times a polynomial in \(|\zeta|\). The two summands are exchanged at a square-root branch point, so their sum extends to an entire function of exponential type in \(t\). Since \(L_1(1)=2F_1(d)\ne0\), \(m=L_2/L_1\) is meromorphic and agrees with the latitude quotient away from a discrete set. Analytic continuation gives \(m(z)\overline{m(\bar z)}=1\). Its real zeros and poles are therefore removable. Formula (1) now holds also at exceptional real latitudes. For every real unit \(e'\perp d\), continuation on its meridian gives the corresponding identity at both complex points \(td\pm\sqrt{1-t^2}\,e'\). In particular a pole at \(z\) requires \(F_1\) to vanish at *every* such point over \(z\).

If those simultaneous meridian zeros are absent for nonreal \(z\), then \(m\) is entire and zero-free by the reflection identity. Consequently \(L_1,L_2\) have the same zeros, including multiplicities. Hadamard factorization for entire functions of exponential type makes their quotient \(e^{At+C}\). Unimodularity on the real interval forces \(m(t)=e^{i(\alpha t+\beta)}\) for real \(\alpha,\beta\). Equality at the forward receiver leaves exactly the phase of an axial translation. With the \(B\)-pairings, \(m(t)=e^{i\pi j(1-t)}\) for an integer \(j\). One more complex value at any nonzero receiver with \(1-d\cdot\omega\) irrational fixes \(j=0\) when the values agree. Such receivers occur arbitrarily near the nonzero forward direction. [Hadamard factorization and reflected zeros in phase retrieval](https://arxiv.org/abs/2202.03733)

## A single native wall variation removes the complex-zero hypothesis

Let \(P\) be any relatively open patch of the first wall. Choose a closed ambient ball whose interior meets that wall and whose intersection with it is contained in \(P\). In the real Fréchet space of smooth ambient vector fields supported in this ball, a residual set of first-wall velocities has the following property. Write \(G_1\) for the far-field derivative on the first solid and \(G_2\) for the derivative of **any** real wall variation on the second. If the two pairs \((F_i,G_i)\) have the same joint rigid-motion Hermitian pairings, then their common multiplier in (1) is \(e^{i(\alpha t+\beta)}\). Thus even with complex latitude zeros of the baseline the preceding translation and receiver conclusions hold. The mixed pairings refer to the derivative of an auxiliary wall motion. They are additional data beyond the unperturbed one-column experiment.

In fact \(H(T_{a,I}F_i,G_i)\) for all \(a\) already gives equality of \(\overline{F_i}G_i\) pointwise by Fourier uniqueness. Hence \(G_2=mG_1\) and the meridian identities for \(G_i\) extend as before. All possible poles are among the nonreal zeros \(z_j\) of the fixed function \(L_1\). For each such zero pick one of the two complex receivers \(\zeta_j=z_jd\pm\sqrt{1-z_j^2}\,e\). For a velocity \(X\), the map \(X\mapsto G_1(\zeta_j)\) is continuous real-linear and nonzero. To prove the latter assertion, write \(q_p\) for the native exterior conormal with incident plane \(e^{ikp\cdot x}\). The Dirichlet shape derivative and Green representation give, with a nonzero fixed dimensional normalization,

\[
 G_1(\zeta)=c_{n,k}\int_{\partial D_1}
  (X\cdot\nu)q_d q_{-\zeta}\,dS .
\]

For real receivers this follows by testing the outgoing Dirichlet derivative with boundary trace \(-(X\cdot\nu)q_d\) against the reciprocal total. Both sides continue holomorphically on each complex meridian, since the outgoing solution depends continuously and linearly on its boundary datum. Neither conormal vanishes identically on any open patch. Boundary Cauchy uniqueness would make the total vanish in the exterior and force a nonzero entire plane to be outgoing, which is also impossible for a nonreal direction \(p\) by growth on a ray. The continuous conormals are thus simultaneously nonzero somewhere inside the ball. A localized real vector field detects their product there. The countably many kernels are proper closed real subspaces. Outside their union \(G_1(\zeta_j)\ne0\) for every \(j\), so \(m\) has no pole. This proves the assertion by the preceding factorization. [Dirichlet shape derivative](https://people.math.ethz.ch/~hiptmair/Seminars/SHAPECALC/Papers/KIR93.pdf)

## Physical sharpness, including resonant private chambers

Translate **any** solid by \(sd\) with \(ks=\pi j\). Its multiplier \(e^{i\pi j(1-t)}\) preserves every \(H\)- and \(B\)-pairing, the complex forward and backward samples, and all their rigid-motion derivatives. The same assertions hold jointly for an arbitrary family of wall deformations transported by the translation, since the multiplier is independent of the deformation. If \(j\) is even the native total fields and conormals agree pointwise in translated coordinates, as do all existing spatial and transported deformation derivatives. Yet for \(j\ne0\) the complex columns differ on an open set close to the forward direction. This obstruction applies to arbitrary source-synchronized wall profiles compared after registration.

At any prescribed \(k>0\) in dimension \(n\ge3\), take \(s=2\pi/k\). Two overlapping balls of equal radius \(a\) centered at \(0,sd\) can additionally have eigenvalue \(k^2\) with multiplicity at least \(n-1\) on **each** private chamber. Here is an elementary way to choose \(a\). Use coordinates \((x',z)\) with axis \(d\), and put \(C_a=B_a(sd)\setminus\overline{B_a(0)}\). For \(a>s/2\) the two spherical walls meet transversely and \(C_a\) is connected. Let \(\lambda_*(a)\) be its lowest Dirichlet eigenvalue among functions odd in \(x'_1\) and even in the other transverse coordinates. The Laplacian preserves this symmetry space. Permuting the transverse axes gives \(n-1\) mutually orthogonal eigenfunctions at that same eigenvalue.

For \(a\) just larger than \(s/2=\pi/k\), zero extension to the full ball bounds \(\lambda_*(a)\) below by the lowest odd eigenvalue of that ball. On the unit half-ball the first Dirichlet eigenvalue is strictly greater than \(\pi^2\), by one-dimensional Poincaré on the \(x'_1\)-sections of lengths strictly less than one almost everywhere and attainment of the eigenvalue. Scaling gives \(\lambda_*(a)>k^2\) near \(s/2\).

For large \(a\), in coordinates \((x',z-a)\), the north caps contain in \(C_a\) each fixed cylinder \(|x'|<L,\ \epsilon< z-a<s-\epsilon\). This follows directly from the two sphere equations. Choose \(\epsilon>0\) with \(\pi/(s-2\epsilon)<k\). A product of the interval ground state and \(x'_1\eta(|x'|/L)\), for a smooth radial cutoff supported in the transverse unit ball after scaling, has shifted Rayleigh quotient \(\pi^2/(s-2\epsilon)^2+O(L^{-2})-k^2<0\) for large fixed \(L\). Thus \(\lambda_*(a)<k^2\) eventually. The restricted eigenvalue varies continuously for \(a>s/2\). To construct a local smooth ambient flow, solve the two normal velocity equations simultaneously near the transverse intersection, solve the single equation away from it and patch with a partition of unity. Averaging the velocity over the transverse reflections preserves those equations and their parity subspaces. Pullback of the Dirichlet forms then gives continuity by min–max. Some \(a>s/2\) therefore realizes \(k^2\). Reflection across the midplane gives the same spectrum in the second private chamber.

To obtain examples with trivial Euclidean stabilizer, take a union of well-separated copies of the first ball and translate the whole union by \(sd\). Generic, affinely spanning center sets have trivial Euclidean stabilizer. Place their centers far enough apart that distinct pairs of balls and their translates are disjoint. Every private component is one of the same resonant crescents, and the translation law remains exact for the full interacting array.

For the balls the private eigenmodes above are transverse and need not be the restriction of either physical plane total. The examples meet the chamber multiplicity and all the axis-preserving rigid-motion tests above. The unresolved matching condition still asks for the two native physical totals to agree on the common exterior at their actual positions.

## Rotating an outgoing derivative recovers the missing phase

There is a way to use rotations that move the incident direction while still working entirely with the original native field. First form

\[
 W=(ik)^{-1}(\partial_d-ik)U,\qquad
 g(\omega)=(d\cdot\omega-1)F(\omega).
\]

The first operation annihilates the incident plane. Now \(W\) and \((Ax)\cdot\nabla W\) are outgoing Helmholtz fields on the native exterior for **every** real skew matrix \(A\). The far fields are respectively \(g\) and \(\Omega_Ag=(A\omega)\cdot\nabla_S g\). The rotation is applied to a field obtained by differentiating the native total at its original position. An oblique rotation applied directly to the original obstacle would change its illumination in body coordinates.

In addition to the baseline \(H\)-pairings, fix just one \(A\) with \(Ad\ne0\) and take all Cartesian derivative fluxes

\[
 H\big((ik\omega)^\alpha g,\ \Omega_Ag\big),
 \qquad \alpha\in\mathbb N^n .
 \tag{2}
\]

Equality of (2) for two candidates gives equality of \(\bar g\,\Omega_Ag\) pointwise, since polynomial moments determine any finite complex measure on the sphere. The two baseline profiles already differ by the meromorphic latitude factor in (1), so the difference of these two angular products is

\[
 |g_1|^2\,\overline{m(t)}m'(t)\,d\cdot A\omega .
\]

The last angular factor is a nonzero linear function, and \(g_1\) is nonzero on a dense open set. This forces \(m'\equiv0\). Thus (2) recovers the whole complex column up to its constant phase even in the presence of complex latitude zeros, using the unperturbed wave throughout. Its nonzero complex forward value fixes that constant. Alternatively the antipodal bilinear pairings fix its square, since the antipodal product is nonzero on an open set. The remaining alternatives are a common sign. The optical theorem fixes the sign for two physical sound-soft columns because a fixed real-linear projection of each forward value is the same strictly positive multiple of its scattered power. Thus this version recovers the full complex column even without a separate complex phase sample. Each pairing in (2) is the ordinary Hermitian Green flux of two outgoing native fields, computable anywhere on a smooth enclosing surface in the free exterior, with the standard factor \(2ik\). It may be taken as a limit of exterior surfaces at a nonsmooth derivative trace. Earlier work recovered the column from rigid bilinear correlations of a *total* shell mode through incident–outgoing cross terms. Here the pairings use only outgoing differentiated fields. [Earlier bilinear shell extraction](../../Schiffer_Ansh/scratchpad/soft-shell-rigid-motion-flux.md)

There is also a finite translation test requiring at most two derivatives of the native total in either field in the pairing. Define

\[
 M(F)=\Im\int_{S^{n-1}}\bar g\,\nabla_S g\,d\sigma,\qquad
 C(F)=\int_{S^{n-1}}(I-\omega\omega^\mathsf{T})|g|^2\,d\sigma .
\]

Writing \(\Omega_{ji}=\omega_j\partial_i-\omega_i\partial_j\) gives \((\nabla_S g)_i=\sum_j\omega_j\Omega_{ji}g\). Thus each entry of \(M\) is a linear combination of mixed fluxes pairing a Cartesian first derivative of \(W\) with a rotation derivative of \(W\). For a translation by an arbitrary \(b\), differentiation of \(g_b=e^{ik(d-\omega)\cdot b}g\) yields

\[
 M(F_b)=M(F)-kC(F)b,\qquad C(F_b)=C(F).
\]

For \(v\ne0\), \(v^\mathsf{T}C(F)v\) integrates \((|v|^2-|v\cdot\omega|^2)|g|^2\) and is strictly positive. In particular \(b=-k^{-1}C(F)^{-1}[M(F_b)-M(F)]\) for any two translated copies. This detects every displacement, including the one-wavelength displacement of the resonant pair above. It also gives a translation-covariant vector \(-k^{-1}C(F)^{-1}M(F)\) from a single column. Neither the flux calculation nor positive definiteness forces this vector into the material of a general candidate. For two arbitrary walls equality of the enriched scalar fluxes is equivalent to the phase-sensitive column comparison when either the forward value or the antipodal pairings are included. The unresolved step is a geometric obstruction to that equality for two walls at their given positions.
