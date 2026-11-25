# Counting parallel chords bounds the loss of radiation rank for any number of plane waves

Let \(n\ge2\), \(k>0\), and let \(D\) be any nonempty bounded admissible \(C^2\) sound-soft obstacle. Prescribe \(m\ge2\) incident directions on **distinct unoriented axes**, and put \(B=\{\pm d_1,\ldots,\pm d_m\}\). For a real hyperplane through the origin, count the unordered pairs of distinct points of \(B\) interchanged by reflection across that hyperplane. Fixed points make no contribution. Let \(H(B)\) be the largest count over the hyperplanes. Then \(2\le H(B)\le m\). For the complex far fields \(A_j\), with \(Jf(\omega)=\overline{f(-\omega)}\), define
\[
        g=\dim_{\mathbb C}\operatorname{span}\{A_j,JA_j:1\le j\le m\}.
\]
At every positive frequency, including all interior eigenfrequencies,
\[
              \boxed{g\ge 2m-H(B)+1\ \ge\ m+1 .}
\]
In particular \(g\ge 2m-1\) if no two distinct chords of \(B\) are parallel except when one is the antipodal image of the other. This is an open dense, full-measure choice of the prescribed directions for each \(m\). It works simultaneously for **every obstacle and every positive frequency**. Indeed the finitely many exceptional parallelism conditions are real algebraic and proper, since directions can be chosen inductively, or on a fixed real circle with their angles avoiding the finitely many nontrivial equalities of chord angles modulo \(\pi\). In the generic case at most one real linear combination of the \(2m\) total-field quadratures extends through the whole obstacle.

There is an explicit list of any desired length. On a single fixed great circle take the angles \(3^{-1},3^{-2},\ldots,3^{-m}\) radians. For points on the unit circle two chords are parallel exactly when the sums of their endpoint angles agree modulo \(2\pi\). The sums of two of these small angles, allowing repeated indices, are distinct for distinct unordered index pairs by their base-three digits. Adding \(\pi\) at both endpoints makes precisely an antipodal copy, while adding it at one endpoint alters the sum by \(\pi\). A repeated index represents only the diameter, since a chord uses distinct points. This proves \(H(B)=2\) for every prefix and every \(n\ge2\).

The real rank of the radiation map \(c\mapsto(I+J)\sum_j c_jA_j/2\) is \(g\). Its real kernel of dimension \(q=2m-g\), after the common fixed normalization of the columns, supplies \(q\) entire real fields zero on \(\partial D\). Each is a finite atomic incident sum plus a Herglotz wave with real-analytic angular density. Their atomic coefficients are conjugate at opposite points of \(B\). The map from this real kernel to atomic coefficient lists is injective because the incident axes are distinct. Its complexification also injects because the conjugate-symmetric lists are a real form of the complex coefficient space. Denote this complex space of coefficient lists by \(L\). Each \(c\in L\) retains its entire field \(U_c=P_c+G_c\) zero on the same wall, with \(P_c(x)=\sum_{v\in B}c_v e^{ikv\cdot x}\). [Entire real quadratures from measured columns](algebraic-quadrature.md)

If \(q\le1\) the bound already holds. Suppose \(q\ge2\). Let \(B_0\subset B\) be the union of the active frequencies of \(L\). It is closed under the antipodal map. At least two axes are active because the real rank for any one incidence is at least one, since its scattered column is nonzero. A generic element of the **real** kernel uses all active frequencies. Fix one such element and one active direction \(d\).

## A two-dimensional complex slice of the actual wall

Choose a real unit \(e\perp d\) and let \(P=\operatorname{span}_{\mathbb R}(d,e)\). Choose \(e\) generically so that the projections of the active frequencies onto \(P\) are distinct and span \(P\), and so that
\[
 P\cap h_1^\perp\cap h_2^\perp\ \subset\ \mathbb R d
\]
for every two nonparallel chord differences \(h_1,h_2\) from \(B_0\). These are finitely many conditions. For the last one, if \(d\) lies in the codimension-two intersection choose \(e\) outside it. In the other case choose \(e\) outside its span with \(d\), a proper hyperplane. The requirements for distinctness and spanning also discard only proper subspaces. For spanning use an active direction nonparallel to \(d\). In dimension two \(P=\mathbb R^2\) already has these properties.

Slice the physical wall by an affine copy of \(P\) at a support point in direction \(d\). In coordinates \(Z=x_0+ye+td\), \(x_0\perp P\), the real slice contains a wall arc projecting onto a real interval of \(y\). The restricted entire fields have a joint complex curve \(Y\) containing a subarc and projecting nonconstantly to \(y\). Indeed their analytic zero set contains a nondiscrete real arc. It has no two-dimensional component, by dominance of the \(d\) atom of the full-support field as \(\Im t\to-\infty\) with \(y\) bounded. Its reduced singular and crossing points are discrete. Take a global irreducible curve through a regular subarc.

For each \(M\), all points of \(Y\) with \(|\Im y|\le M\) have \(|\Im t|\le C_M\). Use the chosen full-support real quadrature. Its \(d\) and \(-d\) atoms dominate at the two vertical ends, all other atoms having strictly smaller growth exponents there. The Herglotz integral divided by \(e^{k|\Im t|}\) tends uniformly to zero by dominated convergence at the angular pole. On bounded imaginary tubes every Herglotz correction tends uniformly to zero at real infinity. [Estimates for integrable angular densities](traveling-atom-range.md)

There is a sequence \(Z_j\in Y\) with \(|\Re Z_j|\to\infty\) and bounded imaginary parts. Otherwise the real parts would be bounded on every tube with \(|\Im y|\le M\), by the vertical estimate. The projection of \(Y\) to the \(y\)-plane would be proper, hence would have an analytic image containing an interval. Its image would therefore have to be all of \(\mathbb C\). But its real slice would be bounded by the tube estimate at \(M=0\). [Remmert's proper mapping theorem, Chapter II, Thm. 8.8](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf)

Translate by these real parts in the slice. Along a subsequence the imaginary parts converge and all finitely many phases \(e^{ikv\cdot\Re Z_j}\) tend to unit numbers \(\lambda_v\). The translated fields converge locally uniformly on \(P_{\mathbb C}\) to the pure exponential sums
\[
           Q_c(Z)=\sum_{v\in B_0}\lambda_v c_v e^{ikv\cdot Z}
                    \qquad (Z\in P_{\mathbb C}).
\]
These limiting sums still have a common complex curve. To check this, take a basis of \(L\). If its limiting joint zero at the limiting imaginary point were isolated, a small two-complex-dimensional ball about that point would have boundary free of joint zeros. Uniform convergence gives the same boundary exclusion for all sufficiently large translated systems. Each such system carries a translated curve through a point inside the ball. Its intersection with the ball would be a compact positive-dimensional complex analytic set in \(\mathbb C^2\), impossible by the maximum principle. Thus the limit zero is nonisolated and belongs to a global complex curve of common zeros. Distinct projected frequencies and a nonzero coefficient prevent the whole plane from being a common zero set. [Related limiting-zero argument for three atoms](three-traveling-atoms.md)

## The imaginary parts on the limiting curve select a reflection

The imaginary parts on any closed irreducible component \(Y_\infty\) of this limiting curve are unbounded. Otherwise the holomorphic function \(Z_1^2+Z_2^2\) in real orthonormal coordinates of \(P\) would be proper on \(Y_\infty\) since its real part is \(|\Re Z|^2-|\Im Z|^2\). A constant value would make the curve compact, and a nonconstant proper map would have to cover \(\mathbb C\), despite its real part being bounded below. Both alternatives are impossible.

Take points on \(Y_\infty\) with \(-\Im Z_j/|\Im Z_j|\to u\in P,\ |u|=1\), \(|\Im Z_j|\to\infty\). The largest \(u\cdot v\) among \(B_0\) must be attained at least twice because a unique atom of the full-support field would dominate every other exponential by an exponentially increasing factor. In particular \(u\ne\pm d\). By the choice of \(P\), every difference between two distinct atoms tied at a level \(u\cdot v=s\) is parallel to a single fixed chord difference \(h\). A line meets the real unit sphere at most twice. Each tied level therefore has precisely two points, and these points are interchanged by reflection in \(h^\perp\), since they have equal length and difference parallel to \(h\). The number \(p\) of tied levels is at most \(H(B)\). Spanning of \(P\) and antipodal symmetry give strictly positive largest and strictly negative smallest levels. The smallest level is tied as well.

Filter \(L\) in decreasing order of the finitely many levels. At a given level consider all lists in \(L\) that vanish at every higher level, and restrict these lists to that level. The dimension of this image is zero at a singleton and at most one at a pair. To prove it, write \(z_{j,v}=\lambda_v e^{ikv\cdot Z_j}\) and divide the joint identities by \(\max_{v\text{ in level}} |z_{j,v}|\). Every lower-level term tends to zero because the height gap is strictly positive and the directions approach \(u\). Pass to a subsequence on which the vector of normalized terms at the given level converges. Its largest modulus is one. The restricted coefficient lists annihilate that nonzero vector, proving both dimension bounds. These statements hold even if the approach direction splits the magnitudes of a tied pair by a subexponential factor.

The **lowest** level contributes zero. Any nonzero list supported there would supply a genuine entire field on the original wall with at most two atomic directions and an analytic Herglotz correction. At a strictly negative common height those two directions are not antipodal. The one- and two-atom wall theorems exclude such a list. Summing the successive dimension contributions now gives \(q\le p-1\le H(B)-1\), as claimed. [Single-atom theorem](traveling-atom-range.md) · [Two nonantipodal atoms in all dimensions](two-traveling-atoms.md)

## Transparent atomic coefficients and opposite measurements

There is a stronger form of the same proof. Let \(T_B\subset\mathbb C^B\) consist of all atomic coefficient lists \(a\) for which **some** entire incident wave with these atoms and an analytic Herglotz correction vanishes on the wall. This is a complex vector space, and it is invariant under the antilinear operation \(J\) that conjugates coefficients and reverses directions. Consequently \(T_B\) has a basis fixed by \(J\). Each basis vector has a real entire lift, by averaging a lift with its conjugate on the physical slice. Use these lifts in the proof above. The proof only uses their common wall and their angular spectra. If only one axis is active and \(\dim T_B\ge2\), this space contains a single atom, contradicted by the range theorem. Thus for any finite antipodally closed \(B\) containing at least two axes,
\[
                         \dim_{\mathbb C} T_B\le H(B)-1 .
\]
In particular at a generic choice of axes the entire space of possible atomic coefficients modulo analytic Herglotz corrections has dimension at most one.

Now prescribe any \(m\) distinct incidences, allowing opposite pairs. Let \(E\) be their atomic coefficient space, \(B\) the set of all their axes with both orientations, and \(r\) the number of axes. Use \(p_d=F\delta_d\), \(F=S-I\), in the unitary convention. A complex relation among the \(p_d,Jp_d\) is given by \(a\in E,\ b\in JE\), with \(b\) listing coefficients at the antipodal indices of the second group. Multiplication by \(S\) turns its equation into
\[
                      F(a-b+Fa)=0 ,
\]
because \(SJp_d=-F\delta_{-d}\). Thus \(a-b\in T_B\). The kernel of this map on the relation space consists exactly of \(b=a\in E\cap JE\) with \(Fa=0\). Indeed \(F^2 a=0\) implies \(Fa=0\), since \(Fa\) is a smooth vector perpendicular to \(\ker F\) by normality and distributional pairing with the adjoint. Let \(t_0=\dim\{a\in E\cap JE:Fa=0\}\), the number of independent **purely atomic** transparent combinations on the paired subset. Then
\[
         g\ \ge\ 2m-\dim T_B-t_0,\qquad t_0\le\dim T_B.
\]
For \(r\ge2\) this gives \(g\ge2m-2(H(B)-1)\) even with paired incidences. At generic axes it gives \(g\ge2m-2\), improving to \(2m-1\) if the paired subset supports no nonzero transparent finite plane sum. If \(r=1\), the single axis has \(\dim T_B\le1\) and \(t_0=0\) by the parallel-plane zero set of a pure two-atom sum. This recovers the rank-three bound for two opposite waves.

The loss of two when both orientations are measured can occur on a smooth strictly convex obstacle. On a collar of the first positive zero sphere of the radial spherical average of \(e^{ikd\cdot x}\), approximate that average and its first two derivatives uniformly by a finite positive quadrature \(\sum_j w_j\cos(kd_j\cdot x)\). This follows by partitioning the compact sphere finely, using the uniform continuity of the integrands and their first two derivatives on the compact collar. The radial zero is simple by the radial Bessel equation and nontriviality. Thus a regular strictly convex zero hypersurface persists as a small \(C^2\) normal graph over the sphere. Perturbing the finitely many directions slightly preserves this graph and gives \(H(B)=2\). Use the bounded solid inside the graph and prescribe both signs of all directions. The displayed cosine sum is a nonzero purely atomic transparent incident wave. Hence \(\dim T_B=1\) and \(T_B\) is spanned by that transparent coefficient list. In the relation equation above \(a-b\) belongs to this line, so \(F(a-b)=0\) and therefore \(F^2a=0\). Thus \(a,b\) must both lie on that same line, and every such pair gives a relation. The rank is exactly \(2m-2\). For a six-direction planar starting example one can also perturb the [periodic nodal ovals](six-wave-periodic-ovals.md).

## Iterated columns for a generic prescribed list

For \(m\) different unoriented axes with \(H(B)=2\), the smooth vectors \(F^l\delta_{d_j}\), \(l\ge1,\ 1\le j\le m\), are jointly linearly independent, for every admissible obstacle. Indeed \(T_B\cap E=0\) because a nonzero vector supported only in \(E\) and its \(J\)-image would have disjoint supports and both would lie in the at-most-one-dimensional \(T_B\). In a polynomial relation among the iterates, cancel common lowest powers of \(F\), leaving at least one \(F\) applied to each distributional input, since \(F\) is injective on its range in \((\ker F)^\perp\). The result is \(F(a+g_0)=0\) for \(a\in E\setminus\{0\}\) and an analytic Herglotz density \(g_0\) formed from positive powers of \(F\). This contradicts \(T_B\cap E=0\).

As a consequence, if two distinct physical obstacles share the columns for such a prescribed list, **every** rotated Hermitian part of the difference of their scattering matrices must have at least \(m\) positive and \(m\) negative eigenvalues, even when compressed to any angular set of positive surface measure. Independent iterates force the kernel mismatch in the numerical range argument to have dimension at least \(m\). This conclusion uses no prior assumption on the shapes or on an individual radiation signature. [Kernel growth and aperture proof](collision-numerical-range.md)

For example, a strict nesting \(K\Subset D\) with connected outer solid and equal prescribed columns must obey
\[
 N_<(D)\ \ge\ N_\le(K)+N_<(D\setminus\bar K)+2m-H(B)+1
           \ \ge\ N_\le(K)+2m-H(B)+2 .
\]
The inner counts include every eigenvalue at the measured energy \(k^2\). In particular the difference \(N_<(D)-N_\le(K)\) is at least \(2m\) for the generic lists described above, or at least \(m+2\) for every list on distinct unoriented axes. This spectral obstruction still permits thick highly resonant discrepancy regions. [Nested spectral inequality](nested-spectral-index.md)
