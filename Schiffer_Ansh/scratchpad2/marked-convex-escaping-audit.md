# Marked soft walls and translated convex rivals

Let \(D\) be a bounded sound-soft solid with connected exterior in dimension \(n\ge2\). Its boundary is smooth near the marked points. At the fixed \(k_0>0,d_0\), assume the exterior joint zero set of its total field contains no hypersurface. Fix a positive bound on the diameter of each convex rival piece. Positions are arbitrary. All far fields below are complex and use the same incident plane wave.

## 1. The compact comparison, including collapsed pieces

Write a fixed bounded limiting compact as \(K=\bigcup_{i=1}^m C_i\), \(m\le n\), with compact convex pieces. Remove every piece of affine dimension at most \(n-2\). Such pieces have zero local Sobolev 2-capacity, by the logarithmic cutoff perpendicular to an \((n-2)\)-plane. This deletion preserves the variational field. The remaining union has connected exterior. Indeed for \(x\notin K\) choose one strictly separating normal per piece. If the normals have deficient rank, use a perpendicular ray. Otherwise \(m=n\) and the equations \(a_i\cdot v=-1\) have a solution, giving a free ray. All rays reach a common far exterior.

Every boundary point \(p\) of the retained union is Wiener regular. A piece through \(p\) has affine dimension \(n-1\) or \(n\). The convex hull of \(p\) and a relative interior disk gives at every small scale a dilate of a fixed positive-capacity patch inside \(C_i\cap B(p,r)\). If \(p\) lies in the relative interior use scaled disks there. The relative capacities in \(B(p,2r)\), divided by that of the radius-\(r\) ball, have a positive lower bound depending on the piece and \(p\). The Wiener integral diverges in dimension two as well. For the complex Helmholtz problem the zero-extended modulus is locally a nonnegative subsolution of \(-\Delta v\le k^2v\). Kato's inequality follows by testing with the regularized phase times a nonnegative test, which vanishes quasi-everywhere on the solid. Local boundedness follows by iteration. Subtract a continuous Newtonian potential of the bounded right-hand side locally from each quadrature. The harmonic boundary-regularity result now gives the continuous zero limit of each quadrature at \(p\). [Wiener boundary regularity for variational solutions](https://ems.press/journals/aihpc/articles/4076898)

Suppose the limiting variational column equals the physical column of \(D\) on a nonempty open aperture. Angular analyticity gives equality everywhere, then Rellich gives equality in the unbounded common exterior. The native nonzero exterior is path connected. Its complement there is a real analytic subset of local dimension at most \(n-2\), whose locally finite smooth stratifications allow a polygonal or transverse path avoiding it. Any path in this nonzero set from the far exterior cannot first meet \(K\), by the continuous zero limit and equality along the path up to first contact. Thus any part of \(K\) in the native exterior lies in the native joint zero set. A retained piece entering the exterior has a relatively open portion there of dimension at least \(n-1\), which is impossible. Hence each retained \(C_i\subset D\), as closed sets.

If \(p\in\partial D\) is missing from this finite closed union, the limiting rival field extends analytically across \(p\). Its nontrivial real quadrature vanishes on the whole true wall germ. The smooth hypersurface germ is analytic by the smooth-graph theorem of Malgrange. Therefore the union carries every marked smooth nonanalytic germ. A pair whose segment enters the true exterior must be carried by distinct components in any assignment of one piece to each mark. More generally let \(P\) be the finite set of marks. Any such assignment to \(m\) pieces is a coloring for which the convex hull of each color is contained in \(D\). Failure of that coloring is a sufficient obstruction. By Carathéodory one needs to test only monochromatic subsets of at most \(n+1\) vertices for a point in the exterior. Pairwise-conflicting \(m+1\) marks are a simple sufficient case. [Smooth wall marker proof](../scratchpad/nodal-marker-regularity.md)

## 2. General incoming waves for escaping clusters

Take a sequence of rivals, frequencies and directions with \(k_j\to k_0>0\), \(d_j\to d_0\). Pass to a fixed piece count and choose one center in each piece. Pass to a subsequence so every pairwise center distance has a limit in \([0,\infty]\). Being at bounded distance is then an equivalence relation. Each equivalence class fits, after translation by its representative, in a single fixed ball of radius \(R-2\), and distinct representative distances tend to infinity. One class at most stays bounded in absolute position. The individual diameter bound is used at this point. Each recentered piece has a compact Hausdorff limit and finite unions satisfy Mosco convergence of their reporting-ball Dirichlet spaces, including convergence to positive-capacity flat screens. The connected-complement ray lemma applies to every local limit. [Convex Mosco proof and sharp piece-count control](ellipsoid-convex-piece-rivals.md)

On \(B_R\) use the outgoing exterior-sphere DtN operator \(T_k\) and the form

\[
a_k(u,v)=\int_{B_R}(\nabla u\cdot\nabla\bar v-k^2u\bar v)-\langle T_k\gamma u,\gamma v\rangle.
\]

Its Gårding estimate is uniform near \(k_0\) on every local Dirichlet space, since that space sits inside the fixed \(H^1(B_R)\). Sphere DtN is continuous in \(k\) and its real part is bounded above on the trace modulo a lower-order term absorbed by the compact embedding. The local inverses along each recentered sequence are uniformly bounded on all bounded right-hand sides in the dual space. If this fails, normalize a sequence of solutions to \(H^1\) norm one and let its residuals tend to zero. Weak Mosco closure and strong test recovery pass to the homogeneous limiting form. Its imaginary radiation identity and connected exterior give the zero solution. Compact \(L^2(B_R)\) convergence plus Gårding now contradict the normalization. This also proves convergence on fixed incident waves. Smooth far-kernel testing against the weak traces on the reporting sphere gives convergence of the isolated angular patterns uniformly on the observation sphere.

For every local incoming Helmholtz wave \(h\), the source functional is the outer trace \((\partial_\nu-T_k)h\), bounded by \(C\|h\|_{H^1(B_R)}\) by the generalized trace estimate. Thus the local scatterer takes arbitrary local incident waves to uniformly bounded outgoing \(H^{1/2}\) traces. On a different reporting ball a distance \(s\to\infty\) away the outgoing wave has \(H^1\) norm at most \(Cs^{-(n-1)/2}\) times that trace norm, by the free Green representation and its differentiated kernel. The finite multiple-scattering system on the product of local incident spaces consequently has off-diagonal norm \(o(1)\) and inverse \(I+o(1)\). Superposition of the resulting outgoing waves satisfies each Dirichlet condition quasi-everywhere and the radiation condition. The latter solution is the physical wave by uniqueness. No wall smoothness or uniform exterior cone constant of the physical sequence enters this estimate.

## 3. The aperture gap and finite averages

For any aperture \(A\), the full observation is the sum of the isolated cluster patterns with error \(o(1)\) uniformly. A cluster translated by \(b_j\) contributes \(e^{ik_j(d_j-\omega)\cdot b_j} F_j(\omega)\), where \(F_j\to F\) uniformly up to the recentering subsequence. If \(b_j\to\infty\) in norm, this term tends weakly to zero in \(L^2(A)\). Extend the test by zero, approximate its \(L^1\) amplitude on the sphere by smooth functions, and use sphere stationary phase uniformly over the translation direction. Pairwise differences of distinct representative translations also diverge. Consequently, if the host columns converge to \(F_D\),

\[
\lim_j\|F_{K_j}-F_{D_j}\|_{L^2(A)}^2
=\|F_{C_0}-F_D\|_{L^2(A)}^2+\sum_{\ell\ {\rm escaping}}\|F_{C_\ell}\|_{L^2(A)}^2.
\]

Here \(C_0\) is the bounded cluster limit in the physical coordinate system. For an absent bounded cluster set \(F_{C_0}=0\). A nonempty physical soft host has nonzero far field on every positive-measure aperture, since the plane wave could not have zero Dirichlet trace. Equality on a positive-measure aperture implies equality everywhere for analytic angular patterns. The marker argument rules out every bounded matching subconfiguration, including those with fewer pieces than the sequence. This proves the claimed uniform gap. Hosts squeezed between the inner and outer parallel solids of \(D\) have the required far-field convergence by recovery off \(D\) and weak zero-trace passage using interior exhaustion. The no-common-hypersurface hypothesis is required only for the reference field at \((k_0,d_0)\).

In fact even weak convergence of rival columns to the host column is impossible. Uniform norm boundedness for all configurations and parameters near the reference follows by applying the cluster decomposition to a purported divergent sequence, with parameters taken in a fixed compact positive neighborhood. Take a countable basis of spherical caps with closures inside the open aperture. Vanishing of all their integrals forces an \(L^2\) function to vanish, by differentiation. If no finite collection of these ordinary cap means separates the nearby hosts and arbitrarily translated rivals by a uniform positive margin, choose a sequence of squeezes and parameters approaching the reference for which the first \(j\) means agree within \(1/j\). Cluster decomposition forces all means of \(F_{C_0}-F_D\) to vanish in the limit, contradicting the mark test. Smooth compactly supported receiver weights work by the same proof. If supports are confined to a fixed ball, compactness additionally gives finitely many ordinary point samples by a dense angular sequence and uniform far-field convergence.

**What worked.** Removing polar convex pieces before assigning marks deals with invisible slivers. Pointwise boundary regularity of every surviving limiting screen gives a direct proof through inaccessible bays. Compactification of the translations yields finite nonnegative cap averages even without global support confinement.

**Limits.** The uniform local inverse proof uses connectedness of the limit exterior. An \((n+1)\)-facet simplex can close into a sealed cavity. A separation hypothesis involving only a minimum Hausdorff distance from the entire rival would not exclude a matching bounded subconfiguration accompanied by an escaping cluster. Finite raw direction samples require separate reasoning in the freely translated case, since translates of a single obstacle can approach all its original values on a prescribed finite list by simultaneous phase recurrence.

## 4. More than \(n\) convex pieces under a size or width bound

The same result holds for any fixed finite budget \(m\) when every bounded fluid pocket of every possible local limit has first Dirichlet eigenvalue strictly above \(k_0^2\). In the local homogeneous problem radiation still forces vanishing in the unbounded component. Restriction to a bounded component \(P\) belongs to \(H^1_0(P)\), as the field vanishes quasi-everywhere on \(\partial P\subset K\). Its energy identity and the eigenvalue inequality force zero there too. All the compactness arguments then apply. Section 1 uses the unbounded common exterior up to first contact. Once \(K\subset D\), a ball about any missing wall mark meets \(E_D\) and hence belongs to the unbounded component of \(E_K\). Thus sealed pockets cause no further topological problem.

There is a dimension-dependent bound for every pocket. For unit \(e\), let \(w_e(C)\) be the length of its projection on the \(e\)-axis. For every \(s\) in the projection of \(P\), pick \(x\in P\) with \(e\cdot x=s\). A free ray from \(x\) inside this hyperplane would escape its bounded component. By the avoiding-ray lemma in dimension \(n-1\), the hyperplane must meet at least \(n\) different pieces. Integrating in \(s\) gives

\[
 n\,w_e(P)\ \le\ \sum_i w_e(C_i).
\]

In particular \(\operatorname{diam}(P)\le n^{-1}\sum_i\operatorname{diam}(C_i)\). By the isodiametric inequality and Faber–Krahn,

\[
 \lambda_1(P)>
 \left(\frac{2n j_{n/2-1,1}}{\sum_i \operatorname{diam}(C_i)}\right)^2 .
\]

The strict inequality is valid also for nonsmooth pockets. Equality would force \(P\) to agree almost everywhere with an open ball \(B\). Since \(P\) is open this implies \(\overline P=\overline B\) and \(\partial B\subset\partial P\subset\bigcup_i C_i\). On the compact sphere a finite closed cover has some member containing a relatively open patch. The convex hull of such a patch contains an open subset of \(B\), of positive volume, contradicting \(P\cap C_i=\varnothing\). Therefore a family satisfying \(k_0\sum_i\operatorname{diam}(C_i)\le 2n j_{n/2-1,1}\) has the full marked-wall separation for any finite piece count allowed by the marks. Hausdorff limits of each recentered cluster inherit the bound. At equality compactness is applied to the limiting frequency and shape, so the resulting experimental parameter neighborhood can be two-sided.

Two alternatives retain anisotropy. The slab Poincaré inequality gives \(\lambda_1(P)\ge (\pi n/\sum_i w_e(C_i))^2\) in every direction. Thus a strict bound on the sum of widths in just one direction suffices even for long pieces. Also the support-function inequalities above imply

\[
n\big(\operatorname{conv} P-\operatorname{conv} P\big)
 \ \subset\ \sum_i(C_i-C_i).
\]

Brunn–Minkowski then gives \(|P|\le (2n)^{-n}|\sum_i(C_i-C_i)|\). Either test uses only the individual pieces up to translations. It may be imposed as an a priori bound on a rival family and survives recentering and passage to its local limits.

**What worked.** Every slice meeting the pocket requires enough convex blockers inside that slice. This directly bounds its acoustic resonance scale, even when different convex pieces seal a new cavity in the compact limit. The estimate puts no lower bound on thickness or mutual gaps.
