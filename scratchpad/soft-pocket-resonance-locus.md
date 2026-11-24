# Radiatively impossible pockets are dense at a prescribed exact double resonance

**Theorem.** Fix \(k>0\), a bounded connected planar domain \(W\) with
finitely many disjoint analytic Jordan wall components, and suppose
its real Dirichlet eigenspace at \(k^2\) has dimension exactly two.
For every finite \(r\) there are real-analytic domains \(W_j\to W\)
in \(C^r\) wall embeddings with the following properties simultaneously:

1. \(k^2\) has multiplicity exactly two, at the original spectral
   indices. Inner walls, if any, can be kept fixed.
2. No nontrivial physical one-plane-wave total field of *any* smooth
   admissible sound-soft obstacle can vanish on the full boundary
   while \(W_j\) is in its exterior, including attached discrepancies.
   This exclusion holds at all positive frequencies and all incidences,
   not only the retained \(k\). Here the physical wall need only be \(C^2\).
3. The boundary is not the zero wall of any nonzero Herglotz wave,
   even with distributional density. In particular in the Jordan case
   all the conormal Gram tests at the doublet have full rank.

No nonvanishing or simplicity hypotheses on the zeros of conormal
derivatives are used. Compare the [earlier density result for doublets
with simple conormal zeros](../Schiffer_Ansh/scratchpad/soft-entire-chamber-doublet.md),
which constructed a *decaying entire eigenmode*. Here the approximants
have **no** such mode. The exclusion is a property of their complex
wall continuation, not of a second independently measured wave.

## Keep the resonance by adjusting three real parameters

Parametrise the outer wall counterclockwise by an analytic embedding
\(F_0(e^{i\theta})\), regular and one-to-one on a thin complex annulus.
This follows by local analytic inverse charts and compactness: distinct
near-circle preimages tending to the circle either contradict
injectivity there or eventually lie in a common inverse chart.
Choose \(R>1\) close to one so \(F_0\) is regular and embeds a
neighbourhood of the whole closed collar \([1/R,R]\) (in modulus);
the inner collar is on the domain side and separated from inner holes.
Choose a real orthonormal eigenbasis \(v_1,v_2\) and their real
outer conormals \(q_1,q_2\). The three real functions
\(q_1^2,q_1q_2,q_2^2\) are linearly independent on the outer wall,
even on any single open arc. Indeed \(q_1\) cannot vanish on an
open arc by zero Dirichlet trace and Cauchy uniqueness. On a subarc
where it is nonzero a nontrivial quadratic relation would make the
continuous ratio \(q_2/q_1\) constant, again contradicting boundary
Cauchy uniqueness and independence. No division at a common zero
has been made.

Consequently three outer normal speeds can independently control
the three entries of an arbitrary symmetric \(2\times2\) matrix
\(-\int_{\partial W_{\rm out}} h q_a q_b\,ds\). For instance the Gram
matrix of the three functions is invertible. Take three complex-valued
Laurent-polynomial boundary displacements \(P_j(w)\) whose real
normal components on the physical circle approximate the three
chosen speeds: approximate each vector displacement \(h\nu\)
uniformly by a trigonometric polynomial. This preserves invertibility.
They extend regularly through both edges of the chosen annulus.

With \(h(u)=\sum_{\ell\ge1}4^{-\ell}u^{2^\ell}\) put
\[
 F_{\epsilon,b}(w)=F_0(w)+\epsilon h(w/R)+\sum_{j=1}^3 b_jP_j(w).
\]
For sufficiently small real parameters this is regular on its open
collar and still embeds the *closed* collar. In detail the original
embedding has a strictly positive lower chord quotient there by
compactness and its local inverse bounds, while the perturbation is
Lipschitz-small by its uniform derivative bound on a quasiconvex
annulus. The physical outer curve is real analytic, the inner
physical curves stay in place, and the reflected subcollar is on
the pocket side by orientation and separation. For
\(\epsilon\ne0\), the only summand bad at \(|w|=R\) is the lacunary
one: its second derivative diverges radially at the dense dyadic
roots, as in the [explicit example](soft-pocket-shadow.md).
At \(|w|=1/R\) the map itself is holomorphic through the edge.

Pull the real Dirichlet operator of the moving domain unitarily
back to \(W\), extending the displacements smoothly off the wall
and by zero near the inner walls. The associated fixed-domain
Dirichlet forms have smoothly varying coefficients and a common
\(H^1_0\) domain (including the smooth volume weight). The isolated
cluster of rank two has a smooth real orthonormal frame: project the
original basis by its Riesz projector and apply Gram orthonormalisation.
In this frame let \(S(\epsilon,b)\) be the real symmetric matrix
of the restricted operator. At zero it equals \(k^2 I\). Its first
derivative in normal speed \(h\) has entries
\[
               S'_{ab}=-\int_{\partial W_{\rm out}} hq_aq_b\,ds .
\]
This is the Dirichlet Hadamard form on a multiple eigenvalue, obtained
by differentiating the energy form minus \(k^2\) times the mass form
on the two base eigenfunctions and integrating by parts. Frame
motion does not change the compressed derivative at a scalar
matrix. One must pin **all three entries**, not just trace and
determinant whose derivatives are dependent at a repeated eigenvalue.
The derivative in \(b\) is invertible by construction. The real
implicit function theorem now supplies \(b(\epsilon)=O(\epsilon)\)
with \(S(\epsilon,b(\epsilon))=k^2 I\). The isolated spectral gap
prevents additional modes, and the count below the cluster stays
constant. Physical embeddings converge in every fixed finite norm.
For each small nonzero parameter this gives exactly the one-sided
natural-edge criterion in [the escape-path proof](soft-pocket-shadow.md),
which proves the remaining claims.

**Worked:** the three products of two conormals are independent
regardless of their zeros, permitting exact pinning *after* introducing
a geometric barrier to every physical continuation. **What failed /
remains:** density on the exact-resonance locus does not exclude a
particular limiting pocket. For multiplicity greater than two a real
quadratic relation among all conormals no longer forces their ratios
to be constant, so this surjectivity argument is not automatic.
General discrepancies may also have nonsmooth seams.
