# Two phase origins detect a single returning atom at every size

Fix two distinct bounded sound-soft solids in \(\mathbb R^n\), \(n\ge2\), with connected exteriors, at \(k>0\). Let \(V\) be the complex space of finite angular measures whose incident Herglotz waves give equal far fields for the pair. The result needs only \(\dim_{\mathbb C}V<\infty\). This holds for crossing as well as nested obstacles, including compact regular-closed solids with the variational Dirichlet condition. Restriction of a common total to one fixed bounded discrepancy embeds the distributional returning space into the Dirichlet eigenspace there. No bound on either radius is needed. [Discrepancy injection and its wall assumptions](320-agreement-jet.md)

Changing the coordinate origin to \(z\) rewrites the **same physical incident field** with incoming measure \(M_z\mu=e^{ikz\cdot\omega}\mu\). Call it real up to phase at \(z\) if a nonzero scalar multiple of \(M_z\mu\) is a real signed measure. A pure atom has this property at every origin. No extra incident field is applied.

There is a finite set \(P\) of directions depending only on the pair, and a proper real-analytic exceptional set of origins, such that **every returning measure real up to phase at one origin outside that exceptional set is supported on \(P\)**. One can take \(P\) to be the union of the supports of a basis of all finite-support members of \(V\). The empty set is permitted.

For almost every pair of origins \((z_1,z_2)\), the nonzero returning measures that are real up to phase at both origins are **exactly the complex multiples of individual matching planes**. The two scalar phases are independent, but the physical measure must be the same. Separate positive or real optimizers at the two origins do not give this conclusion. Any finite list of obstacle pairs admits the same generic pair of origins. This is a criterion on the proposed pair or finite list. The first measured far field by itself does not supply that pair's returning space.

## Finite support at one generic origin

Let \(V_{\rm fin}\) consist of all elements of \(V\) with finite support. A basis has finite union of supports \(P\), and every member of \(V_{\rm fin}\) is supported there. Restrict all the measures in \(V\) to the complement of \(P\). The resulting complex vector space \(W\) has **no** nonzero finite-support element: its preimage would itself have finite support after adjoining \(P\). If \(W=0\) there is nothing further to prove.

Take a basis \(\mu_1,\ldots,\mu_q\) of \(W\), and let \(\nu=\sum_j|\mu_j|\). Relative to this finite dominating measure write \(f_j=d\mu_j/d\nu\) and \(f=(f_1,\ldots,f_q)\); the densities are bounded. After deleting any finite set of directions the **essential** span of these row vectors is still \(\mathbb C^q\). A nonzero vector annihilating the remaining rows almost everywhere would otherwise yield a nonzero member of \(W\) supported on the deleted set.

For real \(z\) form the row and Gram matrix
\[
 b_z(\omega)=\big(f(\omega),e^{-2ikz\cdot\omega}\overline{f(\omega)}\big),
 \qquad G(z)=\int b_z(\omega)^* b_z(\omega)\,d\nu(\omega).
\]
If a nonzero member of \(W\) were real up to phase at \(z\), its coefficients and their conjugates, with the scalar phase incorporated, would give a nonzero null vector of \(G(z)\). The matrix entries are real analytic in \(z\), by the exponential integral over the compact sphere. We show \(\det G\) is not identically zero.

There is a set of tuples \((\omega_1,\ldots,\omega_{2q})\) of positive \(\nu^{\otimes 2q}\) measure with all of the following properties:

* the first \(q\) rows \(f(\omega_i)\) are independent and so are the last \(q\) rows;
* the sums of the directions over the different subsets of the \(2q\) indices are all distinct.

To choose each successive row, exclude the finitely many signed sums of previously chosen directions, with signs in \(\{-1,0,1\}\). This maintains the second condition, since a new equality of subset sums would put the new direction in that finite set. While building either block, the essential-span property also leaves positive measure for rows outside the span of its predecessors. The choices are measurable and have positive conditional measure at every successful step. Iterated integration gives positive product measure. This argument includes infinitely atomic and singular continuous measures.

For each successful tuple the determinant of the \(2q\) stacked rows \(b_z(\omega_i)\) is an exponential polynomial. Expansion by the last \(q\) columns uses the distinct frequencies \(-2k\sum_{i\in I}\omega_i\), \(|I|=q\). The coefficient for \(I=\{q+1,\ldots,2q\}\) is nonzero by the two independent blocks. Distinct exponentials are independent, as is seen by restriction to a line with distinct projected frequencies. Thus this determinant is nonzero for Lebesgue-almost every \(z\). Expanding both determinants in permutations and integrating each row gives the continuous Gram identity
\[
 (2q)!\det G(z)=
 \int\left|\det[\,b_z(\omega_i)\,]_{i=1}^{2q}\right|^2
           \,d\nu^{\otimes 2q}.
\]
Tonelli's theorem on the successful tuples and any bounded open ball of origins now gives \(\det G(z)>0\) there for almost every \(z\). Its zero set is a proper closed real-analytic set. Using the product integral avoids assigning a point evaluation to an arbitrary representative of an angular density. For every \(z\) off this set any returning measure real up to phase therefore vanishes outside \(P\).

## A second origin identifies the individual planes

After choosing \(z_1\) as above, exclude the offsets \(u=z_2-z_1\) satisfying
\[
        k u\cdot(\omega-\omega')\in\pi\mathbb Z
                 \quad\text{for some distinct }\omega,\omega'\in P.
\]
These form a locally finite union of hyperplanes of measure zero. The complement is open dense and can be reached by arbitrarily small offsets. If the same nonzero measure has real coefficients up to scalar phase at both centers, divide the two reality conditions at each nonzero atom. The value of \(e^{2iku\cdot\omega}\) is constant on its support. At the selected offset these values are distinct on \(P\), so the support is a singleton. Conversely every returning pure atom passes, including with positive sign after choosing each scalar. Consequently requiring *nonnegative* measures up to each phase yields the same two-origin characterization.

For comparison, \(n+1\) completely prescribed origins suffice to identify pure atoms in **any** angular measure without a finite-dimensional return assumption. Take the origin and displacements \(a e_j\) in an orthonormal frame with \(0<a<\pi/(2k)\). Two-phase reality at the two ends of each displacement fixes \(e^{2ika\omega_j}\) almost everywhere with respect to the total variation, by its polar decomposition. This exponential is injective on \([-1,1]\), so all the coordinates are fixed. Finite-dimensionality reduces the number of origins to two, at the cost of a pair-dependent exceptional set. Rephasing the entire return space is essential: translating the waves relative to fixed obstacles is a different experiment. [Physical translation conventions](57-rigid-incidence.md)

## What one generic origin can certify

After the first reduction, write \(f(\omega)\) for the coordinate rows of a complex basis of \(V_{\rm fin}\), now on \(P\) with counting measure. Remove any pure matching directions and their coordinate lines first: their presence in the space allows arbitrary coefficients at those coordinates to be subtracted. On the remaining rows the same finite Gram matrix is an exact one-origin rank test. Full column rank for any one real \(z\) gives full rank for generic \(z\); a nontrivial intersection \(W\cap M_{-2z}\overline W\) indeed supplies a real-up-to-phase state, by the fixed real form of the antilinear involution \(v\mapsto M_{-2z}\bar v\) on that intersection. Two complementary independent interpolation blocks with a noncanceling subset-sum coefficient suffice. If every relevant subdeterminant vanishes as an exponential polynomial, a signed real state survives at each origin.

For a residual space of complex dimension one with no pure atom, the single generic origin already suffices. Any generator has at least two support points, whose relative phases can be real only on a proper union of hyperplanes. This includes the physical example with eight returning atoms and no returning plane. [Simple-shell example](333-atomic-control.md)

There is an additional restriction on **non-scattering** finite sums on a bounded regular-closed sound-soft solid. Let \(N\) be any coefficient subspace on a finite set \(T\) whose plane sums meet the variational sound-soft condition on the native wall. Choose a real direction \(e\) for which \(\omega\cdot e\ne0\) on \(T\), and let \(D_e=\operatorname{diag}(\omega\cdot e)_{\omega\in T}\). Then
\[
                 N\cap D_e N=0,\qquad 2\dim_{\mathbb C}N\le |T|.
\]
Indeed if \(c,D_ec\in N\), the finite plane sum \(U=U_c\) and its derivative \(\partial_e U\) both scatter zero. Subtract from each entire field its zero-extended physical exterior total. The differences \(I,J\), respectively, are compact \(H^1\) functions supported in the true solid \(D\). They equal \(U,\partial_e U\) almost everywhere on \(D\). Sobolev locality gives \(J=\partial_e I\) almost everywhere, including on a possibly positive-measure material boundary. Let \(a(f,h)=\int(\nabla f\cdot\nabla\bar h-k^2 f\bar h)\). Both \(I\) and \(J\) satisfy the eigenform equation against every \(H^1\) function supported in \(D\): locality permits replacement by the corresponding entire Helmholtz solution in this pairing. With \(l(x)=e\cdot x\), both \(lI,lJ\) remain admissible. Hence
\[
 0=a(lI,J)-a(I,lJ)
   =\int(I\partial_e\bar J-\partial_e I\,\bar J)
   =-2\int|J|^2
\]
by compactly supported integration by parts. Thus \(\partial_e I=0\). Compact support gives \(I=0\), and \(U=0\) by its agreement on \(D^\circ\) and analytic continuation. This proves the asserted direct sum. The argument applies with \(T\) replaced by any subset. If \(F\) has basis columns for \(N\), the matrix \([F,D_e F]\) consequently has full column rank. Expanding one nonzero maximal minor gives two disjoint row bases. If all relevant equal-cardinality subset sums in that minor are distinct, its translated Gram test therefore excludes all nonzero phase-real members for a generic ordinary origin.

There is also a one-origin result with repeated subset sums. Suppose \(N\) is invariant under bare coefficient conjugation in some calibrated coordinates, as for the full non-scattering space on prescribed directions when all tested walls are centrally symmetric about their common origin. In the latter case conjugating the coefficients of a finite sum replaces its field \(U(x)\) by \(\overline{U(-x)}\). Choose a real coefficient basis \(F\). For translations \(z=t e\), subtract the first column block from the second in \([F,e^{-2iktD_e}F]\) and divide that block by \(t\). Its limit is \(-2ik D_eF\), so the full-rank minor just obtained persists for all sufficiently small nonzero \(t\). Hence one generic ordinary origin suffices on this sector. Disjoint row bases alone do not prove the same conclusion without a condition on the phases or subset sums. A general common scattered field also prevents replacing its wall by a zero-trace condition on the incident sum.

**Every physical returning space of dimension at most two admits a single generic origin**, including for these variational walls. At such an origin its nonzero phase-real members are exactly the multiples of individual matching atoms. First consider a two-dimensional non-scattering space \(N\) on finite support. Choose four rows of \([F,D_eF]\) giving a nonzero minor. For the corresponding \(4\)-by-\(2\) restricted \(F\), write \(p_{ij}\) for its two-row minors. At least one product of complementary minors is nonzero. The identity
\[
                  p_{12}p_{34}-p_{13}p_{24}+p_{14}p_{23}=0
\]
shows that at least two of the three complementary partitions have nonzero products. Equal sums of two of these four distinct directions must come from disjoint pairs. At most one of the three partitions can have equal complementary sums: subtracting the equalities for two different partitions forces a repeated direction. Consequently some partition with nonzero product has a frequency sum shared by no other pair. Its coefficient in the determinant with translated conjugate block is, up to sign, \(p_{ij}\overline{p_{lm}}\ne0\). This excludes a nonzero real return for generic \(z\) on the entire two-dimensional non-scattering space.

Now suppose the full complex returning space of **finite measures** has dimension at most two. The first-origin theorem reduces any real member to \(V_{\rm fin}\). In dimensions zero and one there is already at most a single pure line for generic \(z\). If \(\dim V_{\rm fin}=2\), it exhausts \(V\). The physical reversal \(JS\) preserves \(V\). For every \(\mu\in V\) both \(JS\mu\) and \(J\mu\) are finitely supported, so the smooth density \(JF\mu=JS\mu-J\mu\) is zero. All members are genuinely non-scattering. The four-row argument rules them all out at a generic origin. In particular one origin suffices whenever a connected discrepancy has Dirichlet multiplicity at most two, since it bounds \(\dim V\). This conclusion is an exact recognition criterion and does not show that a physical doublet cannot return a single traveling plane.

In unrestricted finite-dimensional measure spaces there is a counterexample to a universal one-origin statement. On any three distinct directions take the complex two-plane of coefficients \(c_1+c_2+c_3=0\). It contains no individual atom. For every origin the one complex linear equation on three rephased real unknowns admits a nonzero signed solution. For an open set of origins it even admits three strictly positive coefficients. Three distinct points of a sphere cannot be collinear, so their two relative phases can be set to \(2\pi/3\) and \(4\pi/3\). Then zero lies strictly inside the triangle of the three unit phasors, and this condition is open. This angular example is not known to arise from two homogeneous sound-soft obstacles. If all these two-dimensional illuminations were genuinely *non-scattering* on one fixed obstacle, its wall would satisfy both independent plane relations, forcing the three exponentials to be equal there. Even the equality of the first two is a union of parallel hyperplanes and cannot contain the boundary of a bounded solid with interior. For a general returning space the common scattered field need not vanish. We have no proof of a rank constraint forcing one-origin sufficiency for every physical pair.
