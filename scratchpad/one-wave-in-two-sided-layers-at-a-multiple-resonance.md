# One prescribed wave in two-sided layers at a multiple resonance

Let \(H\) be a smooth bounded connected domain in \(\mathbb R^n\), \(n\ge2\), with connected exterior. Fix a Dirichlet eigenvalue \(\Lambda=k_0^2>0\) of any multiplicity \(m\). The wall of a candidate solid may extend outside the reference wall on some patches and inside it on others. A finite matrix test on the permitted displacements gives one-wave uniqueness even at the exact reference frequency. The final construction explains why a symmetric distance bound alone defeats this spectral test.

## Counting the cluster between two moving walls

Write \(\nu\) for the outward unit normal of \(H\). For a smooth real profile \(c\), let \(H_t^c\) be the domain bounded by the normal graph \(x+t c(x)\nu(x)\), with the same interior side as \(H\), for small \(t>0\). Choose profiles \(a<b\) on \(\partial H\). The known material enclosure is \(\overline{H_t^b}\), and the open core \(H_t^a\) must miss each candidate's boundary. Candidates are compact regular closed sound-soft solids with connected exterior and the variational Dirichlet condition. Either material or fluid can fill the core, and the candidate walls can have arbitrarily many components.

Let \(e_1,\ldots,e_m\) be a real \(L^2(H)\)-orthonormal basis at \(\Lambda\). Form the symmetric matrices
\[
  Q_c(i,j)=-\int_{\partial H}c\,\partial_\nu e_i\,\partial_\nu e_j\,dS .
\]
Write \(n_{<s}(Q)\) for the number of eigenvalues of \(Q\) strictly below \(s\), counted with multiplicity. Let \(J\subset\mathbb R\) be compact and disjoint from \(\sigma(Q_a)\cup\sigma(Q_b)\).

**Theorem.** If
\[
      n_{<s}(Q_b)-n_{<s}(Q_a)\le1\qquad(s\in J),                 \tag{1}
\]
there is \(t_0>0\) such that for \(0<t<t_0\) and \(k^2=\Lambda+t s\), \(s\in J\), every single incident traveling plane wave distinguishes every pair of these solids by its full complex far field. The choices of the solids, direction and slope can vary with \(t\).

For the finite comparison underlying the proof, let \(P\Subset O\) be connected Lipschitz domains, with \(O\) a material enclosure with connected exterior and \(P\) a wall-free core. Suppose distinct nonempty solids match. Choose the native one so that the other solid has a material ball outside it. Write \(G\) for the unbounded joint fluid. The component \(C\) of the native exterior minus \(\overline G\) containing the ball lies in \(O\). Its boundary belongs to the two physical walls. The two real quadratures of the native total are independent Dirichlet eigenfunctions on \(C\) at \(k^2\). The rough-wall version uses variational traces and truncation. Since \(C\) is connected, its first eigenvalue is simple, so \(\lambda_3(C)\le k^2\). An empty candidate is distinguished by the nonvanishing incident plane wave. [Variational chamber proof and independence](one-wave-for-walls-in-an-inward-collar-at-any-frequency.md)

If \(C\) misses \(P\), it is contained in \(O\setminus\overline P\). If it meets \(P\), its boundary misses \(P\) and connectedness gives \(P\subset C\). In this case
\[
               \lambda_j(O)<\lambda_j(C)\le\lambda_j(P).
\]
For strictness, \(C\) misses open native material in \(O\). At equality, extend a span of the first \(j\) chamber eigenfunctions by zero and impose orthogonality to the \(O\)-modes strictly below \(\lambda_j(O)\). A nonzero vector then realizes equality in the Rayleigh bound and is an \(O\)-eigenfunction vanishing on this material, contrary to unique continuation. Thus a matching pair needs at least two indices \(j\) satisfying \(\lambda_j(O)<k^2\le\lambda_j(P)\), or \(\lambda_3(O\setminus\overline P)\le k^2\).

Apply this with \(O=H_t^b,\ P=H_t^a\). The layer volume is \(O(t)\), so Faber–Krahn sends even its first eigenvalue to infinity. For either enclosure and \(t\downarrow0\), the ordered eigenvalues in the \(\Lambda\)-cluster have expansions
\[
           \Lambda+t\,\mu_j(Q_c)+o(t),\qquad
           \mu_1(Q_c)\le\cdots\le\mu_m(Q_c).
\]
Indeed a smooth extension of the normal deformation pulls the energy and mass forms back to \(H\). On the isolated spectral subspace the compressed derivative is the derivative of energy minus \(\Lambda\) times the derivative of mass. Integration by parts against the unperturbed eigenfunctions gives \(Q_c\). In a smooth orthonormal frame the unperturbed matrix is scalar, so the frame variation gives no further term. Finite-dimensional min–max gives the stated ordered right-hand expansions. [Suzuki and Tsuchiya, Hadamard variation of eigenvalues](https://arxiv.org/abs/2309.00273)

The fixed spectral gaps on either side of this cluster exclude all other indices for small \(t\) and bounded \(s\). The two ordered lists have only finitely many remainders, and \(J\) has positive distance from their slope spectra. Thus for all \(s\in J\) simultaneously, the number of cluster indices below \(\Lambda+ts\) is exactly \(n_{<s}(Q_c)\) at either enclosure. By nesting, the below-threshold indices of the inner enclosure form an initial subset of those of the outer enclosure. Subtraction gives precisely (1)'s left side for the bracketed count. This proves the theorem. At a slope equal to a matrix eigenvalue the finite domain test still applies using actual enclosure eigenvalues.

## An outward allowance and a localized indentation

Choose a nonnegative smooth bump \(\phi\) supported in any prescribed nonempty wall patch, positive on a smaller open patch, and leaving another open patch untouched. Put \(p=(\partial_\nu e_1,\ldots,\partial_\nu e_m)^T\). The matrix \(\int\phi\,pp^T\) is positive definite. A zero quadratic form would give a nonzero Dirichlet eigenfunction with vanishing conormal on the smaller patch. Extending it there by zero gives a weak Helmholtz solution which vanishes on an open exterior set, contradicting unique continuation.

Given any \(\epsilon>0\), let \(b=\epsilon-M\phi\). For \(M\) sufficiently large,
\[
            Q_b=M\int_{\partial H}\phi\,pp^T
                   -\epsilon\int_{\partial H}pp^T>0.
\]
Take \(a=b-L\) for \(L>\epsilon\). Over the untouched patch the layer permits wall positions on either side of the original surface and allows outward displacement up to \(\epsilon t\). On a subpatch of the bump even the outer envelope lies strictly inside the original wall. Any candidate enclosed by these bounds is identified at the multiple resonance. More precisely, for any \(0<\gamma<\lambda_{\min}(Q_b)\) there are \(\delta>0\) and \(t_0>0\) giving uniqueness throughout
\[
                \Lambda-\delta\le k^2\le\Lambda+\gamma t
                \qquad (0<t<t_0).
\]
All outer cluster levels exceed the upper endpoint for small \(t\). All inner levels below the cluster stay below the lower endpoint by choosing \(\delta\) within the preceding fixed gap. This leaves zero bracketed indices across the stated interval.

## A bias on any one patch that works on an entire frequency band

**Theorem.** For any \(k_+>0\) and any nonempty open wall patch \(U\), there exist a smooth nonpositive profile \(v\) supported in \(U\), a width \(\eta>0\), and \(t_0>0\) with the following property. For each \(0<t<t_0\), use the enclosures with
\[
                       a=v-\eta,\qquad b=v+\eta .
\]
Every prescribed single traveling wave identifies all candidates in this layer simultaneously for \(0<k\le k_+\). Off \(U\) the whole symmetric collar of normal displacements \([-\eta t,\eta t]\) is permitted. The profile and widths depend only on the known reference, patch and frequency bound.

To choose \(v\), take all reference eigenspaces with eigenvalues at most \(k_+^2\). On each of them use its own Hadamard matrix. Start with any nonzero smooth nonpositive bump supported in \(U\). If some matrix \(Q_v\) has a repeated eigenvalue, let \(W\) be its eigenspace in the corresponding reference cluster. At some point \(x\in U\), the projection of the conormal vector \(p(x)\) to \(W\) is nonzero. Otherwise every eigenfunction represented by \(W\) would have zero Cauchy data on \(U\). The projected matrix \(p(x)p(x)^T\) has rank one on \(W\), so it has at least two distinct eigenvalues there. Choose a nonnegative bump \(\psi\) of unit surface integral concentrated near \(x\) inside \(U\). The compression of \(Q_{-\psi}\) to \(W\) is as close as desired to this rank-one matrix, so it too has at least two distinct eigenvalues. For sufficiently small \(h>0\), changing \(v\) to \(v-h\psi\) splits the chosen group. Indeed the first-order splittings of a real symmetric matrix at a repeated eigenvalue are the eigenvalues of the compressed perturbation. All gaps already present in each of the finitely many matrices survive by continuity. The total number of distinct eigenvalues, counted separately in each matrix, thus increases. After finitely many such changes all the target matrices have simple spectrum.

Now choose \(\eta>0\) small enough that in every cluster of dimension \(m\),
\[
             \mu_{i+1}(Q_{v+\eta})>\mu_i(Q_{v-\eta})
                     \qquad(1\le i<m).
\]
This is possible by the simple gaps and continuity of ordered matrix eigenvalues. One may also choose \(\eta<\max |v|/2\) to retain a required indentation on part of \(U\). The shape expansions give \(\lambda_{j+1}(H_t^b)>\lambda_j(H_t^a)\) at adjacent indices in each target cluster for all sufficiently small \(t>0\). Between distinct reference levels this same inequality follows from the fixed spectral gap. The first reference level above the band also stays above the band in the outer enclosure, by continuity. Therefore the intervals \((\lambda_j(H_t^b),\lambda_j(H_t^a)]\) that can meet the band are pairwise disjoint. Every energy in the band has bracketed count at most one, including the moving endpoint eigenvalues themselves. The volume bound excludes layer chambers uniformly. When there are no target clusters the first outer level already exceeds the band and the same conclusion follows.

## A square where both counts are needed

Take the reference square centered at the origin with side \(\pi\). Given any integer upper energy \(N\ge2\), choose \(\eta=1/(2N)\). Use centered inner and outer rectangles whose side lengths are respectively
\[
 \pi\big(1+(1-\eta)t,\ 1-(1+\eta)t\big),\qquad
 \pi\big(1+(1+\eta)t,\ 1-(1-\eta)t\big).
\]
For every \(0<t\le1/(100N)\), every traveling plane wave identifies every solid enclosed by the outer rectangle whose wall misses the inner one, throughout \(0<k^2\le N\). The right and left sides extend beyond the original square and the top and bottom sides recede. This example only needs the finite domain comparison, which also covers the corners.

For each ordered representation \(D=p^2+q^2\), \(p,q\ge1\), the two first derivatives of its separated eigenvalue are \(2(q^2-p^2+\eta D)\) on the inner rectangle and \(2(q^2-p^2-\eta D)\) on the outer. For example, at \(N=D=65\) the four representations are \((1,8),(8,1),(4,7),(7,4)\). On both rectangles two cluster eigenvalues lie on each side of 65. Subtracting the counts excludes a collision although either enclosure alone leaves two modes on its relevant side.

For the uniform bound, each side factor \(1+x\) has \(\lvert x\rvert\le5t/4\). For \(\lvert x\rvert\le1/10\),
\[
 \lvert(1+x)^{-2}-1\rvert\le3\lvert x\rvert,\qquad
 \lvert(1+x)^{-2}-1+2x\rvert\le 10 x^2 .
\]
The first estimate puts every separated mode between \(D(1-15t/4)\) and \(D(1+15t/4)\). Levels \(D\ge N+1\) therefore stay above \(N\), and for \(D\le N\) the two endpoint energies stay within \(15/400\) of their own integer \(D\). Different integers have disjoint brackets. At a single \(D\le N\) the second estimate bounds each remainder by \(10N(5t/4)^2<t/4\). As \(2\eta D\le1\), the bracket for a label \((p,q)\) is within \(5t/4\) of \(D+2t(D-2p^2)\). For distinct labels at this same \(D\), the centers differ by at least \(4t\). Thus the brackets of all separated modes that meet the band are pairwise disjoint. Each mode individually decreases when the inner rectangle expands to the outer one. Subtracting their below-threshold counts therefore gives at most one at any energy. The layer area is exactly \(4\pi^2\eta t=2\pi^2 t/N\). Its product with \(N\) is less than one under the stated bound, so planar Faber–Krahn puts even the first layer eigenvalue above the band.

## Exact resonant chambers in a symmetric collar

Take \(H=B_R(0)\) and any multiply resonant Dirichlet level \(k_0^2\) of \(H\). For \(0<t<R/3\) put \(D_\pm=B_R(\pm te_1)\), and define the two closed crescents
\[
       K_+=\overline{D_-}\setminus D_+,\qquad
       K_-=\overline{D_+}\setminus D_-.
\]
Each is the closure of its open material difference. At a point shared by the two spheres transversality supplies an open wedge of each material approaching the point. The open crescent is connected as well. On each line parallel to \(e_1\) over a transverse coordinate \(y\) with \(\lvert y\rvert<R\), its section is a nonempty interval with continuously varying endpoints, and its interval midpoints form a connected section. Each solid has connected exterior, since for example \(\mathbb R^n\setminus K_+=D_+\cup(\mathbb R^n\setminus\overline{D_-})\) is a union of intersecting connected open sets. Both walls lie within distance \(t\) of \(\partial H\) and both solids miss \(B_{R-t}(0)\).

The joint fluid is the disjoint union of the overlap lens \(D_+\cap D_-\) and the exterior \(G\) of \(\overline{D_+}\cup\overline{D_-}\). This exterior is connected because the union is star-shaped about zero, so every exterior point has an outward radial path to a common large sphere. Also \(\mathbb R^n\setminus\overline G=D_+\cup D_-\). At an intersection of the spheres there is an exterior wedge by transversality, and every remaining boundary point of the closed union is approached by exterior points. Consequently
\[
   (\mathbb R^n\setminus K_+)\setminus\overline G=D_+,\qquad
   (\mathbb R^n\setminus K_-)\setminus\overline G=D_- .
\]
Both oriented chambers therefore have the entire reference eigenspace multiplicity at the exact frequency. They contain a common open core. Even if one demands strictness at both ends, the enclosing balls \(B_{R-2t}\) and \(B_{R+2t}\) bracket every index of that multiplicity strictly, by ball scaling. Thus the simultaneous two-chamber spectral conditions are realizable at every collar thickness. This argument concerns the chamber spectra. Whether the far fields of a pair agree requires the physical field to meet additional conditions.

For the role of occupancy more generally, suppose \(\lambda_3(O\setminus\overline P)>k^2\). Call a candidate filled if \(P\) is material and hollow if \(P\) is fluid. Its boundary misses \(P\), so these are the two possibilities. Every discrepancy component on a matching side must contain \(P\), hence there is at most one on that side. A filled candidate has none, so it contains every matching rival. This distinguishes all pairs of filled candidates. If both are hollow, a nested pair is also distinguished, since the sole possible discrepancy is then inside the larger material and misses \(P\). Two distinct matching hollow candidates would need two nonnested material differences and exactly one core-containing chamber on each side, as in the geometric construction.

The mixed case admits an exact geometric resonance as well. Take a small closed ball \(A\) externally tangent to \(\overline{B_R}\) and compare \(A\) to \(A\cup\overline{B_R}\). Both solids are regular closed and connected. The joint exterior is connected by radial escape from the tangency point, a star center of the union. Their two walls fit in an arbitrarily thin two-sided collar by shrinking \(A\). The chamber in the exterior of \(A\) is exactly \(B_R\). The smaller candidate is hollow and the larger one is filled. This gives the same obstruction to counting in the nested mixed case.
