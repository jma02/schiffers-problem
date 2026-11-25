# A reflected component forces a quantitative gap above the first disk doublet

Let \(D_1,D_2\) be disjoint closed planar sound-soft disks of radii \(a_1,a_2>0\), centers \(c_1,c_2\), and center distance \(L>a_1+a_2\). Fix any positive frequency and any incident traveling plane wave. Suppose an admissible \(C^2\) rival \(B\subset D_1\cup D_2\), with any number of components, has the same full complex far pattern. If the material in slot \(i\) differs from \(D_i\), an individual radiating rival component there must meet \(S_i(D_j)\), \(j\ne i\), and have diameter at least \(a_i^2/(L+a_j)\). Here \(S_i\) denotes inversion in the boundary circle of \(D_i\). This holds without a convexity or component-count assumption.

For each changed slot there is the following stronger frequency requirement, with an explicit positive gap:
\[
              k^2\ge \lambda_*+
                     (\lambda_4-\lambda_*)\,\frac{H}{2\lambda_4+H}.
              \tag{1}
\]
Write \(a=a_i,\ j'=j_{1,1}\), the first positive zero of \(J_1\), and \(\lambda_*=(j'/a)^2\), \(\lambda_4=\lambda_4(D_i^\circ)>\lambda_*\). These are the first angular doublet and the next eigenvalue of the disk, counting multiplicities. Set
\[
 \begin{split}
 l&=\frac{a^2}{L+a_j},\qquad u=\frac{a^2}{L-a_j},\qquad
 \eta=\tfrac12\min(l,a-u),\\
 M^2&=\frac{2}{\pi a^2 J_2(j')^2}
       \min_{l-\eta\le r\le u+\eta}J_1(j'r/a)^2,\qquad
 H=\frac{M^2\eta}{2\sqrt2\,a}.
 \end{split}
\]
Here \(0<l\le u<a\), so \(M,H>0\). If \(k^2\) is below (1)'s right side for both slots, the disk pair is identified against **every buried rival**. The admissible frequency band extends strictly beyond \(j_{1,1}/\max(a_1,a_2)\). This test does not settle larger exceptional frequencies or protruding rivals.

## A single component crosses an interior collar

Remove all rival components with zero individual far pattern. The remaining layers give the same physical field and the same Dirichlet traces on the retained components. A changed slot stays changed after this deletion. An unchanged true disk cannot itself be silent since deleting it would contradict its mandatory interior center mark. The retained pieces in a changed slot are full Jordan solids compactly contained in its open disk, by same-side contact propagation. The [reflected partial-pattern identity](reflected-partial-far-fields.md) places the center \(c_i\) and the entire disk \(C=S_i(D_j)\) in a single connected component after filling the bounded holes of \((B\cap D_i)\cup C\cup\{c_i\}\). Also \(c_i\) lies inside retained material. In center coordinates the nearest and farthest distances to \(C\) are \(l,u\) above.

Let \(A\) consist of \(C\) and every retained solid in this slot meeting \(C\). It is connected. The other solids are full Jordan disks separated from \(A\) and one another. Any such solid lying in the unbounded complement of \(A\) is a separate filled component: paths in this complement detour around the other finitely many disjoint solid disks in it using thin exterior collars. Its own outer collar is likewise accessible. Thus \(c_i\) belongs to the filled set of \(A\), and hence to its convex hull. In the direction from the center of \(C\) toward \(c_i\), all of \(C\) falls short of the perpendicular line through \(c_i\) by at least \(l\). Some solid \(K\) meeting \(C\) therefore reaches the closed half-plane beyond this line, proving the diameter lower bound.

Choose a path in \(K\) from a point of \(C\) to that half-plane. Stop the first time its distance to \(C\) is \(\eta\). The initial path image \(Y\subset K\) is a continuum of diameter at least \(\eta\), contained in the collar \(\operatorname{dist}(x,C)\le\eta\). Its radial distances to \(c_i\) belong to \([l-\eta,u+\eta]\), a compact subset of \((0,a)\). At least one of its two Cartesian coordinate projections contains an interval of length \(\eta/\sqrt2\).

## Moving the full disk doublet onto the omitted continuum

Let \(\Omega=D_i^\circ\setminus B\) for the reduced rival. This chamber is connected: detour around the finitely many disjoint compact full Jordan disks inside the open outer disk. Both quadratures of the rival physical field vanish on its boundary, including the outer true circle by exterior agreement. They are linearly independent real Dirichlet eigenfunctions at \(k^2\). Otherwise one real phase vanishes throughout the connected rival exterior, contradicting the oscillating real traveling wave plus a decaying scattered field at infinity. The ground state is simple on the connected chamber. Hence \(\lambda_3(\Omega)\le k^2\). [Planar rank and chamber count](planar-prescribed-wave-index.md)

Put \(\epsilon=\lambda_3(\Omega)-\lambda_*\ge0\), by domain monotonicity. If \(\epsilon\ge\lambda_4-\lambda_*\), (1) follows. Otherwise extend the first three orthonormal chamber eigenfunctions by zero to the full disk. Their span has Rayleigh quotient at most \(\lambda_*+\epsilon\). Its subspace orthogonal in \(L^2(D_i^\circ)\) to the disk ground state has dimension at least two. Project that subspace orthogonally to the full disk's \(\lambda_*\) eigenspace. The projection is injective since every nonzero vector orthogonal to both the disk ground state and this doublet has Rayleigh quotient at least \(\lambda_4\). It is therefore onto the doublet.

In polar coordinates about \(c_i\), take the two real \(L^2\)-normalized disk modes \(e_h\) proportional to \(J_1(j'r/a)\cos\theta\) and \(J_1(j'r/a)\sin\theta\). Their squared sum is at least \(M^2\) on \(Y\); the normalization uses \(\int_0^a J_1(j'r/a)^2r\,dr=a^2J_2(j')^2/2\). Lift each mode by the preceding projection as \(v_h=e_h+b_h\) in the extended chamber span. The error is orthogonal to the ground state and doublet. The Rayleigh bound, energy orthogonality and the \(\lambda_4\) lower bound then give
\[
       \|\nabla b_h\|_2^2
       \le \epsilon+(\lambda_*+\epsilon)\|b_h\|_2^2
       \le \epsilon+
             \frac{\lambda_*+\epsilon}{\lambda_4}\|\nabla b_h\|_2^2 .
\]
Consequently each error energy is at most
\(\epsilon\lambda_4/(\lambda_4-\lambda_*-\epsilon)\).

On \(Y\) one has \(b_h=-e_h\) pointwise by continuity of the zero extensions at the smooth chamber walls. Along almost every chord perpendicular to the chosen projection interval the restrictions of \(b_h\) are absolutely continuous, have zero outer disk trace, and take those values at a point of \(Y\). As the chord has length at most \(2a\), Cauchy–Schwarz bounds the sum of the two squared values there by \(2a\) times the sum of their gradient energies along the chord. Integrating over the interval gives
\[
      H\le\sum_{h=1}^2\|\nabla b_h\|_2^2
        \le\frac{2\epsilon\lambda_4}{\lambda_4-\lambda_*-\epsilon}.
\]
Rearrangement proves (1).

## Smaller opposite source and more than two disks

For two disks both constants \(l,u\) can be improved. Let \(\xi_i\in D_i^\circ\) and \(\xi_j\in D_j^\circ\) be the two bipolar limiting points and \(J_h=[c_h,\xi_h]\) the two center-to-limit segments. Then an emitting component in slot \(i\) meets the segment \(S_i(J_j)\) and reaches the half-plane through \(c_i\) away from \(D_j\). In particular its diameter is at least \(a_i^2/L\). One may use
\[
                    l=\frac{a_i^2}{L},\qquad u=|\xi_i-c_i|
\]
in all the preceding spectral formulas.

Indeed choose coordinates with \(c_i=0,\ c_j=L>0\). One has \(0<\xi_i<a_i<L-a_j<\xi_j<L\), \(S_i(\xi_j)=\xi_i\) and \(S_j(\xi_i)=\xi_j\). Each inversion takes the opposite segment into its own segment and each primary center belongs to its own segment. Hence all marked points lie in \(J_i\cup J_j\), also directly from the [bipolar progressions](../Schiffer_Ansh/scratchpad/two-disks-arbitrary-wall.md). The real paired continuation on the complement of the two segments is single-valued: there is continuation along every path there, and its fundamental group is generated by two meridians taken from the physical exterior which return the original physical germ. For the individual true outgoing layer \(P_j\), subtract the incident and \(P_i\) from that field on a neighborhood of \(D_j\setminus J_j\). This continues \(P_j\) regularly outside \(J_j\). Its ordinary Green representation can therefore be taken on a thin smooth Jordan contour around that segment, enclosing a solid \(V_\delta\Subset D_j^\circ\) tending to \(J_j\). The far pattern of this representation is unchanged and nonzero.

Use \(C_\delta=S_i(V_\delta)\) in the reflected-contour proof. The opposite characteristic may now travel outside the reduced sources, where the two true outgoing layers have their ordinary Green determinations. A positive contour enclosing just a noncentral filled cluster containing \(C_\delta\) would receive the entire nonzero pattern \(p_{D_j}\) from the opposite variable, with zero center winding. Its own-variable contributing rival sources are disjoint from that opposite solid and from \(c_i\). The same finite multipole and separate-source arguments exclude this cluster. The filled set of \(C_\delta\) together with its attached local emitting solids therefore contains \(c_i\). For small \(\delta\), \(C_\delta\) lies strictly on the inward side of the line through the center. Some attached solid reaches the opposite closed half-plane. Finitely many local solids suffice, so along a sequence of shrinking contours the same solid does this and meets the limiting segment \(S_i(J_j)=[a_i^2/L,\xi_i]\). The path and spectral estimates now apply with that segment as \(C\).

There is also an explicit gap of the form (1) in a changed slot of **any fixed finite array of at least two disjoint disks**. Keep the full child disks \(C_j=S_i(D_j)\) for \(j\ne i\). They are pairwise disjoint, compactly inside \(D_i^\circ\), and separated from \(c_i\). Put \(l=\min_j\operatorname{dist}(c_i,C_j)\) and \(u=\max_j\max_{x\in C_j}|x-c_i|\). Choose any \(0<\eta<\min(l,a-u)\) also less than half every pairwise distance between child disks. At least one emitting component \(K\) touching a child \(C_j\) leaves its closed \(\eta\)-neighborhood. Otherwise the groups consisting of each child and its attached emitting solids are disjoint. Each group and its filled set lie entirely inside its own convex closed \(\eta\)-neighborhood, away from the center. The remaining solids are disjoint full Jordan disks and cannot join the center to any group after filling. This contradicts the reflected source condition. Follow \(K\) from \(C_j\) to the first distance \(\eta\) as above. Exactly the same \(M,H,\lambda_*,\lambda_4\) formulas give (1). This extension requires no exposed position of the changed center among the other centers.

## Which components emit, and which marks can separate

For an arbitrary planar disk array and an arbitrary matching rival, a physical component \(K\) emits **if and only if** it contains a measured mark, allowing the closed mark set \(\Sigma\) of finite marks and their limits. All marks are strictly interior to the rival. Deleting a silent component bearing a mark would violate this inclusion. Conversely suppose \(K\cap\Sigma=\varnothing\). Thicken this full Jordan disk slightly to a simply connected neighborhood avoiding all marks and all other components. Reach its fluid collar from infinity in the rival exterior, which avoids \(\Sigma\). The measured total continues along every paired real path in that neighborhood; the monodromy theorem gives a single continuation through \(K\). Subtract the incident and all other physical layers there. The resulting continuation agrees with \(P_K\) on the connected outer collar and extends it as an entire outgoing wave, so it is zero. The same proof applies to a strictly contained power-oval rival, because its extra branch value lies outside the true solid. [Continuation and interior inclusion](disk-array-all-limit-interiors.md) · [Power-oval branch value](power-oval-all-limit-interiors.md)

In a changed slot with \(s\) silent components one also has \(N_{<}(D_i^\circ,k^2)\ge3(s+1)\), counting Dirichlet eigenvalues strictly below \(k^2\). Each silent component supports two independent real interior Dirichlet solutions at \(k^2\), by restricting the exterior total of the rival after its deletion. The original chamber does likewise. Each connected region has a simple ground state, so its first three modes have Rayleigh quotients at most \(k^2\). These \(s+1\) subspaces have disjoint supports after zero extension into the disk and vanish on the open component bearing \(c_i\). Projection to ambient modes strictly below \(k^2\) is injective on their sum: a vector in the kernel would be a \(k^2\)-eigenfunction vanishing on that open component.

For two true disks, order their marks
\[
 x_{i,0}=c_i,\qquad x_{i,n+1}=S_i(x_{j,n}),\qquad x_{i,\infty}=\xi_i .
\]
In each slot this sequence is strictly ordered along the straight segment from its center toward its limiting point. In the coordinates \(c_1=0,\ c_2=L\), the sequences start by respectively increasing and decreasing; the inversions decrease on the opposite real segments, preserving these two strict inequalities inductively. The only new accumulation points are the indicated limiting points. There is one word of each positive length starting in either slot, so these are all the marks there.

Suppose that each emitting component \(K\) contains in its interior the whole interval \(I_K\) between the extreme marks it contains, allowing a singleton interval. This holds, in particular, for convex components and also when each component has connected intersection with the center axis and has this strict interior inclusion along the intervening open intervals. The following assertions hold even if one slot remains its original disk. Let \(G_i\subset\mathbb N_0\) consist of those \(n\) for which \(x_{i,n},x_{i,n+1}\) belong to distinct components. Then
\[
               0\notin G_1\cup G_2,\qquad
               G_i\cap(1+G_j)=\varnothing\quad (i\ne j).
\]
Thus the center and the reflected opposite center must belong to the same emitting component in each slot. Cuts between later marks in one slot cannot coincide with the reflected cuts of the other.

To prove this, remove silent components. The individual partial field \(P_K\) continues single-valuedly to the complement of its own \(I_K\). Within a small Jordan neighborhood of \(K\) free of all other components and marks foreign to \(K\), the complement of \(I_K\) is an annulus. Its generator lies in the ordinary outer collar of \(K\), so the measured total returns around it and is single-valued there. Subtracting the other layers gives the asserted continuation and allows a Green representation on any sufficiently thin smooth capsule around \(I_K\). Singleton intervals use disks. The capsules can all be chosen strictly inside their own solids.

In a changed slot, use those capsules as the emitting source solids in both variables of the reflected-contour identity. The trace on its original circle is zero and its seed has clearance. For an unchanged slot every mark there already belongs to the same component. In each changed slot the union of the direct intervals \(I_K\) from that slot and the inversions \(S_i(I_K)\) from the other slot must be connected. Indeed all pieces are on the real center axis and one contains \(c_i\). Any gap between their compact interval clusters persists for sufficiently thin capsules, which stay in separated thin convex neighborhoods of the distinct clusters. Filling cannot join those neighborhoods. The contour about a noncentral filled component would then have a positive sum of the patterns of its participating direct and reflected capsules, while the circle and regularity at \(c_i\) force that sum to vanish. All their sources are disjoint physically, so this contradicts emission. This is the same [material-only identity](reflected-partial-far-fields.md) applied to the continued Green representations.

Different direct intervals in one slot are mutually disjoint, and all their endpoints are marks. Therefore a direct cut between successive marks leaves the open interval between them uncovered by every direct interval. No reflected interval covers the gap from \(x_{i,0}\) to \(x_{i,1}\). For \(n\ge1\), the reflected intervals miss the open gap between \(x_{i,n}\) and \(x_{i,n+1}\) exactly when \(n-1\) is a cut in the opposite slot. The connectedness just proved excludes both kinds of uncovered gap.
