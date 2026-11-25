# Inward tests for a smooth compulsory soft room of full quadrature rank

Fix one complex column from one traveling plane wave. In the sound-soft problem, let \(G\) be a bounded smooth recovered compulsory room. The complete room is a realized solid, with the other rooms held fixed. Every *proper* local filling is nonempty and has closure compactly contained in \(G\): same-sided exposed contact with the fully filled generator would propagate around its boundary. Write \(q\) for the outgoing partial far field, normalized to make a compact source \(f\) give \(q(\theta)=\int e^{-ik\theta\cdot x}f(x)\,dx\). The outgoing partial field is known on the connected exterior of \(\bar G\). A proper filling would provide its analytic continuation throughout the exterior of the local solid. These inputs apply with any number of other rooms. [Separate partial field](room-dirichlet-to-far.md) · [Room separation](soft-room-real-phase-reconstruction.md)

## 1. A sharp whole-collar test using every Herglotz moment

Set \(O_t=\{x\in G:\operatorname{dist}(x,\partial G)>t\}\), and \(H_g(x)=\int_{S^{n-1}}e^{ik\theta\cdot x} g(\theta)\,d\theta\). For a partial pattern \(Q\), put

\[
   P_t(Q)=\sup_{g\ne0}
       \frac{\left|\int\overline{g(\theta)}Q(\theta)\,d\theta\right|}
            {\|H_g\|_{L^2(O_t)}} .
\]

Use nonempty inner erosions, where the denominator is nonzero by analyticity and injectivity of the Fourier transform. Finiteness is **equivalent** to \(Q\) being produced by an \(L^2\) source on \(O_t\), extended by zero elsewhere. The forward estimate is Cauchy–Schwarz; in reverse, the bounded functional on the range of the Herglotz restriction has a Riesz representer in its \(L^2(O_t)\) closure. Its norm is the least source norm.

For finite computation take any complete orthonormal spherical harmonic basis \(Y_a\). Put \(h_a=H_{Y_a}\), \(M_{ab}=\int_{O_t}\overline{h_a}h_b\), and \(b_a=\int\overline{Y_a}Q\), with indices through a growing finite cutoff. The positive Gram matrices are invertible, and \(b^*M^{-1}b\) increases to \(P_t(Q)^2\). This is an exact-data limiting test; inversion at high order need not be well conditioned.

The two real quadrature patterns are \(Q_1=(q(\theta)+\overline{q(-\theta)})/2\) and \(Q_2=(q(\theta)-\overline{q(-\theta)})/(2i)\). With their finite coefficient columns in \(B\), the real matrix \(\Re(B^*M^{-1}B)\) gives the whole finite-test quadratic form on the real phase coefficients. The ordinary real radiation rank measures whether any quadrature is *zero*. The localized norms also distinguish finite nonzero costs from divergence. If every real unit combination diverges, the smallest matrix eigenvalue tends to infinity: otherwise a convergent subsequence of minimizing unit vectors would produce simultaneous boundedness at every finite cutoff by monotonicity.

For the full \(q\), the following are equivalent:

1. \(P_t(q)<\infty\) for some \(t>0\).
2. The exterior outgoing partial field has a single-valued Helmholtz extension through a full inward collar of \(\partial G\).
3. Some smooth compactly supported source inside \(G\) produces \(q\).

An \(L^2(O_t)\) source gives an analytic field across the outer wall, agreeing by Rellich on the exterior. Conversely, with a collar extension, cut the extended outgoing field off smoothly to zero deeper inside \(G\). Its compact Helmholtz image is smooth and supported on an inner collar at positive distance from the wall; its outgoing far field has the required normalization and sign. This also gives quantitative clearance: a realized proper local solid \(L\) satisfies \(P_t(q)<\infty\) for every \(0<t<\operatorname{dist}(\bar L,\partial G)\). Take the cutoff transition inside \(O_t\) surrounding \(\bar L\). Thus if all inward costs diverge, \(G\) is necessarily wholly filled. With many rooms the test operates on their separate patterns independently, without knowledge of which other fillings generated the column.

**What worked.** The criterion is exact for whether the partial source can be pushed strictly inside a nonconvex room. It also detects the obstruction for real source rank two. **Limit.** A source that can be pushed inward need not satisfy the physical Dirichlet condition on the edge of its support.

## 2. Physical full-rank examples invisible to convex support bounds

In dimension two choose a fixed radius \(a\) so large that the disk \(B_{a/2}\) already has any prescribed number of Dirichlet eigenvalues strictly below \(k^2\). The disk field has connected nonzero exterior; sufficiently small Hausdorff perturbations among connected planar solids preserve this property at the prescribed \(k,d\). Thus every such true solid is exactly its own single recovered room. [Connected-exterior perturbation theorem](planar-hausdorff-nonzero.md)

Begin with a small analytic radial perturbation

\[
              r=a(1+\epsilon\cos N\theta).
\]

Choose \(\epsilon>0\) within the Hausdorff neighborhood and then choose \(N\) so large that \(\epsilon N^2>1\). At a radial minimum the signed-curvature numerator \(r^2+2(r')^2-rr''\) is strictly negative, so an open subarc lies strictly inside its convex hull. Inside that subarc insert a small nonzero smooth radial bump of compact support, preserving positive radius, the Hausdorff neighborhood and confinement of all modified points strictly inside the convex hull. One can arrange this particularly directly with an inward bump supported away from the ends of a locally concave arc, in the interior of the hull of finitely many untouched points. At an end of the support a flat positive bump is nonanalytic. The resulting \(G\) contains \(B_{a/2}\) for sufficiently small perturbations.

No real quadrature of the exterior physical total extends through that nonanalytic point: it would give a nonzero real analytic planar Helmholtz function vanishing on the smooth true curve there. Its zero set at a zero of any finite order consists of finitely many analytic arcs with distinct tangent lines, by the planar analytic nodal expansion. A \(C^1\) wall in that set follows the unique arc of its tangent line and is analytic. A real phase identically zero in the exterior is excluded by the traveling incident wave. The outgoing potential of the real part of a source differs from the real part of its outgoing potential by an entire homogeneous field: their right sides are identical as distributions. The same applies to either quadrature and any real rotation. Consequently every real unit combination has infinite \(P_t\) for every \(t>0\). In particular these patterns have real quadrature rank two, and the finite Gram matrices' smaller eigenvalue diverges at every fixed erosion.

Nevertheless the least convex carrier is **strictly inside the convex hull in every direction**. All points of \(\partial G\cap\partial\operatorname{conv}\bar G\) lie in analytic wall patches. The exterior solution has a two-sided Helmholtz extension at each such point by analytic elliptic boundary regularity for homogeneous Dirichlet data. Across compact subsets of those patches these germs agree, using the normal collar from the same physical exterior. The rest of the compact nonanalytic support is separated from the hull boundary. Hence the partial field extends through every point in a uniform inner strip of \(\operatorname{conv}\bar G\) that lies in the solid. To see uniformity directly, any sequence of solid points approaching the hull boundary accumulates on that compact analytic wall intersection and eventually lies in the fixed extension collar. Taking a sufficiently small concentric homothetic shrink of the convex hull about an interior point, its exterior therefore supports the continued outgoing field. Every directional support abscissa has a strict deficit compared with \(G\). The nonconvex inward test still excludes every partial filling at this arbitrarily high room index.

**What worked.** The inward Herglotz moments detect a reentrant nonanalytic patch that no convex-hull contact test sees. The examples are actual one-plane-wave data. **Limit.** Their underlying shape uniqueness also follows from geometric nonanalyticity and exterior containment; the new result supplies the intrinsic far-field test and separates it from convex or rank-one tests.

## 3. Cross the outer wall once to test analytic data

Suppose the physical total germ on the exposed outer side of a smooth compulsory room continues across an outer wall point \(z\) with nonzero complex conormal. Consider the following conditional construction. On the assumption of a proper filling, the entire outer collar is physically free. Cross the zero wall at \(z\) using its known analytic germ, and enter the inner side along a short normal segment, whose punctured part has nonzero total value. Then continue the full germ in \(G\) along paths on which its value remains nonzero. Equivalently begin with arbitrarily small positive normal offsets from \(z\): a smaller rival must leave a collar but the construction need not know its width. Any sufficiently short regular normal starter gives the same interior branch component.

Every continued path must be in the true free exterior of a proper candidate. The initial segment agrees for a small positive distance by its actual clearance, and a first hit subsequently would give the zero Dirichlet value. Analytic continuation within that exterior agrees with its physical germ. Conversely every path in the physical nonzero component containing the starter supplies such continuation. Thus under the assumption, each maximal reached component \(A_s\subset G\) is an **actual bounded physical nonzero component**. Its branch is single-valued, has bounded value and bounded gradient, and the real and imaginary parts \(u_s,v_s\) are independent elements of \(H^1_0(A_s)\) satisfying the Helmholtz eigen-equation there. At the boundary of \(A_s\) they vanish continuously by the true physical conditions, the outer zero wall and the component definition. Truncations of each real phase prove the asserted Dirichlet membership even for rough \(A_s\). A failed condition on even one measured inward chamber excludes partial filling. In addition, the complement in \(G\) of the closures of the reached chambers must leave nonempty open space for the compulsory solid. A branch approaching a singularity with unbounded values immediately fails the boundedness test.

Choose distinct reached components; overlapping branches with conflicting values would already exclude a proper filling. For any finite collection of these chambers one has the stronger measured index requirement

\[
                 \sum_s N_{A_s}^{\le}(k^2)\ \le\ N_G^<(k^2).
\]

Indeed the Dirichlet eigenspaces at and below \(k^2\) in the disjoint \(A_s\), zero-extended to \(G\), form a nonpositive space for the shifted quadratic form. Projection onto the strict lower \(G\) eigenspace is injective: an element of its kernel would be a global threshold eigenfunction of \(G\) that vanishes on the open proper solid. Unique continuation makes it zero. Each \(A_s\) must individually have threshold multiplicity at least two and at least one lower eigenvalue. This version tests *measured conditional chambers* instead of assuming that any real quadrature extends through the entire room.

For example when \(G\) is any planar disk, the physical total continues on the entire punctured plane. In the punctured interior there are no real zero arcs. The angular-fiber argument forces an arc's radius to be constant. A second entire zero circle is impossible, since any angular order \(m>ka\) gives a nonzero radial mode (by the incident coefficient) that cannot have two zeros at radii at most \(a\), by coercivity of its regular two-end interval form. Real analytic continuation around a putative circular arc gives the whole zero circle. Thus the punctured interior nonzero set is the disk minus a locally discrete subset and its center; it is connected and dense. Starting across any regular outer conormal reaches that whole set. No open place for a proper solid remains. At frequencies away from the disk Dirichlet spectrum both real source quadratures are independent; these frequencies have arbitrarily high index by scaling. Meanwhile its partial field is analytic off the center, so every erosion of positive inradius has finite first-stage Picard norm. [Disk angular-fiber proof](soft-disk-angular-fibers.md) · [Real radiation rank](room-quadrature-rank.md)

**What worked.** The first and second tests have distinct physical success mechanisms. On the analytic disk the second test identifies full occupation when ordinary all-collar source localization allows inward sweeping. **Limit.** Termination at an analytic continuation obstruction alone does not exclude a proper solid: a bounded physical field may cease to continue at a genuine nonanalytic wall.

### Conditional subdivision and additional rank cost

Choose finitely many of the reached chambers, each launched from an exposed regular conormal box whose outer half belongs to the original \(R\). The regularization \(R'=\operatorname{int}\overline{R\cup\bigcup_s A_s}\) is connected: across each starting wall patch, the inner nonzero collar reaches the outer one after regularization. Under any proper filling it is a common regular open exterior with the same physical total on it. Test existence of a \(W^{2,p}_{\rm loc}\) lift for \(p>n\) as in the all-dimensional room-source construction; a genuine proper candidate supplies it. The old open rooms outside \(G\) are unchanged. The rest of \(G\setminus\bar R'\) splits into new interior rooms. In computing the original and subdivided partial patterns use the same lift on \(R'\), which is also a lift on \(R\). The Helmholtz image of this lift vanishes almost everywhere on \(R'\) and on its frontier under the physical hypothesis, by the Sobolev locality argument. Restriction to \(G\) therefore shows that its original \(q\) is the sum of the child patterns. A child with nonzero pattern requires a different solid component in every proper candidate. [Source localization with arbitrary regular open frontiers](mixed-all-dimensional-source-rooms.md)

For different children the spaces spanned by their real-source quadrature patterns are linearly independent as subspaces. Indeed any vanishing finite sum of linear combinations gives a total outgoing potential zero on \(R'\); restriction of this total to one room and zero extension there produces a compact \(W^{2,p}\) function whose Helmholtz image is just that room's corresponding source combination. Its pattern must vanish in that room separately. There are only finitely many active children under the hypothesis of a physical partial filling. Inactive children in the complex sense have both real-source patterns zero: vanishing of the outgoing far field of a compact complex source implies the real and imaginary source patterns vanish separately, by Fourier conjugation at antipodal directions. Consequently a parent's null real phases are exactly the intersection of its children's null real phases.

Each rank-one compulsory child forces a real nonzero Dirichlet eigenfunction at \(k^2\) **on each of its actual solid constituents**. The proof applies even for the conditional open set \(R'\): for its zero-pattern real source, the outgoing volume potential vanishes on \(R'\). Its addition to the chosen real-phase lift gives a genuine regular solution in the child, matching all the physical jets on its frontier. The zero-jet gluing lemma in the all-dimensional source argument extends this solution across the child, keeping the original field in the other rooms. The resulting function solves Helmholtz throughout the exterior with that child's solids removed. Unique continuation in the original physical exterior identifies the scalar solution with the original quadrature, including its zero Dirichlet traces on the deleted solids. It cannot vanish identically inside any such solid.

If the parent has real rank two, this gives an additional strict spectral budget:

\[
   N_G^<(k^2)\ \ge\
      \sum_s\bigl(N_{A_s}^<(k^2)+2\bigr)
                 +\#\{\text{rank-one compulsory children}\}.
\]

For each indicated child retain one actual solid and one nonzero real Dirichlet threshold mode there. On each measured \(A_s\) retain all lower eigenfunctions and the two *physical* threshold phases. The disjoint zero extensions give a nonpositive trial space. A vector in the kernel of strict lower projection would be a global \(k^2\) eigenfunction on \(G\); its shifted form is zero, so all its lower-mode coefficients vanish. On any one selected \(A_s\) it is either zero, forcing the global function to vanish, or equals a nonzero physical real quadrature. Since the proper solid lies compactly inside \(G\), its connected-exterior constituents can be bypassed along disjoint exterior collars, so the fluid \(G\setminus\bar L\) is connected. Unique continuation makes the global eigenfunction equal that same physical real quadrature on this whole fluid, in particular an entire inner collar of the boundary. Joining it there to the original exterior quadrature gives regular continuation through the parent room, which makes the corresponding real parent source nonradiating by the same patch identity. This contradicts rank two. Thus strict lower projection is injective. This bound needs at least one measured inward chamber. More lower solid modes can be included whenever a further geometric test guarantees them.

## 4. A finite harmonic check of the source norm

As a test of the normalization, let \(O_t\) instead be the unit disk at \(k=1\) and take a unit monopole at radius \(\rho\). With common angular normalization dropped, the finite squared cost is

\[
 \sum_{m=0}^N (2-{\bf1}_{m=0})
     \frac{J_m(\rho)^2}{[J_m(1)^2-J_{m-1}(1)J_{m+1}(1)]/2} .
\]

The denominator is the radial integral of \(J_m(r)^2r\). The power series through index 18 yielded these squared costs.

| \(\rho\) | \(N=4\) | \(N=12\) | \(N=24\) | \(N=40\) |
|---:|---:|---:|---:|---:|
|0.8|19.691|28.580|29.111|29.115|
|1.0|55.588|357.981|1292.775|3435.830|
|1.2|157.583|10912.069|1860394.884|1088621379.107|

The exact large-order behavior of a summand is proportional to \(m\rho^{2m}\). An interior source can be swept to a smooth density in the disk, a boundary monopole fails the \(L^2\) support test already at equality, and an exterior monopole gives exponential divergence. These monopoles test the analytic computation alone and are separate from the physical examples above.
