# A test using the two measured patterns alone

In the plane fix $k>0$, an enclosing radius $R/k$, and an upper bound $m$ on the number of connected material components of the true obstacle $D$. Use sound-soft obstacles with $C^2$ boundary and connected exterior. Scale positions by $k$, with the given center as origin, so $D\subset\overline B_R$ and the wavenumber is one. Translate the incident and observation phases accordingly. Take two distinct incident directions $d_1,d_2$ chosen in advance and write $F_1,F_2$ for their full complex far fields in these coordinates. Set
$$
  2\tau=|d_2-d_1|,\qquad
  G_0=\frac{F_1+F_2}{2},\qquad
  G_1=\frac{F_2-F_1}{2i\tau}.
$$

**Theorem 1.** There is a number $\epsilon(R,m)>0$ such that
$$
        \min_{|A|^2+|B|^2=1}\|A G_0+B G_1\|_{L^2(S^1)}
                                      <\epsilon(R,m)               \tag{1}
$$
implies that the two patterns determine $D$ against **every** admissible competitor. There is no size or component bound on the competitor, no lower bound on gaps or regularity radii of $D$, and no angle restriction, including at opposite incidence. The minimum uses complex coefficients. Its square is the smaller eigenvalue of the two-by-two Gram matrix of $G_0,G_1$.

Thus any counterexample under these bounds must scatter **every** normalized combination by a uniformly positive amount. The division by $2\tau$ is essential to this formulation as the directions approach each other. The threshold is qualitative. The theorem requires no prior knowledge of candidate walls and no choice of a second direction after measurement.

There is a direct compactness statement behind (1). Set $e=(d_2-d_1)/(2\tau)$ and $c=(d_1+d_2)/2$. The incident field for the combination is
$$
      P(x)=e^{ic\cdot x}\left(A\cos(\tau e\cdot x)
                    + B\frac{\sin(\tau e\cdot x)}{\tau}\right).     \tag{2}
$$
Let $b_D(P)$ be the infimum of the $H^1$ norms of functions in $H^1_0(B_{R+1})$ equal to $P$ almost everywhere on $D$.

**Theorem 2.** If $D_j$ obey the reference bounds above, the pairs and coefficients may vary, and
$$
                     \|F_{D_j}(P_j)\|_{L^2(S^1)}\to0,
$$
then $b_{D_j}(P_j)\to0$. The converse holds even without the component bound. Here $F_{D_j}(P_j)$ denotes the far field for (2).

The converse follows from [the uniform exterior estimate](uniqueness-near-parallel-planes.md#2-a-uniform-estimate-for-obstacles-with-small-incident-data) and representation on a fixed circle. The forward implication and [Theorem 2 of the parallel-plane argument](uniqueness-near-parallel-planes.md#1-a-more-general-sufficient-condition) prove Theorem 1 by contradiction. We prove the forward implication below.

## 1. Limits from the unbounded exterior

Pass to subsequences freely. It suffices to obtain the conclusion on a further subsequence of every subsequence. Take convergence of $e_j,c_j,\tau_j,A_j,B_j$. The incident fields tend smoothly on compact sets to a nonzero $P$ of form (2), interpreting the sine quotient as $e\cdot x$ at $\tau=0$. The zeros of $P$ form a locally finite union of parallel lines, possibly empty. Write $U_j$ for the total fields for (2).

First, $U_j\to P$ smoothly on compact subsets outside a sufficiently large circle. Indeed [the exterior estimate (2) for complex incidence](counting-directions-at-one-point.md#1-the-estimates-at-a-point) gives a uniform bound outside that circle for the scattered field for each unit direction and for its first angular derivative by Cauchy's formula in a fixed complex neighborhood of the unit circle. The angle divided by its chord is at most $\pi/2$. Thus (2), including its divided difference, gives a bounded scattered field there. Interior estimates give subsequential smooth convergence. Representation on a fixed larger circle passes both radiation and the far field to the limit. By the hypothesis and Rellich's lemma the limiting correction is zero.

Pass to Hausdorff convergence of $D_j$ to a compact set $K$. Let $E$ be the unbounded component of $\mathbb C\setminus K$. Then
$$
                         U_j\longrightarrow P
                    \quad\text{locally smoothly on }E.             \tag{3}
$$
Indeed choose two constant phases, independent modulo $\pi$, such that the corresponding rotated real parts of $P$ are nonzero functions. Apply the [sequential doubling estimate and propagation on compact sets](planar-doubling-along-fluid-paths.md) to these two real parts of $U_j$. Their limit already known far out determines the continuation in $E$. We use in particular a constant $C$ for each such real part $v_j$ so that
$$
                 \sup_{B(z,2r)} |v_j|\le C\sup_{B(z,r)} |v_j|
              \quad\text{if } B(z,4r)\subset B_L\setminus D_j,    \tag{4}
$$
for any fixed sufficiently large $L$. Constants can depend on the extracted sequence. Equation (3) by itself gives no boundary trace when narrow channels disappear.

## 2. Circular coordinates for the changing exteriors

Use [Koebe's theorem for finitely connected domains, recalled in Younsi, Section 1](https://www.math.stonybrook.edu/~bishop/classes/math536.S24/Younsi_KoebeConj_2016.pdf#page=2). Map $\mathbb C\setminus D_j$ conformally onto the exterior $O_j$ of at most $m$ disjoint closed disks by $g_j$ normalized at infinity to $g_j(z)=z+O(1/z)$. A Möbius transformation gives this normalization. Point holes can also be allowed. Let $f_j=g_j^{-1}$. The following uses the [area, quarter and distortion theorems, Theorems 6.2, 6.5 and 6.7](https://www.ma.imperial.ac.uk/~dcheragh/Teaching/2016-F-GCA/2016-F-GCA-Ch6.pdf).

For $S=\max(1,R)$, apply the area theorem to $g_j(Sz)/S=z+\sum_{l\ge1}a_l z^{-l}$. Since $\sum l|a_l|^2\le1$, Cauchy–Schwarz on $|z|=2$ gives $|g_j|\le3S$ on the physical circle of radius $2S$. Thus the omitted disks are in $\overline B_{3S}$. The same estimate on larger circles bounds $g_j$ on bounded parts of its domain, since the exterior of each enclosing circle maps to the unbounded side of its image. Apply the argument also to $f_j$ starting at $3S$. Both maps are uniformly bounded on bounded parts of their domains.

Extract limits of the centers and radii of the finitely many disks, allowing tangencies and zero radii. Denote the unbounded component of the complement of the limiting closed disks by $O$. Then, after extraction,
$$
               f_j\to f:O\to E,\qquad g_j\to g:E\to O
$$
locally smoothly, with $f,g$ inverse conformal maps. Here are details. Compact subsets of each open domain eventually belong to the respective varying domains. The local bounds give normal families and the Laurent normalization at infinity persists by integrating on large circles. The limit of $f_j$ omits $K$ by Hurwitz applied to $f_j-z_j$ for any $z_j\in D_j$ converging to a given point of $K$. Thus $f(O)\subset E$ by connectedness and the normalization. The same argument gives $g(E)\subset O$. Local convergence now permits composition, giving the inverse identities.

The energy of $f$ on bounded portions of $O$ is finite by the area formula and the bounded image there. On a neighborhood of the limiting disks also take a weak limit of the finite measures
$$
                   {\bf1}_{O_j}|f_j'|^2\,d{\rm area}.              \tag{5}
$$
For instance restrict to a fixed closed disk of radius $10S$, using the area bound there. Away from the finitely many tangencies and point disks, $\partial O$ consists locally of single circular arcs. The next step proves zero trace of $P\circ f$ along those arcs except possibly at finitely many more points.

## 3. The trace on a circular arc

Fix a regular point of a limiting circular boundary arc. Require that the limit of (5) has mass less than a small threshold there, depending only on the common physical image bound. Only finitely many points are excluded by this requirement. Some small closed neighborhood then has mass below the threshold, also for (5) for all large $j$ by weak convergence.

Use upper half-disk coordinates near the point. For disks with center $a_j$ and radius $r_j$ tending to $r>0$ take
$$
             \Phi_j(z)=a_j+r_j\exp(i\theta_0-iz)
$$
on a small fixed half-disk centered at zero, choosing the angle at the limiting point. The charts converge smoothly to $\Phi$. The diameter maps to the corresponding circle, and the upper side is free since no other disk meets the chart. Put $h_j=f_j\circ\Phi_j$ and $u_j=v_j\circ h_j$ for each real part in (4). Then
$$
       \Delta u_j+|h_j'|^2 u_j=0,\qquad u_j=0\text{ on the diameter}.
                                                                    \tag{6}
$$
For each $j$ the trace is continuous there. Every cluster point in physical coordinates approaching the diameter lies on the actual obstacle boundary, by boundedness and the inverse map. The Dirichlet integral is locally finite up to the diameter by conformal invariance. The physical image of the half-disk has area below the chosen threshold by (5).

**Polynomial bound away from the diameter.** On a smaller half-disk there are constants $C,p>0$ independent of $j$ with
$$
                         |u_j(x+iy)|\le C y^{-p}.                 \tag{7}
$$
Descend from a small fixed height over a shorter horizontal interval in steps from $y$ to $(1-\beta)y$ for small fixed $\beta>0$. The disk of radius $y/2$ about the current coordinate lies in the original chart. The quarter theorem gives a physical disk of radius $y|h'_j|/8$ in its image. Use $r=y|h'_j|/128$ at that physical center in (4). Distortion bounds the change in modulus of $h'_j$ along the step by factors between $1/2$ and $3/2$ for $\beta$ sufficiently small. The physical center moves by at most $2\beta y|h'_j|$. Thus the next disk lies in the doubled one if $2\beta\cdot128+3/2<2$. The final step can be shortened. The initial disks have a uniform bound on the fields by (3) since they lie in images of a compact portion of the chart interior where the maps converge. All disks remain in a fixed physical ball. The $O(1+|\log y|)$ uses of (4) give (7).

**Uniform bound up to a shorter diameter.** In a half-disk of radius $b$ centered at zero inside the region of (7), put $d(z)=b-|z|$. Maximize $d^p|u_j|$, including the diameter. At a positive maximum $z_0=x_0+iy_0$ put $d_0=d(z_0)$, $M=|u_j(z_0)|$. Choose a fixed $\eta>0$ so small that $(1-\eta)^{-p}\le2$. Within distance $\eta d_0$ of $z_0$ the modulus is at most $2M$.

Suppose $y_0<\eta d_0/4$. The upper half-disk $Q$ of radius $b_0=\eta d_0/2$ centered at $x_0$ lies in that neighborhood. Let $H$ be harmonic there with boundary values one on the semicircle and zero on the diameter. Then
$$
                    H(z_0)=\frac4\pi\arctan(y_0/b_0)
$$
by taking the argument of $(b_0+z-x_0)/(b_0-z+x_0)$. Write $V=h_j(Q)$ and choose $L$ larger than the diameter of the physical ball containing the chart images. On that ball use the nonnegative potential
$$
          \Psi(w)=\frac1{2\pi}\int_V\log\frac{L}{|w-\zeta|}\,d\zeta .
$$
Here $d\zeta$ is area. We have $-\Delta\Psi=1$ in $V$ and $\sup\Psi\le C_L |V|(1+|\log|V||)$ for small $|V|$, by integrating first inside radius $\sqrt{|V|}$ and then outside. Choose the area threshold to make this bound less than $1/8$. Ordinary Laplace comparison on $Q$ gives
$$
                  \pm u_j\le 2M(H+\Psi\circ h_j).                 \tag{8}
$$
Indeed the negative Laplacian of the right side is $2M|h'_j|^2$, dominating that of both signs of $u_j$. The boundary bounds hold also in the limiting sense at the ends since $u_j$ tends to zero there. At $z_0$ this forces $H(z_0)\ge3/8$, hence $y_0\ge c_0\eta d_0$ for an absolute $c_0>0$. The same lower bound holds if the supposition fails. Now (7) at the maximum bounds $d_0^p M$ independently of $j$, giving the claimed uniform bound on a smaller half-disk up to the diameter.

Finally test (6) with $\xi^2 u_j$ for a cutoff equal to one on a smaller half-disk and zero near the curved edge. One may first truncate $u_j$ away from zero so the test is supported off the diameter, and then pass to the limit by finite energy and integrability of $|h_j'|^2$. This gives
$$
     \int \xi^2|\nabla u_j|^2
        \le 4\int|\nabla\xi|^2 |u_j|^2
                    +2\int \xi^2|h_j'|^2 |u_j|^2 .
$$
The right side is bounded by the uniform bound and image area. Thus the interior limit given by (3) has zero Sobolev trace on a shorter diameter by weak $H^1$ compactness. Using both real parts proves zero trace of $P\circ f$ on the circular arc.

## 4. Returning to the physical obstacles

Take a smooth cutoff $\chi$ equal to one on a neighborhood of $\overline B_R$ and supported in $B_{R+1}$. On $O$ consider
$$
                             W=(\chi P)\circ f .
$$
This is bounded with bounded support and finite Dirichlet integral by conformal invariance. Its trace is zero on the circular arcs by Section 3, since $|W|\le\|\chi\|_\infty |P\circ f|$ and both functions are locally $H^1$ up to each arc.

We have $W\in H^1_0(O)$. First cut off at the finitely many exceptions, including tangencies and point disks. Use cutoffs equal to zero within distance $\rho^2$ of each point, one beyond $\rho$, linear in log distance in between. Their individual squared gradient integrals are $2\pi/|\log\rho|$. Boundedness and finite energy give convergence in $H^1$ as $\rho\downarrow0$. The remaining boundary pieces are smooth with zero trace, so ordinary zero-trace approximation on finitely many local charts gives the claim.

Approximate by compactly supported smooth functions on $O$, with supports in a common bounded disk by a further cutoff. Composition with $g$ gives functions in $C_c^\infty(E)$ supported in a fixed physical ball. Their gradients converge to that of $\chi P$ in $L^2(E)$ by conformal invariance. The zero extensions are Cauchy in $H^1$ by the ball Poincaré inequality. Their limit agrees locally with $\chi P$ in $E$ by the smooth coordinate change there. Thus
$$
                       \mathbf{1}_E\chi P\in H^1(\mathbb R^2)
$$
and it is approximated in that norm by functions in $C_c^\infty(E)$.

Off the zeros of $P$ and where $\chi=1$ near $\overline B_R$, division shows $\mathbf{1}_E\in H^1_{\rm loc}$. Outside $\overline B_R$ it is one. Consequently on every connected component of $\{P\ne0\}$ this indicator is constant almost everywhere, since an $H^1_{\rm loc}$ indicator has zero gradient by differentiating its square. Each such component is unbounded, so the constant is one. The zero lines have measure zero. This proves that **$\chi P$ itself** is approximable in $H^1(\mathbb R^2)$ by functions in $C_c^\infty(E)$. One may keep their supports in $B_{R+1}$ by multiplying by another cutoff equal to one on the support of $\chi$.

Given $\delta>0$, take such an approximant $w$ of error below $\delta$. Its support misses $D_j$ eventually by compactness and Hausdorff convergence. Thus $\chi P_j-w$ agrees with $P_j$ on $D_j$ and
$$
           \limsup_j b_{D_j}(P_j)
                    \le\limsup_j\|\chi P_j-w\|_{H^1}\le\delta .
$$
Let $\delta$ decrease to zero. This proves Theorem 2 and hence Theorem 1. $\square$

**What worked.** Conformal coordinates give polynomial control in the distance to a round boundary. A local comparison absorbs the Helmholtz term by the area of the image, without bounds on the derivatives of the maps. Only finitely many points of large area concentration have to be cut out. No trace convergence at a physical cusp is assumed.

**What did not suffice.** A small far field controls the outer limit, but gives no direct bound in a nearly closed cavity. The argument transfers the trace of the smooth limiting incident wave using the circular coordinates. With unbounded component count the omitted disks could accumulate on a whole set where there are no isolated circular arcs. The proof does not give a threshold independent of component count. The [checks](check_small_scattering_combination.py) concern the divided difference, chart estimates, harmonic comparison and cutoff energy.
