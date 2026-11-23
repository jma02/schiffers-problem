# Inward hard rivals must amplify bounded sources at the measured frequency

Fix the same \(k>0\), reference \(D\), and prescribed direction sequence
as in [the positive-trace argument](hard-positive-trace.md). All solids
here are bounded, have \(C^2\) boundary and connected exterior, and
have the **known Neumann condition**. A reference or an unrestricted
rival may have multiple solid components and handles but no sealed
exterior cavity. Convex rivals in the corollary are single convex solids.

Take radii \(A<B\) with \(\bar D\) and the common first-column enclosure
strictly inside \(B_A\). For any rival \(K\) let \(R_K^+(k)f\) be the
outgoing solution of \((-\Delta-k^2)v=f\) in \(E_K\) with homogeneous
Neumann condition. Define its localized gain by
\[
 M(K)=\sup_{0\ne f\in L^2(E_K\cap B_A)}
       \frac{\|R_K^+(k)f\|_{L^2(E_K\cap B_B)}}{\|f\|_2},
\]
where \(f=0\) outside \(B_A\). This is finite for each fixed admissible
solid by the outgoing variational inverse. No volume-source measurements
are made. The gain is a property of potential competitors.

**Theorem.** For every finite \(L\), some finite prefix distinguishes
\(D\) from every distinct hard rival with \(M(K)\le L\). Equivalently,
if distinct-from-\(D\) rivals \(K_n\) match the first \(n\) columns, then
\(M(K_n)\to\infty\) at this very \(k\). In particular a finite prefix
identifies **every fixed hard reference against every convex hard rival**
at arbitrary frequency, without a prior bound on the rival's size,
curvature or reach. These are reference-dependent prefix lengths; no
fixed universal number of waves or unrestricted uniqueness is asserted.

## 1. A separated analytic wall and a source at a fixed real frequency

Suppose an infinite subsequence of distinct matching rivals has
\(M(K_n)\le L\). By [containment and the divided normal frame](hard-positive-trace.md),
all sufficiently late rivals are contained in \(\bar D\). They must
change one of its finitely many real-analytic boundary components,
leaving a **uniform empty inner collar** there. Pass to a subsequence
with the same changed component and fix a point \(p\) on it. A small
ball \(B_{4r}(p)\Subset B_A\) is free of **all these rivals**, on both
sides of the outer wall. The source and probe below stay in this ball;
this is where a clearance independent of \(n\) is essential.

Write \(\nu\) for the normal from \(D\) into its fluid. Place a free
point pole at \(y=p+t\nu(p)\in E_D\), \(0<t<r/2\). Choose
\(\chi\in C_c^\infty(B_{3r}(p))\), identically one in \(B_{2r}(p)\).
For the outgoing Neumann Green kernel use the decomposition
\[
 G_{K_n}(x,y)=\chi(x)\Phi_k(x-y)+v_{n,y}(x),\qquad
 v_{n,y}=R_{K_n}^+(k) f_y,\qquad
 f_y=2\nabla\chi\cdot\nabla\Phi_k+(\Delta\chi)\Phi_k .
\]
The signs follow by applying \(-\Delta-k^2\) to the product.
The load is supported in the **same closed annulus** for every \(t,n\);
its \(L^2\) norm is bounded independently of both. The singular term
itself is not being put in an \(L^2\) or \(H^1\) bound. The gain assumption
gives a uniform \(L^2\) bound for \(v_{n,y}\). Since it is homogeneous
in \(B_{2r}(p)\), interior estimates bound
\(|\partial_\nu v_{n,y}(p)|\le C L\) with \(C\) independent of \(t,n\).

Fix \(y\) for the moment. On \(E_D\) the rival plane totals agree with
the true ones for their measured directions. By mixed reciprocity,
the far field of \(G_{K_n}(\cdot,y)\) agrees with that of \(G_D(\cdot,y)\)
in every receiver direction \(-d_j\) with \(j\le n\). The same bounded
sequence \(v_{n,y}\) has a subsequential local smooth limit on
\((E_D\cup B_{2r}(p))\cap B_B\): these are fixed open parts of the
rival fluids, and the smooth source \(f_y\) is fixed. On any sphere
between radii \(A,B\) its Cauchy data converge, so the ordinary
outgoing representation extends the limit to infinity and gives
uniform convergence of its far fields. The cutoff pole contributes
nothing there. The limiting analytic far field agrees at **every**
\(-d_j\), hence on the entire sphere by the aperture assumption (or
the one-angle accumulation argument in 2D). Consequently the limit
equals \(G_D(\cdot,y)-\chi\Phi_k(\cdot-y)\) in \(E_D\), by Rellich and
continuation of their homogeneous difference. This uses no continuity
of the forward problem on a degenerating sequence of unknown domains.

Taking the limit derivative at \(p\) from \(E_D\) gives
\[
             |\partial_{\nu_x}\Phi_k(p-y)|\le C L ,
\]
since \(G_D(\cdot,y)\) has zero Neumann trace there. The left side grows
as a nonzero constant times \(t^{1-N}\), also in dimension two.
The subsequence for each fixed \(y\) was allowed to vary; the bound
was not. Taking \(t\downarrow0\) is impossible. This proves the
theorem for every finite \(L\), and also shows that the offending gains
cannot stay bounded even on the indicated family of smooth annular
loads with uniformly bounded norms along a repeatedly changed wall.

The [disk probe control](hard_trace_control.py) places the pole just
outside radius 2.4 and compares the free radial derivative to the
reflection by a radius-1.2 hard disk. As \(t\) decreases from 0.8 to
0.003125 the reflection stays below 0.077 in modulus, whereas \(t\)
times the total derivative modulus tends numerically to \(1/(2\pi)\).
At \(t=0.8\) replacing the buried disk by the radius-2.4 disk cancels
the free derivative to roundoff. Testing that second cancellation too
near the pole using a fixed angular truncation would be unreliable.

**Worked:** mixed reciprocity uses only the measured plane columns, not
unmeasured point-source data. Separating the free singularity lets
compactness of a bounded *regular* field move a normal derivative to
the wall. **Limit:** exterior far-field flux bounds alone have not
bounded this near-field gain for arbitrary hard obstacles.

## 2. Convex rivals have bounded gain, even when collapsing to a screen

For fixed \(A,B,k\) and \(a<A\), the gains of convex \(C^2\) solids
in \(B_a\) are uniformly bounded. For clarity here is the volume-load
version of the compactness argument in [Ansh Desai's projected-area
analysis, section 1](../Schiffer_Ansh/scratchpad/hard-projected-area.md).
It uses the [exterior relative isoperimetric inequality of Choe, Ghomi
and Ritore](https://doi.org/10.1007/s00526-006-0027-z).

If the gain diverges, normalize outgoing \(v_n\) to have volume
\(L^2(E_{K_n}\cap B_B)\) norm one and loads \(f_n\to0\) in \(L^2\),
supported in \(B_A\). Choose a sphere of fixed radius \(b\in(A,B)\).
Its surrounding annulus is free of load and obstacle, so local
interior estimates bound its Cauchy data smoothly. Green's energy
identity inside this sphere bounds \(\|\nabla v_n\|_2\) there; the
outer conormal term is bounded by these same traces and the inner
Neumann term is zero. Its imaginary part and the outgoing flux identity
give \(k\|v_n^\infty\|_2^2\le\|f_n\|_2\|v_n\|_2\to0\), in the
\(e^{ikr}r^{-(N-1)/2}\) far convention. The outgoing representation
from this sphere supplies smooth bounds on separated exterior annuli.

Extract a Hausdorff limit \(H\) of the compact convex solids. It may
have empty interior. Off \(H\), interior estimates with the vanishing
\(L^2\) loads give subsequential strong local \(L^2\) convergence to
a homogeneous field. Its outgoing continuation from the fixed sphere
has zero far field. Its limit is thus zero throughout the **connected**
complement of \(H\). We do not need to identify a screen boundary
condition when the convex solids flatten.

There is no \(L^2\) mass concentration at \(\partial H\). The exterior
relative isoperimetric inequality, by the coarea inequality and the
usual power substitution, gives a shape-independent bound
\(\|w\|_{2N/(N-2)}\le C_N\|\nabla w\|_2\) when \(N>2\) for compactly
supported exterior functions with **free** trace on the convex wall.
For \(N=2\) it gives
\(\|w\|_4^2\le C\|w\|_2\|\nabla w\|_2\) by application to \(|w|^2\).
Use a fixed cutoff equal to one on \(B_B\), using the fixed-sphere
exterior bounds past \(b\). This gives uniform integrability of
\(|v_n|^2\), up to the varying walls. The limiting convex boundary
has zero \(N\)-volume (for a flat limit use the entire \(H\)). Compact
subsets of a full-dimensional \(H^\circ\) are eventually inside
\(K_n\), by uniform convergence of convex support functions. On the
remaining compact sets away from \(\partial H\) the exterior fields
converge to zero. Sending the volume of the boundary neighborhood
to zero contradicts normalization.

Every candidate for the reference lies in the first-pattern ball,
so choose \(a<A\) to enclose that ball. The gain theorem now excludes
all distinct convex candidates after a single finite prefix, even
strong scatterers or ones initially of unknown size. Convexity is
required of the **rival**, not of the reference. One direction known
to work on a particular reference also distinguishes it from a large
class; this argument instead works for *any* reference without
selecting its directions at random.

**Worked:** the sign of the outgoing energy flux and uniform exterior
Sobolev control avoid nonuniform boundary charts. **Limit:** extending
the convex estimate to a perforated shell would require control of
fluid in its narrow passages; connected exterior alone does not give it.

## 3. A negative control for the gain hypothesis at precisely \(k\)

Choose a ball \(B_s\) with a positive Neumann eigenfrequency exactly
\(k\) (scale a fixed Neumann mode). Surround it by hard annular material
\(s<|x|<s+h\) with one narrow through-opening near a fixed radial ray.
Let the angular width of the opening shrink to zero. Smooth the two
lips in vanishing neighborhoods, removing material, so \(B_s\) stays
fluid and the inner sphere stays exactly Neumann off a shrinking cap.
These are bounded smooth hard solids with connected exterior at **every
finite stage**. A radial cap cut from a spherical shell, with its two
transverse edge corners rounded, gives such solids in every \(N\ge2\).

Choose a fixed smooth volume force supported strictly inside \(B_s\)
with nonzero pairing against the chosen Neumann mode \(\psi\). A
bounded subsequence of outgoing responses in the common large ball
would have bounded \(H^1\) there up to a smaller enclosing sphere,
by the same sphere estimate and real energy identity as above. Its
restrictions to \(B_s\) have a weak \(H^1\) limit. Testing on \(B_s\)
away from the aperture point shows the limiting field solves the
forced **closed-ball** Neumann problem: tests compactly avoiding the
point can be continued by zero into the rest of the fluid because
material still separates their support from it. These tests are dense
in \(H^1(B_s)\); a point has zero \(H^1\) capacity for \(N\ge2\)
(use logarithmic cutoffs in 2D). Testing against \(\bar\psi\) now
forces the pairing of the load with \(\psi\) to be zero, a contradiction.
Thus even at a *prescribed* frequency the localized gain really can
diverge in a bounded family of admissible connected-exterior obstacles.

**Worked:** this is a physical obstruction to a geometry-independent
resolvent bound, not just a formal Neumann eigenvalue on a rough set.
**What it does not do:** the load used in this example lies in the
nearly closed chamber. We have not shown large response for the remote
annular loads in section 1, much less identical plane-wave patterns.
It is not an inverse-scattering counterexample.
