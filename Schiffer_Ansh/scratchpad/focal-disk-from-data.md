# Recovering an ellipsoid's focal disk from one measured pattern

Let \(F\) be the exact nonzero full far pattern at \(k>0\) for one prescribed incoming plane wave and a solid Euclidean ellipsoid in \(\mathbb R^N\), \(N\ge2\). The boundary can be sound-soft or sound-hard. Write its positive definite shape matrix as \(B+sI\) where \(\min\operatorname{spec}B=0\), and denote its center by \(c\). Its filled focal disk, allowing a segment or a singleton, is

\[
 K=c+B^{1/2}\overline B_1(0).
\]

This experiment gives an explicit recovery of \(K,c,B\) involving only real observation directions, translations, and large-degree spherical harmonic norms. As a consequence one sound-hard plane wave determines a solid ellipsoid among all solid ellipsoids, at every \(k,d,N\). The competing ellipsoid may have different multiplicities, orientation, dimensions, and center.

## 1. An observable radius for every test point

For every \(a\in\mathbb R^N\) define

\[
 R_F(a)=\frac2k\limsup_{l\to\infty}
  \left(l!\,\left\|P_l\left[e^{ika\cdot(\omega-d)}F(\omega)\right]\right\|_2\right)^{1/l}.
\]

This is precisely the infimum of \(r\ge0\) such that the measured radiating field has a single-valued Helmholtz continuation to the complete exterior of \(\overline B(a,r)\). Indeed the angular blocks of the exterior solution at radius \(r'\) are the translated far blocks times the far-normalized outgoing multiplier of degree \(l\). For fixed \(r'>0\), its order-\(l\) root after dividing by \(l!\) tends to \(2/(kr')\), by the large-order Hankel asymptotic at fixed positive argument and Stirling. Polynomial factors, the shift of order by \((N-2)/2\), and fixed normalization do not change the root. On any real radial interval strictly beyond \(R_F(a)\) the angular series converges locally with derivatives by this asymptotic, or by bounding the radial modes at the smallest radius and using the radial recurrence. Uniformity on compact positive argument intervals also follows directly from the order recurrence and fixed-argument series. Conversely a continuation throughout \(r'>r\) has \(L^2\) traces on every such sphere. Its projections agree with the separated outgoing radial multipliers by propagation from infinity, so \(R_F(a)\le r'\) there. [DLMF 10.19.2](https://dlmf.nist.gov/10.19.E2)

In detail, one can avoid any appeal to uniformity in the fixed-argument asymptotic. For a closed radial annulus with inner radius \(r_0>R_F(a)\), the order recurrence bounds the mode on the whole annulus by \(C(2/(kr_0))^l l!(1+l)^A\): use the two-step maximum as in [the independent audit](ellipsoidal-data-independent-audit.md) and keep its polynomial factor. Derivatives cost a fixed additional polynomial for each order. The strict margin and the polynomial angular evaluation bound on the real sphere then give uniform convergence with derivatives there.

## 2. Which balls admit continuation?

Use axes centered at \(c\), write \(q=\dim\ker B\), and list its positive eigenvalues \(b_i\), \(i>q\). The separated coordinates are \(X_i=\xi\omega_i\) for \(i\le q\) and \(X_i=\sqrt{\xi^2+b_i}\,\omega_i\) for \(i>q\), with \(\omega\) on the real angular sphere. The exterior solution continues to a single-valued field throughout \(\mathbb R^N\setminus K\) on the branch \(\xi>0\). Its lift extends holomorphically in the regular radial cover times the complex angular quadric. For \(q=1\) this includes \(\xi=0\); for \(q\ge2\) a punctured \(\xi\)-disk on its universal cover suffices. These are the continuation estimates of [the confocal proof, Experiment 2](soft-confocal-ellipsoid-all-k.md).

For hard data only the initial traces need adjustment. Prescribe the scattered coordinate-normal derivative \(-\partial_\xi e^{ikd\cdot X}\) on the actual level. It is a linear form in \(\omega\) times the angular plane wave, so its separated projections are at most \(C^{n+1}/n!\). A unit coordinate-derivative mode \(\Phi_j\) has physical Neumann datum \(\Phi_j/|\partial_\xi X|\). The fixed smooth positive weight and the exterior Neumann-to-Dirichlet bound give a polynomial bound for its boundary value. Angular projection and uniqueness for the exterior Neumann problem ensure that the response remains within the same joint mode, including for repeated eigenvalues. The radial ODE bounds on compact paths are exactly those of the soft proof. Thus the stated global radial continuation and angular holomorphy apply in both boundary conditions.

### A simple shortest axis

Here the real regular set admits a two-sheeted cover of the complement of the rim \(\partial K\) in the ambient space, where the rim is the relative boundary in its affine span. Its deck involution reverses the signed radial coordinate \(\xi\) and the shortest-axis angular coordinate \(\omega_1\). The two lifted germs of the scattered field cannot agree on an open patch. If so, analyticity would imply global deck invariance on the connected \(\mathbb R\times S^{N-1}\). The descended field would be bounded near all of the rim by compact angular regularity at \(\xi=0\), hence extend through the rim by its zero \(2\)-capacity. This would be an entire outgoing scattered field and thus zero. The incident plane wave alone cannot satisfy Dirichlet data, or Neumann data at a supporting point with normal \(d\).

Every rim point \(p\) detects sheet exchange. For an explicit small local loop take a transverse direction \(v\in S^{N-2}\) with \(p_i=\sqrt{b_i}v_i\) for \(i>1\). Write \(t=\omega_1\) and \(\omega_{i>1}=\sqrt{1-t^2}\,v\). Let \((\xi,t)=(\epsilon\cos\theta,\epsilon\sin\theta)\), \(0\le\theta\le\pi\). The two endpoints project to the same physical point and are exchanged by the deck involution. The path stays off the rim: if \(\xi t\ne0\) its first physical coordinate is nonzero, while on the two axes \(\sum_{i>1}X_i^2/b_i-1\) has the strict sign of \(\xi^2\) or \(-t^2\). The whole loop lies in an arbitrarily small neighborhood of \(p\).

If a closed ball omits \(p\), its exterior contains this loop and a path from infinity to it avoiding the rim. Removing a smooth codimension-two submanifold from an open connected set preserves path-connectedness, by small path perturbations. A single-valued continuation to that ball exterior would return to the original germ. The explicit lift returns to its distinct partner. Thus every continuation ball contains the entire rim and, by convexity, \(K\).

### A repeated shortest axis

Now \(q\ge2\). The physical chart \(\xi>0\) is a diffeomorphism onto \(\mathbb R^N\setminus K\), and the disk \(K\) has ambient codimension \(q\). Suppose the scattered field has a regular real analytic extension through a relative-interior point \(p\) of \(K\). Pick a preimage at \(\xi=0\) with \(X(0,\omega_0)=p\). For a real angular open neighborhood \(V\) of \(\omega_0\), composition of that local analytic field with \(X(\xi,\omega)\) yields a field holomorphic through \(\xi=0\) agreeing with the lifted solution for \(0<\xi<\epsilon,\ \omega\in V\). This holds also for a singleton \(K\), where all angles overlie its center. The equality follows by connectedness of the local complement of the codimension-\(q\) disk.

Take a radial loop about zero small enough to exclude all roots of \(\xi^2+b_i\), \(i>q\). The difference between the original and continued scattered fields vanishes at every \(\omega\in V\) and on a positive \(\xi\) interval. Both are holomorphic on the connected lifted punctured disk times the angular quadric. Uniqueness first on the totally real angular sphere and then in the radial coordinate makes this difference identically zero. Therefore the field descends to a single-valued holomorphic function on a punctured complex \(\xi\)-disk times the quadric. Each negative Laurent coefficient there is a holomorphic angular function, vanishing on \(V\) by the local extension. It vanishes identically. Cauchy on one fixed radial circle and compactness of the real angular sphere now give a uniform bound for the scattered field as \(\xi\downarrow0\) for all real \(\omega\).

Thus the physical field would be bounded near all of \(K\). A compact flat disk of codimension at least two has zero \(2\)-capacity; the same is true of the smooth codimension-two rim above. For clarity, use cutoffs vanishing within distance \(\epsilon^2\), equal to one beyond \(\epsilon\), and logarithmically interpolated inside the intervening tube. The volume of a radius-\(r\) tube intersected with any fixed bounded set is \(O(r^2)\), so the cutoffs have gradient energy \(O(1/|\log\epsilon|)\), by dyadic summation. Testing the PDE with the squared cutoff times the bounded solution gives a local finite-energy bound by Caccioppoli. Using the cutoffs once more in the weak formulation gives the Helmholtz equation across the removed set. Elliptic regularity and outgoing uniqueness again give the forbidden zero scattered field.

Consequently no relative-interior point of \(K\) admits such a continuation. If a continuation ball omits a relative-interior point, its exterior minus \(K\) remains connected by the codimension bound and the two fields agree there from infinity. This provides exactly the impossible extension. A closed ball containing every relative-interior point contains all of \(K\).

**What worked.** For either multiplicity, precisely the closed balls containing \(K\) admit full exterior continuation. The simple-axis case uses the exchange of real sheets. For the repeated-axis case the missing set is an entire focal disk. Angular analyticity forces every negative radial Laurent coefficient to vanish globally if any physical open neighborhood removes one interior singularity.

## 3. Recover the pencil and distinguish hard ellipsoids

It follows that

\[
 R_F(a)=\max_{y\in K}|y-a|,\qquad
 h_K(p)=\lim_{t\to\infty}\big(R_F(-tp)-t\big),\qquad |p|=1.
\]

The second formula uses the uniform expansion \(|tp+y|=t+p\cdot y+O_K(1/t)\). The exact pattern therefore supplies \(h_K\) and directly gives

\[
 c\cdot p=\tfrac12(h_K(p)-h_K(-p)),\qquad
 p^\mathsf{T}Bp=\tfrac14(h_K(p)+h_K(-p))^2.
\]

Polarization recovers the complete \(B\), including its zero eigenspace and repeated eigenvalues.

If two sound-hard ellipsoids give equal data, they now belong to the same confocal pencil, and are nested if their positive levels differ. The exterior field of the smaller ellipsoid satisfies homogeneous normal derivative on both ellipsoids, hence every total separated radial coefficient has vanishing first derivative at both positive endpoints. The compact interval between them avoids zero. In the radial energy identity the boundary term therefore vanishes. The negative angular form there controls uniformly a positive multiple of the full round angular gradient squared less a fixed constant, as in Experiment 4 of the confocal proof. All sufficiently high total modes vanish on the interval and then throughout the exterior. But the traces of the incident traveling plane wave on expanding confocal levels have constant norm and tend weakly to zero, while its scattered correction tends uniformly to zero. A fixed finite-dimensional angular span cannot contain these total traces. Hence the two positive radii agree. For soft ellipsoids the same argument uses zero endpoint values. Equivalently, once the pencil is reconstructed one can continue the total field along its positive levels and identify the unique level satisfying the given boundary condition.

**Where it stops.** The focal-growth formula presupposes that the generating obstacle is an ellipsoid or that an independent argument establishes this geometry. The recovery of \(c,B\) does not require knowing the semiaxis multiplicities or the sound-soft versus sound-hard choice. The hard uniqueness conclusion here compares all ellipsoids. Treating arbitrary sound-hard competitors in dimensions at least three requires a further geometric argument. These are exact-data formulas without a bound on noise amplification.

## 4. What an arbitrary competitor must contain

Let \(D\) now be any bounded smooth obstacle with connected exterior and the same incident wave and far field as this ellipsoid. Its boundary can be nonconvex, multiply connected, or have several components.

For \(q\ge2\), the filled disk \(K\) itself lies in \(\overline D\). Indeed any relative-interior point of \(K\) in the exterior of \(D\) would give an analytic single-valued local extension of the ellipsoid field, by agreement on the connected set \((\mathbb R^N\setminus\overline D)\setminus K\). The codimension bound ensures connectedness after removing the disk. Experiment 2 excludes that extension. Closure includes all of \(K\). If the competitor wall is locally analytic at a putative common point of \(\partial D\) and \(K\), analytic boundary regularity for its homogeneous Dirichlet or Neumann total field gives the same contradiction after extending across its wall. Thus an analytic wall keeps \(K\) in its solid interior.

For \(q=1\), the entire relative rim \(M=\partial K\) lies in \(\overline D\). A missing rim point allows the local swapping loop from Experiment 2 in the exterior of \(D\). Connect it to infinity in that exterior while avoiding \(M\), possible because \(M\) has codimension two. The rival gives a single-valued germ all the way around the loop, contradicting the swapping of the ellipsoid germs. The same local analytic-boundary argument excludes rim contact for an analytic rival wall.

There is a further obstruction for \(q=1\). For any closed loop in \(\mathbb R^N\setminus\overline D\), its mod-two linking number with \(M\) is zero. On a smooth path avoiding \(M\) made transverse to the disk interior, the sign of the real lifted radius changes exactly at each crossing of the disk. This follows from \(X_1=\xi\omega_1\) with \(\omega_1\ne0\) at any interior-disk preimage, and the fact that all real points outside \(K\) have \(\xi\ne0\). Thus an odd intersection count gives a swapping loop, impossible for the rival. In particular every full affine line meeting \(K\) must meet \(\overline D\). A line crossing the disk transversely at an interior point, if disjoint from \(\overline D\), can be closed at large distance to give exactly one such crossing. A line through a rim point already meets \(\overline D\). For a line contained in the disk hyperplane, take limits of transverse lines through its given interior point and use compactness of \(\overline D\). For every direction \(e\) this yields

\[
  \operatorname{proj}_{e^\perp} K
  \ \subset\ \operatorname{proj}_{e^\perp}\overline D .
\]

Equivalently, the mod-two rim cycle bounds an \((N-1)\)-chain in \(\overline D\). Indeed view the connected exterior in the one-point compactification and apply Alexander duality with \(\mathbb Z/2\) coefficients, then the homology–cohomology pairing. The smooth compact solid is locally contractible. The Alexander pairing of a closed exterior \(1\)-cycle with this particular \((N-2)\)-cycle is its linking number, already zero for every loop. Thus the inclusion sends the rim class to zero in \(\widetilde H_{N-2}(\overline D;\mathbb Z/2)\). For \(N=2\) it states that the two foci lie in one connected component of the solid. In \(N=3\) a thin solid torus around the focal ring which has that ring as its core cannot reproduce the ellipsoid datum.

**What worked.** Genuineness of the singularities gives material inclusion when the focal disk has codimension at least two. A simple shortest axis instead gives a topological spanning condition in the competitor itself. The projection inclusions are direct consequences requiring no use of homology. These conditions are necessary and do not determine every competing Neumann wall.
