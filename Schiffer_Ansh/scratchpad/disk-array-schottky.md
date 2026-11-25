# Finite planar disk arrays with centers anywhere

For one fixed positive wavenumber and one incident traveling plane wave, the full far field of a finite union of strictly disjoint closed sound-soft disks in the plane determines all its disks within that class. The number, centers, radii and gap sizes may be unknown. This argument extends the supporting-line result to centers strictly inside the center hull. The comparison is between disk arrays. All exponential rates used below are upper exponential types, with the maximum taken over one angular turn of a punctured disk on a specified continuation sheet.

## Experiment 1. Which points can block the characteristic traces?

Write the complex physical coordinate as \(z=x+iy\); its independent characteristic partner is \(\zeta=x-iy\). Use two copies of the sphere related by conjugation. The physical circle of disk \(i\), center \(c_i\) and radius \(a_i\), complexifies to

\[
 z=J_i(\zeta)=c_i+\frac{a_i^2}{\zeta-\bar c_i}.
\]

The inverse is the same formula with conjugated center. In the physical coordinate the corresponding map is the anti-inversion \(I_i(z)=J_i(\bar z)\). The same geometry on the two characteristic spheres is understood below. Include infinity as a marked point. The root region is the sphere outside the open physical disks, with infinity punctured. Its reflected copies are tiles indexed by reduced words of inversions; adjoining a tile across its \(i\)-th circle uses the corresponding inversion. Apart from their common bounding circle, distinct adjacent tiles do not overlap. This follows inductively because each exterior disk maps strictly inside the reflecting disk and distinct disks have disjoint images. On each other physical disk \(I_i\) has Lipschitz constant at most \(\rho<1\), uniformly over the finite array. Therefore level-\(n\) image disks have diameter \(O(\rho^{n-1})\). The root tile and its finite-word copies cover the sphere except for the infinite nested-word limit set \(\Lambda\), when the word punctures are restored. These punctures form \(P=\{I_w(\infty):w\text{ reduced and finite}\}\), including infinity. Each is isolated in \(P\cup\Lambda\), in the interior of its own tile. Every infinite-word limit point is an accumulation of distinct finite-word punctures, by evaluating successive prefixes on infinity. Set \(X=\widehat{\mathbb C}\setminus(P\cup\Lambda)\). For one disk there are two tiles, punctured at infinity and the center, and no limit set.

Fix a real physical basepoint outside all disks, with coordinates \(z_0,\zeta_0=\bar z_0\). Write \(w=U-I\) for the scattered field and \(I=\exp[ik(\bar d z+d\zeta)/2]\). On the root tiles define \(F(z)=w(z,\zeta_0)\), \(G(\zeta)=w(z_0,\zeta)\) by exterior Green contours around the individual disks. These contours may lie just inside their physical radii by local analytic continuation through each circle, so the traces are initially regular across each root boundary. The Green kernel uses squared distance \((z-y)(\zeta-\bar y)\). The traces continue along every path in the root tile, and on each fixed sheet of its puncture at infinity have growth \(O(\exp(C\sqrt R))\) on one angular turn at radius \(R\), with harmless polynomial factors absorbed in \(C\). All estimates below for sectors or turns are uniform in their angle on the specified turn.

The characteristic integral formula is

\[
 W=F(z)+G(\zeta)-w_0R(z-z_0,\zeta-\zeta_0)
 +\int_{z_0}^z R_u(z-s,\zeta-\zeta_0)F(s)\,ds
 +\int_{\zeta_0}^{\zeta}R_v(z-z_0,\zeta-t)G(t)\,dt ,
\]

where \(p=k^2/4\), \(R(u,v)=\sum_{m\ge0}(-puv)^m/(m!)^2\). It solves \(W_{z\zeta}=-pW\). We use \(|R|\le e^{2\sqrt{p|uv|}}\), \(|R_u|\le p|v|e^{2\sqrt{p|uv|}}\), and \(|R_v|\le p|u|e^{2\sqrt{p|uv|}}\). On the complex circle \(W(J_i(\zeta),\zeta)=-I(J_i(\zeta),\zeta)\) near any reached physical exterior arc. Isolating \(G(\zeta)\) there gives a second-kind Volterra equation along the continuing path whose remaining unknown is \(G(t)\) integrated against \(-R_v(J_i(\zeta)-z_0,\zeta-t)\). Knowing \(F\) along the reflected path suffices to continue \(G\) as long as the path avoids its pole; the analytic kernel is bounded on each compact continuation segment. Local Picard iteration yields a holomorphic germ also for complex endpoints in a small disk. The same argument exchanges \(F,G\).

Induct on the *total* number of transverse tile-circle crossings of the path, counting backtracking. Until the first crossing all needed traces exist on the root tile. At that crossing use the conjugate of the initial characteristic path for the opposite characteristic; the pair has followed the real, single-valued physical exterior and the zero-circle identity holds even if the initial path wound around disks. The remaining path reflected in the crossing circle starts back in the root tile and has one fewer crossing when joined to that initial opposite path. Continue the known input there by induction and solve the Volterra equation for the original trace along the entire remaining path. This works for either chirality. Tile boundary circles are locally finite in \(X\), by the diameter estimate and accumulation only at \(\Lambda\). On any compact subset choose finitely many neighborhoods inside tiles or across single circle arcs. A path there can be followed by piecewise transverse paths through these neighborhoods; at crossings the Volterra construction gives an open germ on either side and on the arc. Equivalently subdivide a general path into such neighborhoods and follow it through them with finitely many transverse chart changes. Thus the two traces extend to the universal covers of their respective \(X\)'s. The integral formula defines \(W\) on the product of these covers.

**What worked.** The characteristic Volterra equation follows an arbitrary path whose inverted image is regular. Straight physical radial segments had produced larger, convexified carriers and did not give the thin set \(P\cup\Lambda\).

## Experiment 2. Do loops change the rate at a hidden center?

For a holomorphic germ at the root base continued along paths in \(X\), call a difference *subcritical* if, on every continued path to a punctured neighborhood of every finite point \(q\in P\), and then on any one fixed angular turn, its modulus is at most \(C_\epsilon\exp(\epsilon/|z-q|)\) for every \(\epsilon>0\). At infinity use \(C_\epsilon e^{\epsilon |z|}\). Constants may depend on paths, turns and \(\epsilon\). Bounded path prefixes before radial approaches are allowed. A loop is good for its characteristic if the difference between that loop's continuation of the trace and the initial trace is subcritical. The family of good loops is a subgroup: the difference of a product is a sum of differences with one continued along the other loop. The all-path clause makes continuations of a subcritical germ subcritical. The inverse follows by negating and continuing a difference.

Every loop in the root tile is good. In the Green formula its Hankel kernel changes by a constant multiple of \(J_0(k\sqrt{(z-y)(\zeta_0-\bar y)})\) with a winding number constant on each source contour. The source derivative changes by the derivative of the same entire Bessel kernel. The resulting difference extends as an entire function of the variable characteristic with \(O(\exp(C\sqrt R))\) growth at infinity. These assertions also hold for \(G\).

We claim goodness transfers through each circle. Start on a physical circle at a chosen mark via a root path, using the conjugate root path for the other coordinate. For a loop based at the mark in one characteristic, the paired loop in the other is its \(J_i\) image. Prefix and suffix each loop by its corresponding path to/from the mark to view it as a based loop at the fixed root base. If the reflected loop is good for \(F\), the initial loop is good for \(G\); and conversely. To see this, continue the zero-circle equation with and without the loop and compare, then continue along any common tail. The known input \(\Delta F\) in the difference equation is precisely its good based difference, continued from the mark along the reflected tail. The unintegrated incident terms cancel identically. The remaining Volterra equation has unintegrated input \(-\Delta F(J_i(\zeta))\), the integral of \(\Delta F\) along that inverted tail, and the Volterra integral of \(\Delta G\) along the tail. All extra history terms are contour integrals over *fixed compact paths* of old traces against \(R_u\) or \(R_v\); they are entire in \((z,\zeta)\). On the inversion graph near either a finite marked point at distance \(r\) or infinity at radius \(R_1\), at most one characteristic tends to infinity, so these extra terms grow at most as \(e^{C/\sqrt r}\) or \(e^{C\sqrt{R_1}}\), respectively. Basepoint terms obey the same bound.

At a finite \(q\ne\bar c_i\), all kernels are bounded and \(J_i\) is analytic with nonzero derivative. Isolate a fixed compact path followed by a radial end at \(q\). The reflected endpoint and path approach \(J_i(q)\) at comparable distances. The known input and its integral have bound \(C_\epsilon e^{\epsilon/r}\) for every \(\epsilon\). Bounded-kernel Gronwall gives the same bound on the unknown. One fixed compact anchor arc across the chosen turn gives uniform constants.

At \(q=\bar c_i\) the reflected path tends to infinity. On the small radial segment from radius \(r_0\) to \(r\) the unknown kernel at input radius \(s\ge r\) has bound

\[
 |L(r,s)|\le C r^{-1}\exp(C\sqrt{(s-r)/r}).
\]

The known input along the inverted ray to radius \(O(1/r)\) is subcritical. Its integral also is: its length is \(O(1/r)\), its Bessel kernel is \(O(\exp(C/\sqrt r))\), and the known trace satisfies \(C_\delta\exp(C\delta/r)\) for arbitrary \(\delta>0\). For each \(\epsilon>0\) the kernel after multiplication by \(e^{\epsilon/s-\epsilon/r}\) has integral \(o(1)\) as \(r\to0\): on \([r,2r]\) it is \(O(r)\) after integration, and on \([2r,r_0]\) the exponential loses \(\epsilon/(2r)\). The weighted supremum on \(r\ge r_{\min}\) is consequently bounded independently of \(r_{\min}\). This proves subcriticality of the unknown at the primary center.

At infinity the inverse path tends to the finite point \(c_i\). First change the fixed opposite coordinate \(z_0\) in the representation to a regular lifted \(z_A\) arbitrarily close to \(c_i\), keeping \(\zeta_0\) fixed. The known trace \(F(z)=W(z,\zeta_0)\) is the same, and the unknown becomes \(G_A(\zeta)=W(z_A,\zeta)\). The integral representation holds on any product of lifts with these new anchors, by the same characteristic equation. The subtracted history paths are still fixed and compact. On a radial outgoing tail, for \(|\zeta|=t\ge T\), choose \(z_A,T\) so that \(|J_i(\zeta)-z_A|\le\eta\). Then for \(T\le s\le t\) the unknown kernel is bounded by \(p\eta\exp(2\sqrt{p\eta(t-s)})\). Given \(\lambda>0\), choose \(\eta>0\) so small that

\[
 p\eta\int_0^\infty\exp(2\sqrt{p\eta u}-\lambda u)\,du<1/2.
\]

The known opposite input is subcritical near \(c_i\) and its integrated term is bounded by \(C_\delta\exp(C\delta t+C\sqrt t)\) times a polynomial for arbitrary \(\delta>0\). Indeed along the reflected ray the distance to \(c_i\) is comparable to \(1/s\), and its path length after a fixed starting radius is bounded. Thus weighted radial Volterra gives \(|\Delta G_A|\le C_\lambda e^{\lambda t}\). Finally transfer this bound back to \(G\): the direct characteristic formula between the fixed \(z_A\) and original \(z_0\), taking a difference only in \(\zeta\), gives \(\Delta G(\zeta)=\Delta G_A(\zeta)+\int R_v(z_0-z_A,\zeta-s)\Delta G_A(s)ds\) plus fixed-history terms. The kernel on a radial path of length \(O(t)\) is \(O(e^{C\sqrt t})\). For every desired final exponent choose \(\lambda\) smaller first. No Gronwall iteration is needed for this last transport. This proves goodness at infinity and completes the circle transfer. The proof applies to every continued tail since the inverted tail is one of the paths covered by goodness of the opposite difference.

To generate the loops, use the tree of tiles. Choose an exterior path \(b_i\) from the root base to each physical circle mark. Attach the reflected tile base via \(b_i\) followed by the reversed reflection of \(b_i\) (taking conjugate coordinates across the two copies). Transport the root-tile loops by all reduced reflection words using these connecting arcs successively. These generators are good by circle transfer and the native root-tile result. They generate every loop in \(X\). Indeed a compact loop crosses finitely many tiles after transverse chart changes. Thicken their common circles slightly to annular overlaps. The union of any finite connected subtree is built by adding a single tile along a connected annulus, so its fundamental group is generated by the transported fundamental groups of those tiles, by van Kampen. Each tile's group is a reflected copy of the punctured root tile's group. This also handles isolated-puncture meridians, since infinity was punctured in that root tile. Thus every loop is good. Positive first-order upper types are independent of the continuation branch and turn: a change of turns is a loop, and adding a subcritical germ preserves a positive type. Zero upper type is preserved as well.

**What failed and what worked.** Merely using a physical Green representation at infinity does not control a trace after a loop inside a disk. The plane term cancels in the difference of two continued wall identities. At inverse infinity the fixed opposite anchor must be allowed to approach the original center; a fixed large anchor in the absolute-value kernel estimate gives a positive Gronwall exponent.

## Experiment 3. The rate at each isolated point determines the disks

Use \(\beta_G(q)=\limsup_{r\downarrow0}r\log^+\max_{\theta}|G(q+r e^{i\theta})|\) on a continued turn. For \(F\) use its corresponding physical coordinate. At every primary center \(\bar c_i\) of \(G\) and \(c_i\) of \(F\),

\[
 \beta_G(\bar c_i)=\beta_F(c_i)=k a_i^2/2 .
\]

Choose a canonical path from the root into the reflected root tile toward the primary center. Its paired inverted path reaches infinity while remaining in the root tile, where the physical scattered trace and its finite root-sheet continuations have \(O(e^{C\sqrt R})\) growth. On one turn \(\max_\theta r\log|I(J_i(\bar c_i+r e^{i\theta}),\bar c_i+r e^{i\theta})|\to k a_i^2/2\); the unit vector \(d\) gives a full angular maximum. The same weighted center Volterra bound as above gives the upper bound with any exponent strictly above \(ka_i^2/2\). If the upper type were smaller, the unknown trace and its integral would have type smaller than \(ka_i^2/2\) (the additional kernel cost is \(O(e^{C/\sqrt r})\)). Along a maximizing ray the plane exponential therefore could not be cancelled. Exchange the two characteristics for the other equality. Experiment 2 passes these rates to every sheet.

At a finite word image \(q\ne\bar c_i\) obtained by an outermost inversion \(i\), the two opposite trace types satisfy

\[
 \beta_G(q)=\frac{\beta_F(J_i(q))}{|J_i'(q)|}
           =\frac{|q-\bar c_i|^2}{a_i^2}\,\beta_F(J_i(q)).
\]

Indeed the incident term and kernels are bounded near this finite pair, and subexponential prefix terms are bounded there. The preceding bounded-kernel estimate with a positive exponential bound in place of arbitrarily small exponents gives the upper inequality with factor \(1/|J_i'|\), by taking the terminal radial segment short enough that its inverted distances differ from \(|J_i'|r\) by arbitrarily small relative error. The inverse circle equation gives the reverse inequality. Branch independence allows both bounds on one type. Induction inward from the last letter proves that every finite word point is a genuine, positive-type singularity on every branch. With its physical representative \(x\) inside disk \(i\), its type obeys

\[
 \beta(x)\le (k/2)(a_i-|x-c_i|)^2,
\]

strictly unless it is the center. To check this, the inverse point \(x^*=I_i(x)\) lies in some other disk \(j\) when \(x\) is not primary. Put \(r=|x-c_i|\) and \(s=a_i^2/r\). Strict disk separation gives \(a_j-|x^*-c_j|< s-a_i\), and \((r^2/a_i^2)(s-a_i)^2=(a_i-r)^2\). Induct along the finite word from its last-letter center. Either chirality works, because their primary constants are identical.

For two data-matching arrays choose a common exterior basepoint. Their germs agree by Rellich continuation. Any finite word point of either array has a punctured neighborhood free of any other singular point for that array. Such a point cannot be an infinite-word limit point of the other: then genuine isolated punctures of the other would accumulate in this punctured neighborhood, where the first trace can continue regularly at each of them. To compare sheets at one such isolated puncture, take a common path from the base outside both marked sets to its neighborhood and then a single turn. These paths exist also for a pair of matching isolated endpoints. Indeed each array's compact marked set locally admits covers by arbitrarily small, disjoint closed disks with boundaries avoiding the marked set, by using deep word disks and separate tiny neighborhoods of finitely many lower word punctures. One can avoid the first marked set by these detours on a path, then bypass the second inside a neighborhood smaller than the positive distance of that compact path from the first. A genuine finite word point cannot be a regular point of the other array by the same comparison. Hence a true primary center \(c_i\) must equal an isolated word point in another array's disk \(j\), and equality of its positive type on the common continuation yields

\[
 a_i\le a'_j-|c_i-c'_j|.
\]

Each true disk is contained in a rival disk. Reversing the roles gives a true disk containing that rival disk, which by within-array disjointness is the original true disk. Each pairing is equality. The empty array is distinguished by the same positive singularity argument or by nonvanishing of a physical incident plane wave at a soft wall.

**What worked.** Actual positive rates are needed only at isolated points. Limit points are excluded by the accumulation of genuine isolated singularities. This avoids any global rate bound or upper semicontinuity assertion for the Cantor set.
