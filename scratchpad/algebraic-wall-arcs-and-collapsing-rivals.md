# Where the material of a matching rival can collapse

Fix a bounded planar sound-soft obstacle \(Q\) with connected exterior \(E_Q\) and \(C^2\) boundary. Suppose its wall contains an open regular arc \(\Gamma\) of a real algebraic curve. Choose the irreducible complex component containing a smaller ordinary subarc, and let \(X\) be its compact normalization. In the physical complex plane write
\[
 f=x+iy,\qquad g=x-iy .
\]
These are nonconstant meromorphic functions on \(X\). At each pole of exactly one coordinate record the physical point
\[
 f(P) \quad\text{if }g(P)=\infty,\qquad
 \overline{g(P)} \quad\text{if }f(P)=\infty .
\]
Let \(M_\Gamma\) be the finite set of distinct recorded points. Call \(P\) a simultaneous pole if \(f(P)=g(P)=\infty\).

**Theorem.** Let \(B\) be any compact totally disconnected subset of the physical plane. Suppose either that \(\Gamma\) has a simultaneous pole, or that \(M_\Gamma\setminus B\ne\varnothing\). There exists \(\delta=\delta(Q,\Gamma,B)>0\) such that every admissible sound-soft rival contained in the closed \(\delta\)-neighborhood of \(B\) has a different full complex far field from \(Q\), for **every** traveling plane wave at **every** \(k>0\). The number, size, and separation of the rival's material components are unrestricted.

In particular, if along a sequence of exact matches their material converges in Hausdorff distance to a compact totally disconnected \(B\), then every end is a pole of just one coordinate and \(M_\Gamma\subset B\). A simultaneous pole forces every compact Hausdorff limit of matching materials to contain a continuum of positive diameter. The wave may change at each step. These statements apply separately to every algebraic arc of the same obstacle. The exclusion also works under the one-sided condition that the material eventually lies in each neighborhood of \(B\).

## Access to a chosen end

Both coordinates are nonconstant because on the physical arc \(g=\bar f\) and \(f\) parametrizes a genuine arc. A compact totally disconnected metric space has a basis of relatively clopen sets. For a nonconstant meromorphic map \(h\) on \(X\), the compact preimage of a compact totally disconnected set is totally disconnected. A connected subset of the preimage maps to one point and is contained in its finite fiber. A finite union of compact totally disconnected sets is again totally disconnected. For two such sets \(A,C\), a point of \(A\setminus C\) has arbitrarily small clopen neighborhoods in \(A\) disjoint from \(C\), and each is clopen in \(A\cup C\). A nontrivial connected subset of the union would therefore lie wholly in \(C\).

Remove from \(X\) the set
\[
 f^{-1}(B)\ \cup\ g^{-1}(\bar B)\ \cup\ S,
\]
where the finite set \(S\) comprises all coordinate poles and critical points and the preimages of the singularities of the projective plane curve. The complement is path connected. Indeed a relatively closed zero-dimensional set leaves a connected open region in a two-dimensional chart connected, by the Mazurkiewicz nonseparation theorem. The complement is open, hence locally path connected. In a connected surface a chain of overlapping disk charts joins any two prescribed points, and the open overlaps contain points outside the deleted set. This argument also applies in the connected physical exterior to \(B\cap E_Q\). If \(\mathcal H^1(B)=0\), total disconnectedness follows since the distance to a point maps any nontrivial continuum onto an interval of positive length. The conclusion permits much larger sets, including Cartesian squares of positive-length Cantor sets, which have positive planar area. [Todorov and Valov, on Mazurkiewicz nonseparation](https://arxiv.org/abs/1301.2809)

Choose a physical seed \(a\) on the ordinary subarc outside \(B\), possible since \(B\) cannot contain an arc. A small ball about \(a\) misses \(B\). Start there along the exterior normal, then use \(E_Q\setminus B\) to reach a point outside a large disk containing both \(Q\) and \(B\). Extend by a radial ray to infinity. This physical path has positive clearance from \(B\), including its endpoint on the wall.

Choose a pole \(P\) from the theorem, taking a missing recorded value in the one-pole case. In a whole sufficiently small closed coordinate disk about \(P\), with its center removed, both physical projections \(f,\bar g\) have positive uniform distance from \(B\). Each divergent coordinate escapes a large disk, and a finite coordinate tends to a point outside \(B\). The disk can avoid every other exceptional point. In the path-connected complement just constructed join the lifted seed to a point on a small circle in this disk by a compact piecewise smooth path. Its two projections also have positive clearance. Choose \(\delta>0\) small enough that the real path, the compact projected tracks and the projections of the entire punctured disk miss the closed \(3\delta\)-neighborhood of \(B\). This choice precedes the choice of \(k,d\). The punctured disk allows the terminal direction to depend on \(d\). One may follow a circular arc there before starting the chosen tail.

## The field on the reached branch

Suppose a rival \(K\subset B_\delta\) matched. Write \(B_r=\{p:\operatorname{dist}(p,B)\le r\}\). The physical path approaches \(a\) through the common unbounded exterior, so Rellich uniqueness and the Dirichlet boundary condition give a real subarc of zeros for the rival total field. More explicitly, a small boundary graph ball at \(a\) is disjoint from \(K\) and its connected \(Q\)-exterior side meets the path. Thus the rival and its physical complex conjugate both vanish on the subarc. Their holomorphic restrictions to the lifted arc satisfy two zero identities with incident factors
\[
 I^\pm=\exp\!\left[\pm\frac{ik}{2}(\bar d f+d g)\right],
 \qquad d=d_1+i d_2,\quad |d|=1 .
\]

For a representation independent of wall topology, take \(\chi\in C_c^\infty\) equal to one near \(B_\delta\) and supported in \(B_{2\delta}\). Set \(v=(1-\chi)u_K^s\) on the unbounded exterior of \(K\), and zero elsewhere. This globally smooth outgoing function satisfies \((\Delta+k^2)v=F\) for a smooth compactly supported \(F\) in \(B_{2\delta}\). It equals the scattered field near the seed. The outgoing volume potential of \(F\), with the sign corresponding to the fundamental solution, equals \(v\) by entire outgoing uniqueness. Conjugation gives the incoming potential. This representation needs only the rival's ordinary exterior scattering problem.

For each physical source point \(p\in\operatorname{supp} F\), the squared distance in the continued kernel is
\[
 D_p=(f-p)(g-\bar p).
\]
It has no zero along the chosen continuation. Starting with the native positive real distance, continue the Hankel kernels along the compact path and then on a chosen terminal tail. Their integrals are holomorphic germs there by compactness and uniform local avoidance of zero. The continued totals remain zero by the one-variable identity theorem. On the compact piece, the argument variations are uniformly bounded over all \(p\), by the positive clearance and finite path length. On each terminal ray below the divergent factors have asymptotically fixed directions uniformly in \(p\), and each finite factor has a nonzero limit uniformly separated from zero. The tails then stay in bounded turns as well. Hankel continuation therefore uses only boundedly many determinations for each fixed rival and wave. The physical tracks can self-intersect and the coordinate projections can have arbitrary degree. The identities follow the path on \(X\). [Hankel continuation](https://dlmf.nist.gov/10.11) · [Large-argument asymptotics](https://dlmf.nist.gov/10.17)

* At a pole of just one coordinate, choose a uniformizer ray making \(|I^+|\ge e^{cL}\), where \(L\) is the modulus of the diverging coordinate. Uniformly on the compact source support, \(|D_p|\asymp L\), so the scattered potential grows at most polynomially times \(e^{C\sqrt L}\).
* At a simultaneous pole of unequal orders \(r>s>0\), choose a ray making \(|I^+|\ge\exp(c|t|^{-r})\) in a uniformizer \(t\). Here \(|D_p|=O(|t|^{-r-s})\) and tends to infinity uniformly. The scattered bound is polynomial times \(\exp(C|t|^{-(r+s)/2})\).
* For equal orders \(r\), \(fg\) has a pole of order \(2r\). Take a local inverse tail of \(fg=L^2\) with \(L\) positive real increasing to infinity. Such a tail is a straight ray in the uniformizer \((fg)^{-1/(2r)}\) after a local choice of root. Both \(|f|\) and \(|g|\) are comparable to \(L\), so \(D_p=L^2+O(L)\) uniformly, and the near-positive root is \(L+O(1)\). On that determination both ordinary Hankel kernels are \(O(L^{-1/2})\). Continuation around zero gives fixed linear combinations of them with bounded coefficients, preserving this decay. The two zero identities would give \(I^+,I^-=O(L^{-1/2})\), contrary to \(I^+I^-=1\).

Each alternative contradicts a match. Constants in the kernel estimates can depend on the rival, \(k\), and \(d\). Only the geometric clearance \(\delta\) is uniform. [The three pole calculations for physical layer potentials](no-algebraic-zero-arc-outside-a-physical-natural-boundary.md) · [Earlier simultaneous-pole result for Laurent parametrizations](exterior-laurent-arc-material-size.md)

## Small particles in a compact observation box

Fix a compact \(T\subset\mathbb R^2\) and an integer \(N\ge1\). Suppose that \(\Gamma\) has a simultaneous pole, that \(|M_\Gamma|>N\), or that some mark lies outside \(T\). There is \(\varepsilon(Q,\Gamma,T,N)>0\) such that no matching rival can be covered by \(N\) disks of radius \(\varepsilon\) with centers in \(T\). This includes up to \(N\) material components of diameter at most \(\varepsilon\) located in \(T\). If the assertion failed, take radii tending to zero and pass to a convergent subsequence of the \(N\)-tuples of centers, repeating centers when necessary. The rival material lies eventually in each neighborhood of the resulting finite set \(B\subset T\) with \(|B|\le N\). The theorem applies even if all centers coalesce.

More generally, for **any** \(\eta>0\) there is a radius \(\varepsilon>0\) such that a matching cover by at most \(N\) disks with centers in \(T\) must place a center within \(\eta\) of every mark. Otherwise a subsequence misses the same mark by at least \(\eta\), since the list is finite. Taking a smaller \(\eta\) than half the minimum distance between distinct marks forces distinct particles near distinct marks when each disk represents one particle.

## Examples

* The real oval \(x^4+y^4=1\) has a smooth irreducible projective complexification. Its four points \([1:\zeta:0]\) at infinity satisfy \(\zeta^4=-1\). All four are nonisotropic, since \(\zeta\ne\pm i\). On each branch both \(f\) and \(g\) have poles. Thus a single short arc of this genus-three curve forces every compact material limit of matches to contain a nontrivial continuum. In general, any projective point \([a:b:0]\) with \((a+ib)(a-ib)\ne0\) gives a simultaneous pole on every branch above it. This follows by pulling back the ratios with the vanishing projective denominator to the normalization.
* For a circular arc of center \(c\) and radius \(r\), \(f=c+rt,\ g=\bar c+r/t\). The two ends record the same center \(c\). Every totally disconnected material limit must contain that center. Distinct circular arcs of a single candidate give their respective centers as separate requirements.
* A single algebraic Jordan oval can require arbitrarily many distinct points. Fix distinct real \(a_1,\ldots,a_m\ge2\) and put \(R(t)=t+\epsilon\sum_{j=1}^m(t-a_j)^{-1}\). For \(\epsilon>0\) small, \(|R'-1|<1/2\) on a disk of radius greater than one, so \(R\) is univalent there by integration on segments. On the unit circle take \(f=R(t),\ g=R(1/t)\). The parametrized oval is algebraic by elimination. Its two sets of poles are \(\{\infty,a_1,\ldots,a_m\}\) and \(\{0,1/a_1,\ldots,1/a_m\}\). They are disjoint and give precisely the \(m+1\) distinct physical marks \(R(0),R(1/a_1),\ldots,R(1/a_m)\). Univalence on the disk separates these values. The parametrization maps onto the normalization, so computing the pole values on the parameter sphere gives the same list even without a degree-one assumption. For \(m=1,\ a_1=2,\ \epsilon=1/10\), the marks are \(-1/20\) and \(13/30\). One collapsing particle cannot match this oval anywhere in a fixed box.

## Algebraic wall curves in higher dimension

Let \(Q\subset\mathbb R^n,\ n\ge3\), have connected exterior and \(C^2\) wall. In coordinates after a rigid motion suppose its wall contains a regular real algebraic arc \(Z=(x,y,0,\ldots,0)\) with a simultaneous pole of **equal** positive orders of \(f=x+iy,\ g=x-iy\) on its compact normalization. Every compact physical \(B\subset\mathbb R^n\) with \(\mathcal H^1(B)=0\) has a neighborhood \(B_\delta\) excluding all matching rivals and all traveling waves. This includes incidence normal to the plane of the arc. The compact-box particle corollary applies for every fixed \(N\). For example, the wall \(\sum_{j=1}^n x_j^4=1\) contains the preceding quartic section with simple poles of both coordinates.

Here the bad parameters for a physical source set are the solutions, away from coordinate poles, of
\[
 D_p(t)=(Z(t)-p)\mathbin{\cdot}(Z(t)-p)=0,\qquad p\in B ,
\]
where the dot product is complex bilinear. For fixed real \(p\), \(D_p\) is meromorphic and cannot vanish identically since the real arc contains distinct points. Its zero set is finite. The projection of all these zeros to \(X\) has \(\mathcal H^1=0\). In a local holomorphic coordinate, at a zero of multiplicity \(m\) the equation \(\partial_t^{m-1}D_p(t)=0\) has nonzero \(t\)-derivative. The implicit-function theorem solves it locally as \(t=h(p)\), analytic in \(p\). Every nearby multiplicity-\(m\) zero is on this graph. Cover each multiplicity class by countably many such charts and restrict to smaller neighborhoods on which \(h\) is Lipschitz. The projected bad set is contained in a countable union of Lipschitz images of subsets of \(B\), so has zero length. It is relatively closed away from the poles by compactness of \(B\). Adjoining all poles and the previous finite exceptional set gives a compact zero-dimensional set on \(X\). The physical access and parameter access therefore exist as above, using nonseparation in \(\mathbb R^n\) for the physical access.

At the selected end, \(Z\cdot Z=fg\) has pole order \(2r\) and \(|Z|=O(|t|^{-r})\). Thus \(D_p=fg+O(|t|^{-r})\) uniformly for \(p\) in a fixed bounded neighborhood of \(B\). On the compact parameter path \(D_p\) is uniformly separated from zero for \(p\in B\). By compactness the same holds in a neighborhood of \(B\). Choose \(\delta\) so the cutoff construction works on this neighborhood and the native physical access. On the end take \(Z\cdot Z=L^2>0\) as before. Then \(|Z|=O(L)\) and \(\sqrt{D_p}=L+O(1)\) uniformly. The \(n\)-dimensional fundamental solution is a constant times \((k/\sqrt{D_p})^{n/2-1}H^{(1)}_{n/2-1}(k\sqrt{D_p})\), with its incoming analogue. On each reached determination it is \(O(L^{-(n-1)/2})\). The signed incident factors \(e^{\pm ikd\cdot Z}\) have product one, giving the contradiction in every ambient dimension.

The same proof applies to a spatial algebraic wall arc in any dimension. Let \(Z=(Z_1,\ldots,Z_n)\) be its meromorphic coordinates on the compact normalization, real on the physical subarc. It suffices that at one end \(Z(t)=a t^{-m}+O(t^{1-m})\), \(m>0\), with \(a\cdot a\ne0\). Indeed \(Z\cdot Z\) has pole order \(2m\), the multiplicity argument for the zeros of \(D_p\) applies, and \(|Z|=O(L)\) on the positive \(Z\cdot Z=L^2\) tail. For a genuinely nonplanar closed oval, take the image of the equator of the unit sphere under the polynomial shear \((x,y,z)\mapsto(x,y,z+\beta(x^2-y^2))\), \(\beta\ne0\) real. Its coordinates on \(|t|=1\) are
\[
  Z(t)=\left(\frac{t+t^{-1}}2,\frac{t-t^{-1}}{2i},
                     \frac{\beta(t^2+t^{-2})}2\right).
\]
At infinity the third coordinate has a double pole and the first two have simple poles, giving \(a=(0,0,\beta/2)\) in the reciprocal parameter. The first two coordinates trace a circle while the third contains a nonzero second harmonic, so no affine plane contains the oval. Its short arcs suffice for the exclusion on the sheared sphere.

### Concentration on spheres normal to the plane of a wall curve

Suppose the preceding spatial curve lies in a real affine \(h\)-plane \(V\) with \(1\le h<n\). After choosing an origin in \(V\), write \(p=(v,u)\in V\oplus V^\perp\) and put \(J(p)=(v,|u|)\). The same all-wave exclusion holds for **any compact \(B\) with \(\mathcal H^1(J(B))=0\)**. Indeed
\[
 D_p=(Z-v)\cdot(Z-v)+|u|^2
\]
depends analytically on the \(h+1\) compressed variables. Apply the multiplicity and implicit-function argument to \(J(B)\) to clear the parameter path. A physical seed exists because \(J\) preserves distances along the real wall arc in \(V\).

To obtain the physical access write \(q=n-h\). The set \(B\) lies in the Lipschitz image of \(J(B)\times S^{q-1}\) under \(((v,r),\omega)\mapsto(v,r\omega)\) on the bounded parameter range. Cover \(J(B)\) by balls of radii \(r_i<1\) whose sum is arbitrarily small. At scale \(r_i\) the unit sphere requires at most \(C r_i^{-(q-1)}\) balls, so the product covering gives \(\mathcal H^q(B)=0\). Hence \(\mathcal H^{n-1}(B)=0\). A closed set of this measure leaves each open physical ball path connected after deletion. From a point outside \(B\) the radial projection of \(B\) has zero surface measure on the sphere, by Lipschitz continuity away from the projection center. For two points in a ball outside \(B\), almost every intermediate point of the ball can therefore be joined to both by straight segments missing \(B\). A chain of balls along the original exterior path gives the native access.

For example, in \(\mathbb R^4\) take the quartic wall above and its section in the \((x_1,x_2)\)-plane. A finite union of arbitrarily large circles \(\{(v,r\omega):\omega\in S^1\}\), with arbitrary centers \(v\) in the section plane, has finite \(J\)-image. A sufficiently thin neighborhood of that union contains no matching rival at any frequency or incidence. This also allows compact families of circles provided their center-radius triples have zero one-dimensional Hausdorff measure.
