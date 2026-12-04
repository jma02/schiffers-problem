# Planar soft walls with zeros in the measured normal derivative

One prescribed traveling plane wave at a fixed \(k>0\) determines the total field on the exterior of a proposed sound-soft obstacle. Suppose that the proposed obstacle \(D\) is a filled planar \(C^2\) Jordan domain. On its counterclockwise boundary \(\Gamma\), write \(q=\partial_\nu U\). Changing the choice of unit normal changes its sign everywhere and leaves the tests below unchanged. The first experiment applies to the prescribed plane wave. The next two experiments identify which parts of an argument can follow from shell eigenfunctions or from the local boundary equation.

## 1. A test for all properly contained sound-soft rivals

At each joint zero \(p\) of the two real components of \(q\), let \(t_p\) be the lesser boundary vanishing order of the two scalar conormals. Extend the unoriented phase
\[
              \ell=[\Re q:\Im q]\ \in{\mathbb RP}^1
\]
across \(p\) by its nonzero leading vector after division by the signed arclength displacement to the power \(t_p\). Let \(V\) be the total variation of this projective angle, in radians with period \(\pi\), and \(B=\sum_p t_p\). Define
\[
           p_*=\max\left(1,\left\lceil\frac{B+V/\pi}{2}\right\rceil\right).
\]
The variation is finite for physical \(C^2\) data, as shown below. Existence of any compact strictly smaller sound-soft rival contained in \(\operatorname{int}D\), with any finite number of disjoint admissible \(C^2\) components, implies
\[
   \lambda_{p_*+2}^{D}(D)<k^2,\qquad
   |D|>(p_*+1)\frac{\pi j_{0,1}^2}{k^2}.                    \tag{1}
\]
Here the superscript \(D\) on eigenvalues denotes Dirichlet conditions. A failed inequality excludes the whole class of properly contained candidates. Indeed if a rival contained in \(D\) touches its boundary, the [planar same-side contact lemma](../scratchpad/hard.md) propagates equality of the two walls around the connected outer Jordan component. The touching rival component then fills \(D\), leaving no room for further components. The weaker purely topological version uses \(V/\pi\ge|\deg\ell|\). For nowhere-zero \(q\), \(\deg\ell=2\operatorname{wind}q\). If a set of certified boundary jets or arcs gives a lower bound on \(B+V/\pi\), that lower bound can already be used in (1).

**The boundary orders.** No real quadrature of \(U\) vanishes identically in the physical exterior, as continuation to infinity would contradict the prescribed traveling plane. Its conormal cannot vanish identically on a true wall arc by Cauchy uniqueness. In a conformal boundary chart flattening a \(C^2\) wall, the zero-Dirichlet quadrature extends oddly, with its bounded Hölder potential extended evenly. At a zero of the conormal its first nonzero homogeneous term is \(c\Im(x+iy)^{t+1}\), with differentiated leading expansion and \(t\ge1\). This gives conormal asymptotics \(c'(s-s_0)^t+o(|s-s_0|^t)\) and exactly \(t\) rays of the nodal set in the interior half-disk. There are finitely many conormal zeros of each quadrature by isolation and compactness. Applying this to the two components constructs the continuous \(\ell\) at their finitely many common zeros, even for \(C^2\) walls. Away from these zeros the pulled-back fields are \(C^{2,\beta}\) by the reflected equation, so \(\ell\) is \(C^1\) there. The positive conformal scale factor in the conormal cancels projectively. The underlying expansion is [Helffer, Hoffmann-Ostenhof and Terracini, Theorem 2.1](https://www.numdam.org/item/10.1016/j.anihpc.2007.07.004.pdf).

**Selecting one quadrature.** Choose a real projection with kernel a line \(L\in{\mathbb RP}^1\). For almost every line in the angular *integration variable*, \(L\) is a regular value off the finitely many common zeros and differs from their limiting lines. At those zeros the projected conormal has exactly order \(t_p\). At all other intersections \(\ell=L\) its zeros have order one. Thus the number of scalar rays meeting the wall, with multiplicity, is
\[
                        M(L)=B+\#\ell^{-1}(L).
\]
The variation formula on the open smooth arcs, exhausted by compact subarcs, gives the average of the last term over \(L\) as \(V/\pi\). Each \(M(L)\) is even because the sign of the real conormal reverses precisely at odd orders around the closed wall. Whenever \(V<\infty\) some regular line therefore satisfies \(M(L)\ge2\lceil(B+V/\pi)/2\rceil\). If \(V=\infty\), the regular counts are unbounded. This is a deterministic existence statement for a scalar projection of the same data; the prescribed illumination is fixed throughout.

**Spectral conclusion.** If \(K\subset\operatorname{int}D\) is an equal-data smaller rival, then \(C=\operatorname{int}D\setminus K\) is connected and both real quadratures of its physical field vanish on every boundary component. They are two independent Dirichlet modes at \(k^2\). Rellich uniqueness and analytic continuation from the common exterior identify their outer conormal with the measured one. A scalar quadrature with \(M\ge2\) rays along the outer wall has at least \(1+M/2\) distinct nodal domains, independently of the holes. For clarity, join points in its \(M\) cyclically alternating boundary sign sectors by a separate compact embedded tree for each sign domain. An exterior disk on the compactified plane supplies a common center and short disjoint spokes to the sectors via a sufficiently thin wall collar. Truncate each at its sign-domain tree and contract the trees. In the resulting connected planar bipartite graph, each center's consecutive spokes end in opposite signs. There is no face of length two: distinct parallel edges would have to be consecutive at their center, and a lone twice-traversed bridge face would require a degree-one center. Hence \(M\le2(1+\#\text{sign domains})-4\). This also works at an even-order conormal zero, since the local scalar nodal rays give all intervening sectors in the same cyclic order. For \(M=0\) the eigenfunction still changes sign by orthogonality to the ground state. For details of the collar accesses see [the alternating-star argument](../scratchpad/soft-outer-current-first-doublet.md).

Consequently one quadrature has at least \(p_*+1\) sign domains. Courant applied with this eigenfunction placed first in its \(k^2\)-eigenspace gives \(N_{<}(C)\ge p_*\). Independence gives \(N_{\le}(C)\ge p_*+2\). Strict Dirichlet domain monotonicity and Faber–Krahn on each nodal domain give (1). For strictness, if \(\lambda_j(D)=\lambda_j(C)\), choose a nonzero combination of the first \(j\) zero-extended \(C\) eigenfunctions orthogonal to the strict lower spectrum on \(D\). It attains this eigenvalue on \(D\) and vanishes in the nonempty open removed obstacle, contrary to unique continuation in connected \(D\). The area is also strictly smaller in \(C\). Infinite variation would contradict finite spectral counting on \(C\).

**Exact maximization over finitely many projective lines.** There is a stronger finite version of (1). At any wall point \(s\), put \(t=0\) if \(q(s)\ne0\) and otherwise take its preceding common order. Choose oriented coordinates in the target so the first conormal \(a\) has order \(t\) and the second, \(b\), vanishes to the larger order \(v\) (it is the scalar projection with kernel \(\ell(s)\)). In a conformal boundary parameter \(x\) centered at \(s\), write \(a=A x^t+o(|x|^t)\) and \(b=D x^v+o(|x|^v)\), \(AD\ne0\). Use conormals of the pulled-back field to drop its positive conformal scale from the determinant. The differentiated leading expansions yield
\[
    a b'-a'b=AD(v-t)x^{t+v-1}+o(|x|^{t+v-1}).
\]
Indeed, after scaling the reflected solution of order \(j+1\) by that power, its \(C^1\) harmonic limit improves to \(C^2\) on a smaller disk by interior Schauder estimates: the scaled Hölder right-hand side is \(O(r^2)\), since the normalized fields have bounded \(C^1\) norm. At \(t=0\) it suffices that \(a'\) is bounded. The projective phase is strictly monotone on each nearby open side of *every* point of the wall. In particular common zeros and critical points off them form a finite marked set. On each complementary compactified interval the lift of the phase is monotone and has finite variation: an infinite turn at an endpoint would contradict the established projective limit. This proves the asserted finiteness of \(V\).

Let \(\mathcal L\) be the finite set of values of \(\ell\) at marks. For each such line individually, and at one line in every complementary interval of \({\mathbb RP}^1\), compute
\[
        M(L)=B+\sum_{\ell(s)=L}\bigl(v(s)-t(s)\bigr).
\]
If there are no exceptional values one line suffices. Each fiber is finite by boundary uniqueness for its scalar projection. The formula counts the full scalar conormal order, including at simultaneous exceptional points; it follows by taking the lesser order at all common zeros and then adding the excess order precisely at the points in the fiber. Away from the exceptional lines the finite fiber count is locally constant by ordinary inversion and compactness. Thus \(p_*=\max(1,\max_L M(L)/2)\) in (1) is also valid, and can be obtained from this finite list. Keeping the exceptional lines themselves handles the possibility of different local extrema at exactly the same angle. A lower bound on \(M(L)\) for any one line suffices for exclusion.

**What worked.** The score retains the multiplicities of common conormal zeros, counts phase backtracking, and needs only the outer wall. The older [winding bound](../scratchpad/boundary-winding.md) assumed the complex conormal never vanished. The existing [alternating-star proof](../scratchpad/soft-planar-vortex-mode-count.md) supplies its planar nodal count. **What remains.** If (1) holds, a one-wave collision has survived a necessary test. Determining a uniformly stronger constraint for every exterior scattering conormal remains unresolved here.

## 2. Opposite boundary windings and one sign of vortex charge in an exact shell

At every prescribed \(k>0\), there exist concentric annuli with two independent Dirichlet quadratures such that the inner and outer conormal windings are \(-m,+n\), respectively, for each integer \(m\ge0\) and all sufficiently large integers \(n\). Both curves are oriented counterclockwise. Every conormal is nonzero. The \(m+n\) interior vortices of the complex field are simple and all have charge \(+1\). Conjugation reverses both winding and vortex signs.

Normalize the provisional outer radius to 1 and denote the radial eigenvalues on \(a<r<1\) by \(\lambda_{l,j}(a)\). Substitution \(R=g/\sqrt r\) gives the interval operator \(-g''+(l^2-1/4)g/r^2\). At \(a=1/4\) ordinary Dirichlet comparison gives
\[
  \lambda_{m,2}\le4\pi^2/(1-a)^2+16m^2
       <\pi^2/(1-a)^2+n^2-1/4\le\lambda_{n,1}
\]
for every sufficiently large \(n\). For fixed \(m,n\) and \(a\uparrow1\) the potentials stay bounded and the radial gap \(3\pi^2/(1-a)^2\) reverses the ordering. Eigenvalue continuity on rescaling the interval gives a crossing \(\lambda_{m,2}=\lambda_{n,1}=k_*^2\). Dilating both radii by \(k_*/k\) realizes the prescribed \(k\).

Let the corresponding real radial functions \(R_m,R_n\) satisfy \(R_m'(a)=R_n'(a)=1\). The former has one simple interior node and the latter is strictly positive. At any radial Dirichlet resonance of order \(l\), the Bessel Wronskian applied to \(J_l(k_* r)Y_l(k_*a)-Y_l(k_*r)J_l(k_*a)\) gives
\[
     D_l=\left|\frac{R_l'(1)}{R_l'(a)}\right|
         =a\frac{|H_l^{(1)}(k_*a)|}{|H_l^{(1)}(k_*)|}.
\]
For \(0<x<y\) the ratio \(|H_l^{(1)}(x)|/|H_l^{(1)}(y)|\) increases strictly with \(l\ge0\). In Nicholson's representation \(|H_l^{(1)}(x)|^2=(8/\pi^2)\int_0^\infty K_0(2x\sinh t)\cosh(2lt)\,dt\), tilt the positive integration measure at \(y,m\) by \(\cosh(2nt)/\cosh(2mt)\). This tilt and \(K_0(2x\sinh t)/K_0(2y\sinh t)\) are strictly increasing in \(t>0\), so their covariance is positive. For the second monotonicity use \(P(z)=zK_1(z)/K_0(z)\), \(P'=(P^2-z^2)/z>0\); \(K_1>K_0>0\) follows from the positive integral representations. [Nicholson's formula](https://dlmf.nist.gov/10.9.E30)

Thus \(D_m<D_n\). The continuously extended quotient \(w=R_m/R_n\) runs strictly down from \(1\) to \(-D_m/D_n\). Indeed \((rR_n^2w')'=(m^2-n^2)R_mR_n/r\) is negative before the unique node of \(R_m\) and positive after it, while its primitive \(rR_n^2w'\) vanishes at both walls. Pick \(D_m/D_n<c<1\) and take
\[
               U=R_m e^{-im\theta}+cR_n e^{in\theta}.
\]
The inner and outer conormal windings follow from strict dominance of the first and the second terms respectively. A zero requires \(w=c\) and \(e^{i(n+m)\theta}=-1\). The sign of its Jacobian in positively oriented coordinates \((r,\theta)\) is the sign of \(w'(r)[-(n+m)c]\), which is positive.

Each real radial solution \(AJ_l+BY_l=(A+iB)J_l-iB H_l^{(1)}\) extends to a regular incident and an outgoing scattered term. The finite regular sum is one entire Herglotz illumination with smooth trigonometric-polynomial density. Both disks therefore have the same complete outgoing scattering pattern for this single chosen *superposition*. It has finitely many angular modes, whereas a traveling plane wave has infinitely many. **What worked.** Equality of the two wall windings, a bound on their signed difference, and compulsory occurrence of opposite vortex charges all fail for exact radiating shell examples. **What remains.** These are controls for the proposed invariant. They do not produce an equal-data pair for the traveling plane wave.

## 3. The two sides of a curved soft wall can have different phase degrees

Suppose a complex Helmholtz field \(U=f+ig\) extends analytically across a regular closed analytic soft wall. In a positive arclength-conformal coordinate \(x+iy\) with \(x\) counterclockwise and \(y>0\) towards the enclosed side, write \(F=f/y,\ G=g/y\). These agree up to a positive factor with division by a global signed defining function. A common simple conormal zero means that \((F_x,G_x)(0)\ne(0,0)\). Rotate the target through an orientation-preserving angle so \(F_x(0)\ne0\), solve \(F(\xi(y),y)=0\), and let \(h(y)=G(\xi(y),y)\). If \(h=c y^b+O(y^{b+1})\), \(c\ne0\), the local degree of \((F,G)\) is zero for even \(b\) and \(\operatorname{sgn}(F_xc)\) for odd \(b\). This follows by the domain change \((x,y)\mapsto(F,y)\), then restriction of \(G\) to \(F=0\). Identically zero \(h\) gives a common analytic zero arc instead. If all common conormal zeros are simple and isolated in the divided map, sufficiently close parallel curves have no zeros. Their phase degrees satisfy
\[
      w_{\rm exterior}-w_{\rm interior}=\sum_{q(p)=0}\operatorname{ind}_p(F,G).
\]
This is boundary degree in the collar, and the sign change of the scalar defining function between sides does not affect either winding. The jets in this formula can be computed from the wall geometry and conormal of an analytically extendible field.

**A closed analytic example.** Take any analytic Jordan curve with curvature derivative \(\kappa'(0)\ne0\) at some arclength coordinate 0, for instance an ellipse away from its axes. Let \(\gamma\) be its oriented arclength parametrization, of period \(L\), and use the holomorphic extension \(\gamma(x+iy)\) on a narrow collar. The pulled-back potential is \(V=k^2|\gamma'(x+iy)|^2\); \(V(x,0)=k^2\) and \(V_y(x,0)=-2k^2\kappa(x)\). Set \(C=k^2\kappa'(0)/6\); the sole term odd in \(x\) up to quadratic order is \(-12Cxy\). Prescribe the zero Dirichlet data and the analytic normal data
\[
 f_y(x,0)=\sin(\lambda x)/\lambda,\qquad
 g_y(x,0)=(\sin(\lambda x)/\lambda)^3+(1-\cos(\lambda x))^4,\qquad
                       \lambda=2\pi/L .
\]
Analytic Cauchy uniqueness glues the local solutions into a two-sided collar. The two normal data have only one common zero, at 0 modulo \(L\).

There \(f\) starts with \(xy\) and \(g\) with \(x^3y-xy^3\). Even-in-\(x\) potential terms preserve the \(x\)-odd parity of the Cauchy jets relevant at these orders. The first even-in-\(x\) corrections to \(f,g\) are respectively
\[
 C(x^2y^4-y^6/15),\qquad C(x^4y^4-4x^2y^6/5+y^8/35).
\]
Applying the Laplacian gives \(12C x^2y^2\) and \(12C(x^4y^2-x^2y^4)\), and both corrections have zero Cauchy data. The even contribution to \(g_y(x,0)\) begins at order eight and affects \(g\) only at total degree nine. Consequently \(\xi(y)=Cy^5/15+O(y^6)\) and \(h(y)=-4Cy^7/105+O(y^8)\). The unique common conormal zero has index \(-\operatorname{sgn}\kappa'(0)\). In particular the phase windings of arbitrarily close parallels on the two sides differ by precisely one. The [exact rational jet check](winding_jet_check.py) also tests independently perturbed conformal-equation jets.

The actual degree pair \((w_{\rm exterior},w_{\rm interior})\) is \((0,1)\) for \(\kappa'(0)>0\) and \((1,0)\) for \(\kappa'(0)<0\). On the wall arc \(0<x<L\) the first conormal is positive and then negative, and the second is positive at \(L/2\). Its lifted angle therefore runs from limiting angle \(0\) to \(\pi\). Across the omitted common zero on a nearby parallel the additional limiting turn is \(-\pi\) for \(h(y)>0\) and \(+\pi\) for \(h(y)<0\). Indeed \(F_x>0\) there, and the graph passes above or below the origin according to that sign.

**What worked.** This identifies a curvature-dependent signed wall contribution missed by identifying the two parallel degrees across a vanishing conormal. **What remains.** Prescribed analytic Cauchy data produce a Helmholtz solution on a collar. A traveling plane at infinity and a second wall are additional global requirements.

## 4. Comparison with the slit-limit arguments

John's experiments 124–131 concern a limiting slit under additional spectral and geometric hypotheses. In particular 126 uses opposite-face conormal brackets of a simple limiting third mode, 130 tests its local continuation, and 131 uses face ordering to derive a square-root tip coefficient. The annulus in §2 uses exact modes at a selectable repeated eigenvalue, and the collar in §3 has a single soft wall. Neither construction contradicts those slit-limit constraints. The score in (1) requires no slit limit, incidence variation or random choice of obstacle.
