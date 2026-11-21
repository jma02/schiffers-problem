# What a shrinking soft rival must reproduce in a nonsymmetric room

Fix \(n\ge2\), \(k>0\), and a traveling plane wave. All comparison solids have \(C^2\) boundary and connected exterior. A room is a ball whose outer collar is free of both true and comparison solids. We first quantify the information supplied by the outer Cauchy data without assumptions on the reference shape. We then give an all-frequency identification result for arrays of nonsymmetric shapes in two-sided neighborhoods of suitable references. The separation and neighborhood thresholds may depend on the fixed frequency.

## 1. A linear bound for the Cauchy defect of every small-capacity core

Fix \(B=B_R(0)\), a clearance \(0<\delta<R\), and \(k^2\notin\sigma_D(B)\). The radius can be chosen in any free outer collar since the exceptional radii are discrete. Let \(K\subset B_{R-\delta}\) be a compact soft solid, possibly with many components, and write \(c=\mathrm{cap}_{H^1}(K;B_{R-\delta/2})\). This is the infimum of the squared \(H^1\) norms of compactly supported cutoffs that equal one near \(K\). The usual whole-space \(H^1\) capacity is comparable here by multiplication by a fixed cutoff equal to one on \(B_{R-\delta}\).

There are \(c_*,C>0\) depending only on \(B,\delta,k\) such that for every \(c<c_*\), the outer Dirichlet-to-Neumann map at frequency \(k\) of \(B\setminus K\), with homogeneous Dirichlet trace on the inner wall, exists and satisfies
\[
 \|\Lambda_K-\Lambda_\varnothing\|_{H^{1/2}(\partial B)\to H^{-1/2}(\partial B)}
 \le Cc.                                                   \tag{1}
\]
In particular one measured outer Cauchy pair \((f,g)\) from any competing core \(K\) implies
\[
 \mathrm{cap}_{H^1}(K;B_{R-\delta/2})
 \ge\min\!\left\{c_*,
 \frac{\|g-\Lambda_\varnothing f\|_{H^{-1/2}(\partial B)}}
      {C(1+\|f\|_{H^{1/2}(\partial B)})}\right\}.           \tag{2}
\]
For \(f\ne0\) the 1 in the denominator can be dropped. The unknown obstacle's full boundary map need never be measured.

**Uniform invertibility.** Choose \(0\le\chi\le1\), supported in \(B_{R-\delta/2}\), equal to one near \(K\), with \(\|\chi\|_{H^1}\le2\sqrt c\). The zero extensions from \(H^1_0(B\setminus K)\) lie in \(H^1_0(B)\), so perforation can only raise the ordered Dirichlet eigenvalues. Write \(m\) for the number of eigenvalues of \(B\) below \(k^2\), counted with multiplicity. If \(m>0\), let \(X\) be their fixed spectral subspace. On \(X\), multiplication by \(1-\chi\) differs from the identity by \(O(\sqrt c)\) in \(H^1\) operator norm, since its elements have uniform \(C^1\) bounds on the interior supporting ball in terms of their \(L^2\) norm. Min–max gives
\[
 \lambda_m(B\setminus K)\le\lambda_m(B)+O(\sqrt c),\qquad
 \lambda_{m+1}(B\setminus K)\ge\lambda_{m+1}(B).
\]
For \(m=0\) only the second bound is needed. Thus a fixed interval about \(k^2\) misses the perforated spectrum for all sufficiently small \(c\). In its Dirichlet eigenbasis the inverse of the form \(Q(u,v)=\int_B(\nabla u\cdot\nabla\bar v-k^2u\bar v)\) from the energy dual to \(H^1_0(B\setminus K)\) has norm at most \(\sup_{\lambda\in\sigma_D(B\setminus K)}(1+\lambda)/|\lambda-k^2|\), uniformly bounded by this gap.

**Two cutoff factors.** Let \(\psi_f\) solve the unperforated Dirichlet problem with boundary trace \(f\). Its \(H^1(B)\) norm and its \(C^1\) norm on the support region of \(\chi\) are bounded by \(C\|f\|_{H^{1/2}}\) by the nonresonant solution bound and interior estimates. Write \(u_K\) for the perforated solution, extended by zero on \(K\). Then \(w=u_K-\psi_f\in H^1_0(B)\), and \(y=w+\chi\psi_f\in H^1_0(B\setminus K)\). Testing against that perforated space gives \(Q(y,\phi)=Q(\chi\psi_f,\phi)\). Uniform invertibility gives
\[
 \|w\|_{H^1(B)}\le C\sqrt c\,\|f\|_{H^{1/2}}.
\]
For a second outer trace \(h\) use \(\psi_h-\chi\psi_h\) as a lifting in the perforated problem. Since \(Q(w,\psi_h)=Q(\psi_f,\chi\psi_h)=0\), subtraction yields the exact identity
\[
  \langle(\Lambda_K-\Lambda_\varnothing) f,h\rangle
       =-Q(w,\chi\psi_h).
\]
The second cutoff factor is \(O(\sqrt c)\), proving (1). If \(c\ge c_*\), (2) is automatic. Otherwise \(g=\Lambda_Kf\) and (1) proves it.

**What worked.** A fixed free collar and one appropriately placed sphere give a lower capacity bound even for interleaved pieces with no common small enclosing ball. No spectral condition on the true obstacle enters. The constants in (1) are qualitative unless estimates for the chosen empty room are supplied.

## 2. Detecting each nonsymmetric room from a single incident wave

For a nonempty isolated soft obstacle \(D\Subset B_{R-\delta}\), let \((f_D,g_D)\) be the one-wave total-field Cauchy pair on \(\partial B\). Then
\[
                g_D-\Lambda_\varnothing f_D\ne0.             \tag{3}
\]
Equality would glue the empty-ball solution to the exterior physical total, producing an entire Helmholtz field whose difference from the incident wave is outgoing. This difference vanishes, while the incident plane wave has no zeros to meet the soft trace on \(\partial D\). Equation (2) thus gives a positive lower bound for the capacity of every obstacle in the room that can reproduce the isolated data. The same lower bound, with a decreased constant, persists for outer Cauchy pairs sufficiently close to \((f_D,g_D)\).

In particular take any fixed finite library of nonempty regular soft obstacles, of arbitrary size and symmetry. Place arbitrarily many translates in a finite array, with centers satisfying
\[
       \eta=\max_i\sum_{j\ne i}(k|c_i-c_j|)^{-(n-1)/2}.
\]
For sufficiently small \(\eta\), every equal-data soft rival has positive capacity bounded below **in each room separately**, uniformly in the number and locations of the centers. To see this, take large fixed disjoint containing rooms. The single-obstacle outgoing solution operators have bounded local norms and \(O(r^{-(n-1)/2})\) far bounds, uniform in the finite library. On the maximum of the incoming local Helmholtz norms, the interaction has operator norm \(O(\eta)\). For each room the physical Cauchy pair therefore converges to its isolated pair after removal of the incident phase at its center. Outside large fixed room balls the true scattered modulus is bounded by \(C(T^{-(n-1)/2}+\eta)<1\), using the nearest center and bounding all other distances below by half their distance to it. The connected exterior of these balls is accordingly in the unbounded common exterior for every rival by first wall contact. Take the measurement radius a little larger than \(T\), with \(k^2\) outside its empty Dirichlet spectrum. Each candidate core has fixed clearance from that sphere, and its Cauchy pair there is the measured one. Equations (2) and (3) apply in every room. [Separated component construction](separated-components.md)

**What worked.** The shrinking-rival contradiction for a positive limiting ball extends to every nonempty nonsymmetric reference. It also excludes cores supported in arbitrarily small neighborhoods of any fixed compact set of zero \(H^1\) capacity, since their capacities then tend to zero by the defining cutoffs. **Where it stops.** The lower bound alone allows a second core of positive capacity in the same room. It does not show that a mismatching core must shrink.

## 3. A shape class where every mismatching room can be excluded

Let \(D_1,\ldots,D_\ell\) be a fixed finite list of bounded \(C^2\) reference solids with connected exteriors. For the prescribed \(k,d\), assume for each reference that the set in its exterior where its isolated total field is nonzero is path connected. Balls of any fixed radii have this property for every \(k,d\), as do the nonaxially illuminated rotational references of the [connected exterior proof](soft-rotational-squeezed-neighborhood.md). The references entering the criterion can themselves be nonsymmetric.

There exist \(\epsilon_0,\eta_0>0\) with the following property. Fill each room by a true admissible soft solid \(T_i\) squeezed between the inner and outer \(\epsilon_0\)-offsets of a translated member of the library. Place the rooms at centers with interaction row \(\eta<\eta_0\). Then each equal-data rival is contained in the full true solid. Moreover, suppose each connected boundary component of the true solid has an open patch containing no real-analytic open subpatch. Then the true solid is identified among all admissible soft rivals. One can substitute any of the weaker marked-germ conditions from [the fixed-shape audit](connected-field-review.md), including a single smooth nonanalytic germ on each true boundary component. The number of rooms is unrestricted.

For uniformity, argue by contradiction with both the offsets and rows tending to zero. Single-room zero-extended solution bounds hold uniformly under the squeezes, including for bounded regular incoming waves on a fixed enclosing neighborhood. To verify this, an unbounded sequence normalized to unit energy has vanishing incoming data. Weak compactness in an enclosing ball gives a limit which vanishes almost everywhere in the reference solid by inner inclusion. The outer inclusion admits each compact exterior test eventually, and the limiting exterior energy space is the Dirichlet space by the Lipschitz reference boundary. On a free outer collar, the outgoing Green representation passes to the limit by local elliptic convergence, giving homogeneous outgoing behavior. Exterior uniqueness forces the limit to vanish. Strong \(L^2\) compactness and the real outer-boundary energy identity give convergence of the gradients to zero as well, a contradiction. One may take the energy sphere strictly inside the available free collar, or control its Cauchy data from a smaller regular sphere by outgoing representation plus the incoming norm. The same argument without normalization gives smooth compact exterior convergence of the isolated totals to the reference for converging incoming waves. A fixed free sphere gives uniform \(r^{-(n-1)/2}\) outgoing decay and its derivative bounds.

The maximum-norm interaction argument of section 2 therefore holds with the same constants along the sequence. All bounded components of the true exterior nonzero set lie wholly in individual rooms, since the exterior of the room balls forms a connected nonzero set. If a bounded component survives, choose one such room, translate it to zero, remove the incoming plane-wave phase, and pass to a fixed library type along a subsequence. The local total converges smoothly on every compact in the limiting reference exterior. Each point there with nonzero reference total has a compact zero-free path to a point a little outside the room. Truncate it at its first exit from a slightly enlarged ball, which is free of other rooms eventually. The path survives in the actual physical exterior and field, and its endpoint belongs to the unbounded nonzero component. Thus almost every point in the reference exterior part of this room is eventually in the unbounded component. The zero set of the nontrivial analytic reference total is Lebesgue null. Almost every point in the reference solid is eventually in the true solid by inner inclusion, and the reference boundary is null. Dominated convergence makes the total volume of bounded nonzero components in the chosen room tend to zero.

On any bounded nonzero component each real part of the true field vanishes continuously on its boundary. Its positive and negative truncations away from zero give \(H^1_0\) membership on the component. At least one projection is nonzero, so the component supports a Dirichlet eigenfunction at \(k^2\). Faber–Krahn gives a positive lower volume depending only on \(n,k\), contradicting the preceding limit. Thus the entire true nonzero exterior is path connected. From any of its points one can reach infinity through a nonzero path, which cannot first hit a same-data rival wall by Rellich and the Dirichlet trace. Density in the true exterior gives rival containment.

For the marker condition stated above, a nested rival touching a true boundary component has same-sided exposed tangent contact, so that entire component coincides by [contact propagation](contact-audit.md). If missed, the whole component lies in the rival exterior, where the analytic rival field vanishes on the true wall by equality from outside. On any marked patch a real nontrivial projection has nonzero normal derivative somewhere, since zero Cauchy data on an open patch force it to vanish throughout the connected rival exterior. Near that point the analytic implicit function theorem makes the wall analytic, contradicting the mark. All true boundary components must thus be shared. Connectedness of the rival exterior rules out leaving an unfilled region behind a shared wall.

For example, around each of arbitrarily many fixed-size balls one may replace a small cap by an asymmetric \(C^\infty\) one-sided flat bump in an analytic graph chart and retain the single smooth nonanalytic mark, or use \(C^2\) perturbations with dense \(|y_1-q_j|^3\) ridges on a chart subpatch to obtain the elementary open-patch mark. Other small deformations elsewhere on the same component may destroy all rotational symmetries. With a finite library of ball radii, all radii and \(k\) can be prescribed before choosing the two thresholds. [Smooth and finite-regularity markers](connected-field-review.md)

**What worked.** Escape paths for a fixed reference pass through an entire weakly interacting array, uniformly over the number of rooms. After they give containment, marked boundary components rule out inner rivals without an interior spectral bound. **Where it stops.** Widely separated arbitrary analytic nonsymmetric cores with uncontrolled exterior zero sets and arbitrary positive-capacity inner rivals remain outside this argument. The spherical proof uses a specific continuation through the sphere. In contrast, a true soft field cannot extend analytically through an open patch with no analytic open subpatch, by the same normal-derivative and implicit-function argument above.
