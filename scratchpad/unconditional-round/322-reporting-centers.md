# A size budget for every candidate in one far-field list

Fix a traveling plane wave, wavenumber \(k>0\), and its full complex far field in dimension \(n\ge2\). Consider the entire family of bounded nonempty regular closed sound-soft solids with connected exterior that give this measurement. For each member \(D\), let \(r_D=k\operatorname{rad}(D)\) be its scaled minimum enclosing radius. Write \(j=j_{n/2,1}\) for the first positive zero of \(J_{n/2}\), and \(s_+=\max(s,0)\). Then
\[
                \sum_D (1-r_D/j)_+^n\le1.                         \tag{1}
\]
For an arbitrary family the sum means the supremum over finite subfamilies. In particular the members with \(r_D<j\) are at most countable. For \(a<j\), at most \(\lfloor(j/(j-a))^n\rfloor\) members have \(r_D\le a\). Neither the location of their centers nor their boundary regularity is prescribed. Members of arbitrarily large size are permitted in the same family.

Work with \(k=1\). A ball of radius strictly less than \(j\) has at most one Dirichlet eigenvalue through one. Its first nonradial frequency is \(j/r\) and the second radial zero exceeds \(j\) by interlacing. Such a ball cannot contain two different candidates. Indeed a material discrepancy supplies a nonzero chamber of one candidate that misses their unbounded common exterior and therefore lies in the ball. Its two real quadratures and their modulus supply three independent trials of energy at most one. The Sobolev restriction argument applies to arbitrary regular closed walls. [Ball spectrum and chamber comparison](../finite-waves-for-arbitrary-regular-closed-solids.md)

There is a point \(p\) in the convex hull of every candidate. Here is why the common intersection is nonempty even for a finite family with disconnected solids. The outgoing germ continues to the exterior of each convex hull using that candidate's scattered field. The exterior of the union of any two compact convex sets is connected in \(n\ge2\). From a point outside both choose a separating normal for each set and a nonzero escape direction with nonnegative projection on both normals. This gives a ray to infinity. The continuations thus agree on overlaps. If the convex hulls had empty intersection, the glued scattered field would be entire and outgoing, hence zero. A nonempty sound-soft regular closed solid cannot have identically zero far field for a traveling plane. Its extended total divided by that nonvanishing plane would be a nonconstant locally Sobolev indicator. The finite intersection property inside any one compact hull also gives the point for an infinite family. [Least convex scattering support](../convex-hulls-of-the-full-one-wave-list.md)

For each \(D\) with \(r_D<j\) choose a center \(x_D\) of its smallest enclosing ball. The open ball of radius \(j-r_D\) about \(x_D\) parametrizes reporting centers from which \(D\) fits in a ball of radius strictly below \(j\). These open sets of centers are disjoint for different candidates. If a point belonged to two of them, a single concentric ball of radius strictly below \(j\) would enclose both obstacles. Moreover \(|x_D-p|\le r_D\), so all these open sets of centers lie in \(B_j(p)\). Adding their volumes yields (1).

More generally let \(T\) be a bounded open convex set with \(\lambda_3^D(T)>1\). The translations
\[
                      X_D=\{x:D\subset x+T\}
\]
for distinct candidates are disjoint open sets. All lie in \(p-T\). Consequently \(\sum_D |X_D|\le |T|\). A single translation cannot contain two candidates by the same chamber comparison. Allowing strict containment in a translated open ball likewise gives (1), because the open ball of reporting centers used above is a subset of the allowed translations.

The estimate assigns no positive weight to an obstacle with \(r_D\ge j\). In the plane the three-candidate comparison gives a sharper uniform count for the smaller explicitly verified radii. The question whether two unrestricted regular closed solids can produce the same one-wave pattern stays open.

## Counting smooth candidates of any prescribed size

For the one-sided \(C^{1,\mathrm{Dini}}\) class, the finite-list tree gives a version at every reporting radius \(b>0\). In scaled coordinates set
\[
 m(b)=\left\lfloor N_{B_b}^{\le}(1)/3\right\rfloor .
\]
At any fixed center, no more than \(2^{m(b)}\) candidates fit in its radius-\(b\) ball, and at most \(1+m(b)\) connected candidates do. To check this with rivals outside the reporting ball, run the finite-list tree only on candidates contained in the ball. Every assigned chamber in a growing-exterior step is trapped behind the earlier joint exterior, which contains the outside of the ball. Every chamber assigned by a replacement lies within the replaced material component. The constructed witness retains those disjoint chambers in the ball and the three Dirichlet trials per chamber add. One may also bound the chamber count by \(|B_b|/(2v_1)\) using the two sign domains, where \(v_1=\omega_n j_{n/2-1,1}^n\). [Tree with a local enclosure](184-far-guard.md) · [Finite-list proof](../../finite_list_short.tex#L581)

The reporting-center sets now overlap at most \(2^{m(b)}\) times. Integrating that pointwise multiplicity on \(B_b(p)\) gives
\[
 \sum_D(1-r_D/b)_+^n\le 2^{m(b)},\qquad
 \sum_{D\ {\rm connected}}(1-r_D/b)_+^n\le 1+m(b).                \tag{2}
\]
In particular, if \(L_a\) counts **only** the candidates with \(r_D\le a\), then for every \(b>a\),
\[
 L_a\le [b/(b-a)]^n 2^{m(b)} .
\]
The constants are uniform over the incident measurement and all disk or ball locations. For instance, take \(b=a+1\). As \(a\to\infty\), Weyl's law for the ball yields
\[
 \log_2\max(1,L_a)\le
 \left[\min\left\{\frac{\omega_n^2}{3(2\pi)^n},
                 \frac1{2 j_{n/2-1,1}^n}\right\}+o(1)\right]a^n .
\]
The \(n\log_2(a+1)\) from averaging the centers is lower order. In the plane this gives coefficient \(1/12\). It is an upper bound on the part of the list in a radius class. The full planar list when **only the true solid** has radius at most \(a\) is a different quantity, for which the established logarithmic bound is \(O(\max(1,a)^5)\). [Weyl’s law](https://link.springer.com/article/10.1007/s13373-016-0089-y) · [Full-list bound from the true radius](238-lobe-list.md)
