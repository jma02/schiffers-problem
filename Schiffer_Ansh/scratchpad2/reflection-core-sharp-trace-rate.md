# A one-ninth support rate from a longer convex wall test

Use the circle core \(C_d\), or the general support target \(H_{E,d}\) for a fixed smooth positively curved planar reference \(E\), from the [direct wall-trace theorem](quantified-planar-reflection-core.md). Let \(D\) be smooth convex and \(d_H(D,E)\le\epsilon\). Suppose a regular sound-soft rival \(K\subset E_{+\epsilon}\) is star-shaped about a point and has the same far field at \(k\ge1\) for the single traveling plane \(e^{ikd\cdot x}\). Then, uniformly in \(u,d\in S^1\),
\[
       h_K(u)\ \ge\ H_{E,d}(u)-C_E(\sqrt{\epsilon}+k^{-1/9}).      \tag{1}
\]
For the unit disk one may use \(h_{C_d}(u)\), including orientations on the lower hemisphere and its equator. The support estimate also applies when the rival protrudes outside \(D\), as long as it stays in the stated outer reporting body. For a convex rival the ball and ellipse core inclusions in the source theorem inherit the rate in (1). The constants here are qualitative.

Fix a tested wall point \(p\in\partial E\) with outward normal \(\nu\) satisfying \(d\cdot\nu\le0\). It is either a specular test, for which \(r=d-2(d\cdot\nu)\nu\) satisfies \(u\cdot r=0\), or a grazing test with \(r=d\). For the disk, negative-elevation support uses the equatorial point on the side of \(u\), also at the downward vertical where either works. In either case the point gives the desired support value \(u\cdot p\). Suppose \(u\cdot p-h_K(u)\ge s>0\), with \(s\) bounded above by a sufficiently small fixed constant. It suffices to treat \(\epsilon\le c_0s^2,\ ks^2\ge1\); the remaining regimes directly imply (1).

**Convex source cutoff.** Put \(L=E_{+\epsilon}\cap\{u\cdot y\le h_K(u)\}\). This is a bounded convex set containing \(K\) and has perimeter bounded in terms of \(E\). With \(\delta=c_2s^2\), take a smooth cutoff equal to zero on \(N_{\delta/4}(L)\), one outside \(N_\delta(L)\), and with derivatives of orders one and two bounded by \(C/\delta,C/\delta^2\). Convolution of an intermediate parallel set gives such a cutoff. Its derivative support has area \(O_E(\delta)\), since the exterior parallel collar of a planar convex set has area \(P(L)\delta+\pi\delta^2\). Multiply the outgoing scattered field by this cutoff and extend by zero. Its outgoing free-space source \(H\) is the commutator of the Laplacian with the cutoff. The fixed-radius star-shaped resolvent in the source theorem gives \(\|U_K^s\|_2\le C_E,\ \|\nabla U_K^s\|_2\le C_E k\). Cauchy–Schwarz over the collar gives
\[
           \|H\|_1\le C_E(k\delta^{-1/2}+\delta^{-3/2})
                       \le C_E k/s.                                \tag{2}
\]
This argument uses the perimeter of the enclosing convex cap, with no perimeter bound for \(K\). [Dirichlet star-shaped resolvent, Condition 2.4 and Theorem 2.5](https://arxiv.org/pdf/1801.08095)

**A wall interval of length proportional to the support deficit.** In fixed tangent coordinates at \(p\), write the graph of \(D\) as \(x(t)=p+tT+f(t)\nu\). On \(|t|\le\ell=c_1s\), the two-sided parallel-body squeeze and concavity give
\[
 |f(t)|\le C_E(\epsilon+t^2),\qquad
 |f'(t)|\le C_E(\sqrt{\epsilon}+|t|),\qquad
 \operatorname{Var}_{[-\ell,\ell]} f'\le C_E(\sqrt{\epsilon}+\ell).
\]
The slope bounds follow from one-sided secants on a slightly larger interval; the total variation uses monotonicity. Let \(z\) be in the source collar, and put \(R=|x(t)-z|,\ v=(x(t)-z)/R\). The cap gives \(u\cdot(p-z)\ge s-\delta\), hence \(R\asymp |p-z|\ge c s\) after choosing the constants small. The rolling quadratic support bound for \(E\) gives
\[
  (p-z)\cdot\nu\ge c_E|p-z|^2-C_E(\epsilon+\delta).
\]
It follows by comparing \(z\) with a point of \(E\) at distance at most \(\epsilon+\delta\). The bound for \(f\), including the quadratic cost of a tangential move over the longer patch, now gives \((x(t)-z)\cdot\nu\ge c'_E R^2\). Choose \(c_0,c_1,c_2\) small enough, depending only on \(E\), throughout. In particular \(v\cdot\nu\ge c'_E R\), \(|v-d|\ge c_Es\), and \(v\cdot\nu_t>0\) for the actual wall normal \(\nu_t\): the normal changes by \(O_E(\sqrt{\epsilon}+\ell)\) with arbitrarily small coefficient of \(s\).

At a specular test \(u\cdot v\ge (s-\delta-O_E(\ell+\epsilon))/R\ge c_Es\), so \(|v-r|\ge c_Es\). At grazing the latter follows from \(r=d\). For \(r_t=d-2(d\cdot\nu_t)\nu_t\) one has \(|r_t-r|\le C_E(\sqrt\epsilon+\ell)\), so \(|v-r_t|\ge |v-r|/2\). All estimates hold on the entire interval in both cases, even when the incident ray is exactly tangent.

**Variation of the reciprocal oscillatory derivative.** For \(\phi=R-d\cdot x(t)\), write \(a=|v-d|,\ b=|v-r|\) and \(\widetilde b=|v-r_t|\). Reflection of \(d\) across the unit tangent gives the exact identity
\[
             |\phi'|=\tfrac12 |x'|\,a\,\widetilde b.
\]
Both \(a,b\) are at least \(c_Es\), and \(\widetilde b\ge b/2\). As \(t\) increases the argument of \(v\) moves monotonically: its derivative is the signed determinant of \(v,x'\) divided by \(R\), and \(v\cdot\nu_t>0\). Its total change is \(O_E(\ell/s)=O_E(1)\). For a fixed unit vector \(w\), integration along such a swept arc on which \(|v-w|\ge c_E s\) gives
\[
              \int\frac{|dv|}{|v-w|^2}\le C_E/s,
\]
by \(|e^{i\theta}-1|=2|\sin(\theta/2)|\). Also \(\operatorname{Var}r_t\le C_Es\), and \(|x'|\) is bounded above and below with uniformly bounded variation. Differentiating the reciprocal product gives the bound
\[
 \operatorname{Var}(1/\phi')
 \ \le\ C_E\left[s^{-2}
 +\int\frac{|dv|}{a^2 b}
 +\int\frac{|dv|}{a b^2}
 +s^{-3}\operatorname{Var}(r_t)\right]\ \le\ C_Es^{-2}.          \tag{3}
\]
Here \(\phi'\) never vanishes and its sign is constant. Estimate (3) treats both tangent-phase factors at grazing. Bounding the second derivative of the full phase by its supremum discards this estimate.

**Testing a true-wall trace.** The patch lies strictly in \(\{u\cdot x>h_K(u)\}\), at positive distance from the cutoff collar. To reach it in the common exterior, approach from points just outside the convex \(D\) in this open half-plane. For any such point take a separating unit normal \(n\) for the point and \(D\). There is a unit direction with nonnegative scalar product against both \(n\) and \(u\), even if \(n=-u\). The ray in that direction stays outside \(D\) and above the deficient support plane all the way to infinity. Rellich therefore gives \(U_K^s(x(t))=-e^{ikd\cdot x(t)}\) on the test wall, also for protruding rivals inside the reporting body.

Use a nonnegative smooth mass-one bump \(\chi_\ell\) in \(dt\) supported on the patch. Both \(\|\chi_\ell\|_\infty\) and \(\|\chi_\ell'\|_1\) are \(O_E(s^{-1})\). Write the free outgoing kernel as \(e^{ikR}b_k(R)\). Since \(kR\ge1\) for the small deficits considered, the order-zero Hankel estimates give
\[
  |b_k|\le C_Ek^{-1/2}s^{-1/2},\qquad
  |\partial_t b_k|\le C_Ek^{-1/2}s^{-3/2}.
\]
Integrate once by parts in the demodulated kernel, using (3) and \(1/|\phi'|\le C_Es^{-2}\):
\[
 \left|\int \chi_\ell b_k(R)e^{ik\phi}\,dt\right|
 \le k^{-1}\left(\|(\chi_\ell b_k)'\|_1\|1/\phi'\|_\infty+
            \|\chi_\ell b_k\|_\infty\operatorname{Var}(1/\phi')\right)
 \le C_Ek^{-3/2}s^{-7/2}.
\]
Integrating against (2) bounds the normalized unit wall pairing by \(C_E k^{-1/2}s^{-9/2}\). This forces \(s\le C_Ek^{-1/9}\). If the deficit is above the fixed small cutoff, first test half that cutoff and then use boundedness of both bodies to adjust \(C_E\), as in the source theorem.

**What worked.** A convex enclosing cap reduces the source cost. Its quadratic separation lets the wall test use length proportional to \(s\). Positive rotation of the arrival direction then controls the reciprocal phase derivative without derivatives of curvature.

**What remains.** A rival protruding beyond the reference's outer parallel body may place sources on the incoming side of the test wall. The proof does not furnish (1) for such unrestricted locations, nor does the support estimate identify a whole obstacle.
