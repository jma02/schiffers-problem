# Half-wavelength separation of extrema bounds the complete one-wave list

Fix the attainable full far field of one traveling plane wave at \(k>0\) in dimension \(n\ge2\), and use the admissible one-sided \(C^{1,\mathrm{Dini}}\) walls and connected physical exteriors of the [finite-list theorem](../finite-list/finite_list.tex). Put \(G=\operatorname{int}H_F\), the open part of the complement of the common unbounded nonzero chamber. For a fixed angle \(\alpha\), locate possible positive local maxima of the real quadratures \(\pm\Re(e^{-i\alpha}U)\) in \(G\). It suffices to use supersets \(Z_+,Z_-\) containing these points on every possible physical branch. The union over all spatial analytic determinations reached from the measured germ at infinity is intrinsic. Paths may cross zeros and leave \(G\). A finite collection of sheets used in place of that union requires a certificate of exhaustiveness at the points in question.

Let \(p\) be the maximum number of pairs consisting of a point of each sign such that *all* the selected spatial points are mutually at least \(\pi/k\) apart. The maximum is finite because \(G\) is bounded. For the full number \(L\) and connected count \(L_c\),
\[
             L\le 2^p,\qquad L_c\le1+p .
\]
In particular, if every opposite-sign pair is closer than \(\pi/k\), the list is a singleton. At one phase a cover of both peak sets by \(q\) sets of diameter less than \(\pi/k\) gives \(p\le\lfloor q/2\rfloor\). If the cover contains all possible positive maxima for **all phase rotations**, the stronger exponent is \(\lfloor q/3\rfloor\). In that case even two separated clusters of possible maxima exclude the last ambiguity, regardless of the diameter or population of their union. Each individual cluster must have diameter less than \(\pi/k\).

## An elliptic two-point comparison

Let \(P,Q\subset\mathbb R^n\) be disjoint bounded open sets. On them take positive solutions \(u,v\) of \(\Delta w+k^2w=0\), each continuous on its closed domain, zero on the boundary, normalized to maximum one. For \(x\in P,y\in Q\),
\[
        u(x)v(y)\le\sin^2(k|x-y|/2),\qquad |x-y|\le\pi/k .              \tag{1}
\]
Consequently every pair of their maximum points is at distance at least \(\pi/k\). No boundary derivative or boundary-space extension of a derivative is needed.

Write \(r=|x-y|>0\), \(e=(x-y)/r\), \(S=I-2ee^{\mathsf T}\), and apply the nondivergence second-order expression
\[
 B=\Delta_x+\Delta_y+2\sum_{ij}S_{ij}\partial_{x_i y_j} .
\]
Its coefficient matrix is positive semidefinite since its quadratic form at \((a,b)\) is \( |a+Sb|^2\). For a radial function of the difference, \(Bf(r)=4f''(r)\) since \(2(I-S)=4ee^{\mathsf T}\). Fix \(\kappa>k\), \(0<\epsilon<\pi/\kappa\), \(R=\pi/\kappa-\epsilon\). Let \(f(r)=\sin^2(\kappa(r+\epsilon)/2)\) for \(0\le r\le R\), so \(f(0)>0\) and \(f(R)=1\). On the boundary of \((P\times Q)\cap\{r<R\}\), with the product restricted by this inequality, either one physical value vanishes or \(f=1\). At \(r=0\) both points are in the respective frontiers if the product closure reaches the diagonal. Hence a maximum \(c>1\) of \(uv/f\) on the compact closure would occur in the interior.

At such a point \(\nabla\log u=(f'/f)e\), \(\nabla\log v=-(f'/f)e\), and the reflection takes \(-e\) to \(e\). Therefore
\[
  B(uv-cf)=c[-2k^2 f+2(f')^2/f-4f'']=2c(\kappa^2-k^2)f>0 .
\]
The last equality follows by differentiating \(f=g^2\) with \(g''=-\kappa^2g/4\). The Hessian of \(uv-cf\) at the maximum is negative semidefinite, giving a contradiction. Pass first to \(\epsilon\downarrow0\) and then \(\kappa\downarrow k\); the endpoint is immediate by normalization.

The constant for this general two-domain argument cannot be increased. Set \(a_B=\pi/(k^2-(n-1)\pi^2/B^2)^{1/2}\), for large \(B\). The adjacent translates of \((0,a_B)\times(0,B)^{n-1}\) across an end face have ground eigenvalue \(k^2\). Their product-sine eigenfunctions have maxima \(a_B\downarrow\pi/k\) apart. These are spectral examples. They assert neither a single traveling wave inducing these two functions nor a pair of matching obstacles.

## Strict separation on bounded domains

In bounded domains of dimension \(n\ge2\), the inequality in (1) is strict, including at the half-wavelength endpoint. Thus the covering sets in the one-phase and all-phase criteria may each have diameter at most \(\pi/k\).

Denote the preceding two domains and their normalized solutions by \(G_1,G_2\) and \(u_1,u_2\). Put \(R=\pi/k\) and write \(P=\log u_1(x)+\log u_2(y)\) and \(L=B\) for the two-point operator above. Use the unshifted \(Q(r)=\log\sin^2(kr/2)\) for \(r<R\), with \(Q=0\) for \(r\ge R\). Since the one-sided first derivatives agree at \(R\), \(Z=P-Q\) is locally \(C^{1,1}\) on \(G_1\times G_2\) for \(r>0\), and the weak comparison yields \(Z\le0\) throughout. On each sufficiently small neighborhood in the product,
\[
 |\nabla Z|^2\le K(-Z)
\]
for some \(K\ge0\). Indeed choose nested balls within the product. Pick a constant \(A>0\) at least the Lipschitz constant of \(\nabla Z\) on the larger ball and sufficiently large that \(p+\nabla Z(p)/A\) belongs to it for every \(p\) in the smaller ball. Taylor's lower bound at this point and \(Z\le0\) give \(|\nabla Z(p)|^2\le2A(-Z(p))\). Below \(R\), the exact equation is
\[
 (L+2\nabla Q\cdot\nabla)Z=-|\nabla Z|^2\ge KZ.
\]

Fix a pair \((x_0,y_0)\), put \(e_0=(x_0-y_0)/|x_0-y_0|\), let \(T\) be reflection in the perpendicular bisector of the segment, and work on the graph \(y=Tx\) on the \(x_0\)-side of this bisector. Here \(C=DT=I-2e_0e_0^T\) is constant. Writing \(h(x)=Z(x,Tx)\) gives \(LZ(x,Tx)=\Delta_x h(x)\) by the chain rule. The relation \(\nabla_yQ=C\nabla_xQ\) yields \(\nabla Q\cdot\nabla Z=\nabla_xQ\cdot\nabla h\), where \(\nabla_xQ\) denotes the first partial gradient in the ambient product. Consequently \(h\le0\) obeys the ordinary locally uniformly elliptic inequality
\[
 (\Delta+2\nabla_x Q\cdot\nabla-K)h\ge0
\]
on its open side \(0<|x-Tx|<R\), wherever the two points belong to their respective domains. All coefficients are locally bounded there and up to any product-interior point of the \(r=R\) face.

If \(h\) attains zero at an interior point with \(r<R\), the strong maximum principle gives \(h=0\) on its connected graph component. (The zero set is relatively open by local application on balls and relatively closed.) Choose any unit \(t\perp e_0\), which exists for \(n\ge2\). Move \(x=x_0+st,\ y=y_0+st\) along this graph. The distance remains constant until the first exit of one of the bounded domains, at finite positive \(s\). As that wall is approached, \(u_1u_2\to0\) and \(h\to-\infty\), a contradiction.

If equality holds at \(r=R\), both factors peak there. On the same graph \(r=2\operatorname{dist}(x,\operatorname{Fix}T)\), so \(r=R\) is a flat local face. A small ball tangent at the given point from the \(r<R\) side fits inside both domain constraints. Its interior has \(h<0\) by the preceding paragraph, while its boundary contact has \(h=0\). The classical Hopf boundary point lemma for the displayed elliptic inequality gives a strictly positive outward derivative. But \(\nabla u_1=\nabla u_2=0\) at the two maxima and \(Q'(R)=0\), so \(\nabla h=0\). This excludes equality at the cap.

## Selecting all the disjoint sign domains on one physical field

Fix one candidate. On each bounded complex-nonzero chamber \(A\), the chosen real phase is a nonzero Dirichlet eigenfunction orthogonal to the positive lower ground state, hence has both signs. It extends continuously as zero to the frontier of \(A\). Its positive maximum and negative minimum occur inside \(A\). Take the two connected sign domains containing these extremal points and normalize each signed solution by its positive maximum. Both solutions vanish on their entire frontiers. All the sign domains obtained from this candidate are pairwise disjoint, including opposite sign domains in the same chamber. Applying (1) to each pair simultaneously gives \(b(D)\le p\) for every candidate. The selected extrema are local extrema in the physical exterior, and their germs are reached through that connected exterior from infinity. The one-candidate carrier and the peeling argument for connected candidates in the manuscript give the two list estimates.

For the simultaneous phase test, take closures of the finitely many covering pieces, which preserves their diameters. A piece cannot contain extrema from two different chambers, even at different rotations, because the two positive sign domains still have disjoint supports. For a fixed chamber \(A\), the maximum \(h(\theta)=\max_{\overline A}\Re(e^{-i\theta}U)>0\) for every direction. This is continuous in the direction by compactness. For each closed covering piece, the directions attaining their maximum in that piece form a closed subset of the circle. Indeed a subsequence of maximizing points converges in \(\overline A\), and the positive limit value puts its limit in \(A\). This direction set contains no antipodal pair because joint maxima for opposite rotations are maxima on disjoint sign domains. If two closed antipode-free sets covered the circle they would be disjoint, since the antipode of a point in their intersection would be uncovered. Both would have to be nonempty and their disjoint closed cover would contradict connectedness. Thus there are at least three distinct pieces for each chamber, proving \(3b(D)\le q\). All phases here come from the same complex measurement.

The singleton implications also hold for compact regular-closed solids with one-sided Lipschitz walls and connected exterior. The variational quadratures are continuous up to those walls with zero values. For two different solids let \(O\) be their unbounded joint exterior. Some material ball of one lies in the other's fluid. The latter field is nonzero at some point in that ball and vanishes on \(\partial O\) wherever physically defined there, by the zero trace and identity on \(O\). Its nonzero chamber through that point is bounded. A certificate that forces every \(b(D)=0\) therefore excludes every distinct pair. The full numerical counts use the wall propagation theorem in its stated regularity.

## Localization and comparison with the basic estimates

Every positive local maximum in \(Z_+\) passes the first- and second-derivative tests for a maximum and a positive value, and similarly for the other sign. A region in which all reachable jets fail these tests can be discarded. One may also screen for potential **global** maxima of a sign domain using the Dirichlet heat kernel \(K_G\) of the known open region. For any selected sign maximum \(x_i\) and its sign domain \(P_i\), heat semigroup domination gives, for each \(s>0\),
\[
 e^{-s k^2}<\int_{P_i}K_G(s;x_i,y)\,dy\le\int_GK_G(s;x_i,y)\,dy .
\]
Indeed the normalized sign solution is a \(k^2\)-eigenfunction on \(P_i\). Apply its heat semigroup, evaluate at \(x_i\), and bound its initial values by one. The inequality is strict since this normalized eigenfunction is strictly less than one on an open subset and the connected-domain kernel is positive there. Domain monotonicity gives the comparison with \(G\). In particular only points where this strict survival test passes for every chosen time need derivative or continuation checks. All \(m\) chosen sign domains are disjoint, so for every nonempty subcollection \(J\) and arbitrary times \(s_i>0\) and weights \(a_i>0\),
\[
    \sum_{i\in J} a_i e^{-s_i k^2}
        < \int_G \max_{i\in J} a_i K_G(s_i;x_i,y)\,dy .
\]
One can use the free Gaussian as an upper bound. This gives a joint test of multiple potential extrema; its pairwise Gaussian estimate is weaker than (1). [Heat semigroup domination for arbitrary open sets](https://arxiv.org/abs/1410.1816)

Spatial packing in all of \(G\) is valid, but by itself does not sharpen the manuscript's volume bound. Write \(P(G)\) for the uncolored packing number in all of \(G\) at separation \(\pi/k\). A candidate's wall has zero volume, and the physical complex zero set in its fluid has zero volume by analyticity. Thus \(G\) differs in volume from \(H_F\) by zero: a point of \(H_F\setminus G\) must be on the physical wall or in the fluid zero set. In dimensions \(n\ge3\), maximality of a separated family covers \(G\) by balls of radius \(\pi/k\), and \(j_{n/2-1,1}\ge\pi\). Thus \(P(G)v_k\ge |H_F|\). For \(n=2\) average spatial translates of the square lattice of mesh \(\pi/k\). Some translate has at least \(k^2|G|/\pi^2\) points in \(G\), and \(v_k=\pi j_{0,1}^2/k^2>\pi^2/k^2\). In particular the two-sign unlocalized packing bound \(\lfloor P(G)/2\rfloor\) cannot be smaller than \(\lceil |H_F|/(2v_k)\rceil-1\). The signed analytic or heat localization is part of the informative estimate.

There are attained data for which the localized bound is strictly stronger than both the stated volume and enclosure spectral bounds. For the existing planar class of filled \(C^{1,\alpha}\) Jordan regions without any analytic wall arc, the native exterior complex zero set is locally discrete and each wall point prevents physical analytic continuation. Hence \(G\) is precisely the material interior, and neither sign has a reachable analytic extremum there. The peak exponent is zero. Taking any sufficiently large dilate of such a region makes its volume arbitrarily large at the prescribed \(k\). Its interior contains arbitrarily many disjoint balls of fixed radius whose ground eigenvalue is below \(k^2\). Thus every connected open enclosure containing the hidden set has arbitrarily many strictly lower Dirichlet eigenvalues. The uniqueness of this class follows already from the cited wall result. The example checks the numerical distinction between the list certificates. The all-phase cover and the half-wavelength comparison apply without restrictions on wall geometry. [No-analytic-arc barrier and discrete exterior zeros](one-wave-determines-a-planar-wall-with-no-analytic-arc.md)

## Weighted extrema in a thin enclosure

Let \(V\) be a convex open neighborhood of the compact hidden set \(H_F\). Suppose \(\phi\in C^2(V)\) is positive, \(\log\phi\) is concave, and \(-\Delta\phi=\mu\phi\) with \(\mu<k^2\). Put \(\sigma=\sqrt{k^2-\mu}\). On two disjoint bounded sign domains in \(H_F\), divide the two positive Dirichlet solutions by \(\phi\) and normalize each ratio \(v_i\) to maximum one. Then
\[
 v_1(x)v_2(y)\le \sin^2\big(\sigma |x-y|/2\big),
 \qquad |x-y|\le\pi/\sigma .
\]
The maxima of the ratios are therefore at least \(\pi/\sigma\) apart. At the chosen phase, both signed extrema are taken after division by \(\phi\). For the all-phase test, the function to maximize for each \(\theta\) is \(\Re(e^{-i\theta}U)/\phi\). The positive weight is bounded away from zero on \(H_F\). Each phase ratio takes both signs inside its chamber, extends continuously by zero to the chamber frontier, and depends continuously on \(\theta\) in the uniform norm on the closed chamber. The selection and antipodal-cover arguments above apply with pieces of diameter strictly less than \(\pi/\sigma\).

Indeed, with the reflected operator \(B\) of (1), write \(r=|x-y|\), \(e=(x-y)/r\) and \(b=(2\nabla\log\phi(x),2\nabla\log\phi(y))\). Each ratio solves \(\Delta v_i+2\nabla\log\phi\cdot\nabla v_i+\sigma^2v_i=0\). Thus \(P=\log v_1(x)+\log v_2(y)\) satisfies \((B+b\cdot\nabla)P+|\nabla P|^2=-2\sigma^2\). For \(\kappa>\sigma\), \(0<\epsilon<\pi/\kappa\), use \(Q=\log\sin^2(\kappa(r+\epsilon)/2)\) below the cap \(r=\pi/\kappa-\epsilon\). There \(BQ+|\nabla Q|^2=-2\kappa^2\). Since \(Q'\ge0\), concavity gives
\[
 b\cdot\nabla Q
 =2Q'\big(\nabla\log\phi(x)-\nabla\log\phi(y)\big)\cdot e\le0 .
\]
Consequently \([B+(b+\nabla P+\nabla Q)\cdot\nabla](P-Q)=2(\kappa^2-\sigma^2)-b\cdot\nabla Q>0\). A maximum of \(\exp(P-Q)\) greater than one must be interior, as the wall and cap bounds give zero and at most one, respectively. The sign of the reflected Hessian trace at this maximum gives a contradiction. The limits used for (1) give the weighted inequality.

For a planar strip \(|y|<W/2\) containing \(H_F\), the weight \(\phi(x,y)=\cos(\pi y/W)\) gives \(\mu=\pi^2/W^2\). Take \(k=1\). Consider an enclosure \(K\) consisting of three closed horizontally separated rectangles of length \(7\pi\) and width \(w=10\pi/\sqrt{97}\), centered on the strip axis. For \(W=5\pi/\sqrt{24}>w\), the weight is positive on a neighborhood of all three rectangles and \(\pi/\sigma=5\pi\). A chamber contained in \(K\) lies in a single rectangle. Its two closed half-rectangles have diameter \(\pi\sqrt{49/4+100/97}<5\pi\). The weighted all-phase test excludes a chamber in each rectangle, proving uniqueness for any data with \(H_F\subset K\).

Even in one rectangle, three points on its axis can have mutual distances greater than \(\pi\), so two sets of diameter at most \(\pi\) cannot cover the available region in the unweighted enclosure test. The enclosure-area count allows a chamber. Each rectangle's first Dirichlet eigenvalue is \(1/49+97/100<1\), so every connected open enclosure of the three full rectangles has at least three eigenvalues strictly below one. Applying the earlier spectral cost separately to each rectangle also excludes a chamber, since its second Dirichlet eigenvalue exceeds one. These comparisons use the geometric enclosure as input. Attainability of this particular \(K\) as a hidden set and the outcome of an analytic extremum search on a particular measured pattern are separate questions.

For comparison, Magnanini and Poggesi's Theorem 1.2 gives distance at least \(\pi/(2\sqrt{\lambda_1})\) between an individual ground-state maximum and the boundary of a domain with mean-convex boundary. Their Theorem 2.10 provides a corresponding one-point estimate below the maximum. The reflected comparison above applies to two disjoint sign domains with continuous zero values on their frontiers. [Magnanini and Poggesi, *The location of hot spots and other extremal points*](https://arxiv.org/abs/2005.13175)

## A sharper distance for a convex enclosure

For a smooth strictly convex enclosure of diameter \(D\) containing \(H_F\) compactly, take its positive ground state as the weight and write \(\mu\) for its first Dirichlet eigenvalue. Put \(a=\pi/D\), \(\sigma^2=k^2-\mu\). A bounded chamber requires \(\sigma^2>3a^2\) by the fundamental gap inequality and strict monotonicity for the supported trials. Put \(\tau=(\sigma^2+a^2)^{1/2}\). On \([0,\pi/\tau]\), \(h(t)=\sin(\tau t)/\cos(at)\) has a unique maximum at \(t_*\). Opposite weighted maxima require separation at least \(2t_*>\pi/\sigma\). The same scale applies to all the packing and covering bounds above. As \(\sigma^2\downarrow3a^2\), \(2t_*\to D\), while \(\pi/\sigma\to D/\sqrt3\). This limit follows from the derivative equation on compact subintervals and \(h(t)\to2\sin(at)\). [Proof in the manuscript](../finite-list/finite_list.tex) · [Ground-state log-concavity modulus, Theorem 1.5](https://arxiv.org/abs/1006.1686)
