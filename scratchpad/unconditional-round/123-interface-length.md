# A positive length of zero companion pressure, with no component bound

Let \(W\) be a fixed connected planar \(C^2\) sound-soft host with connected exterior. Suppose \(\lambda_2(W)<\mu=\lambda_3(W)<\lambda_4(W)\). At a possible exceptional incidence \(d_*\) at \(k_0=\sqrt\mu\), let \(f\) be the entire real pressure phase and assume it has two nodal domains inside \(W\). Its interior nodal curve \(S\) is a simple analytic loop or arc, with nonzero gradient on its interior. The trace \(g\) of the other phase on \(S\) is determined by continuation through a visible nodal domain. These are the [two-cell compactness and trace](../two-and-three-nodal-domains-at-the-exceptional-direction.md) and the [planar interface description](117-nodal-quotient.md).

There is a constant \(\ell>0\), independent of all inner geometries, such that accumulation of **any** nonempty smooth strictly buried matches at \((k_0,d_*)\) requires
\[
        \mathcal H^1\{x\in S:g(x)=0\}\ \ge\ \ell .                    \tag{1}
\]
The trace in this formula is defined up to arclength-null sets. If \(g\) is continuous on the open interface, the zero set must contain a nontrivial subarc. In particular a trace nonzero almost everywhere, or a continuous trace with no zero interval, excludes every strictly buried rival throughout a neighborhood of the exceptional pair. A real-analytic trace on all of \(S\) qualifies since it has both signs. In any of these exclusion cases there is one \(\epsilon_W>0\) such that **every** prescribed direction excludes every strictly buried rival for \(0<k^2\le\mu+\epsilon_W\). Indeed at most one direction at \(k_0\) can be exceptional, the other directions already have open exclusion neighborhoods, and the direction circle is compact. The strict spectral count covers \(k^2\le\mu\). The shapes can depend on frequency and direction and their numbers of components can tend to infinity. [Earlier directional exclusion](115-angular-threshold.md)

## A geometric witness for every exact match

Use the [standing-wave wall continuation](25-native-continuation.md), which supplies the following band. In characteristic coordinates \(z=x_1+i x_2,\ w=x_1-i x_2\), take the normalization of the complex nodal curve of \(f\) through a small real outer-wall arc transverse to \(d_*\). It contains a real arc escaping to spatial infinity, asymptotic to a line perpendicular to \(d_*\). This uses the one standing plane plus decaying Herglotz representation of \(f\). Choose a smooth embedded rectangle \(P(a,s)\), \(-1\le a\le1,\ 0\le s\le1\), in its regular surface. The two ends \(s=0,1\) are subarcs of the real wall and of the escaping real end outside a ball containing \(\bar W\). The coordinate maps
\[
          X_1(P)=z(P),\qquad X_2(P)=\overline{w(P)}
\]
are physical plane points. Their coordinate derivatives do not vanish on a neighborhood of the rectangle: one chooses the connecting path to avoid the discrete critical set and then thickens it. On finitely many charts covering the rectangle, its \(a\) coordinate is a Lipschitz function of \(X_1\), and likewise for \(X_2\).

If \(K\Subset W\) matches the outer column, **every path** in this band from the wall end to the escaping end must meet
\[
                 A_K=X_1^{-1}(K)\ \cup\ X_2^{-1}(K).                  \tag{2}
\]
For if both coordinate tracks avoided \(K\), enclose \(K\) by smooth contours close enough that they also miss both tracks. The incident plane plus the outgoing Green layer on these contours represents the buried solution at the seed and continues along this path. The complexified squared distance to a source \(y\) factors as \((z-y)(w-\bar y)\), so along the compact path the Green kernels can be continued without a zero in their argument. The continued field is zero on the complex curve by its Dirichlet value on the real wall arc. Far along the real end each continued kernel is a fixed linear combination of incoming and outgoing cylindrical waves, with constant determination on each contour component. Its value and source-normal derivative decay like \(r^{-1/2}\), uniformly on these fixed contours. They cannot cancel a single traveling plane of modulus one. Details of the complex curve and its layer continuations are in the [band proof](25-native-continuation.md). The band is selected using \(W,f\) at \(k_0\); the decaying layer versus unit incident amplitude argument works at **every positive matching frequency**, including a varying \(k_j\) different from \(k_0\). Positive clearance along each hypothetical avoiding path is sufficient individually. All real seeds lie on the exterior-accessible outer wall of the strictly buried comparison.

For each \(a\) take the first hit on its line \(s\mapsto P(a,s)\), recording the physical point of \(K\) from the first or second coordinate; in a tie use the first. This is a Borel assignment since the hit set is compact and the minimum of its nonempty compact fibers is lower semicontinuous. Push forward the uniform probability \(da/2\) by this assignment. Its image measure \(\nu_K\) is supported on \(K\) and satisfies
\[
                 \nu_K(B_r(x))\le C r\qquad(r>0).                     \tag{3}
\]
Indeed on each inverse chart all labels assigned to points of the same physical ball lie in an interval of length at most \(2Lr\), where \(L\) bounds the Lipschitz constant of the label. Sum over both finite chart covers. This produces a common \(C\) without any boundary-regularity scale for the buried obstacles.

## Passing the two zero traces to the limiting measure

Suppose \(K_j\) give exact matches with \((k_j,d_j)\to(k_0,d_*)\) from above. The two real phases, zero-filled in \(K_j\) and matching the host phases outside \(W\), have a subsequence weakly converging locally in \(H^1\) to \(f,b\). The companion \(b\) is free on each nodal cell and has trace \(g\) on \(S\). On a fixed larger disk, after cutoff they converge strongly in \(H^{3/4}(\mathbb R^2)\) by compactness and interpolation. Take a weak measure limit \(\nu\) of the \(\nu_{K_j}\). It is a probability on \(\bar W\) satisfying (3).

For clarity, (3) gives the uniform trace inequality
\[
                     \|h\|_{L^2(\nu_{K_j})}\le C'\|h\|_{H^{3/4}(\mathbb R^2)}
\]
and the same for \(\nu\). In the dual estimate the kernel of \((1-\Delta)^{-3/4}\) is \(O(1+|x|^{-1/2})\): integrate the planar heat kernel against \(s^{-1/4}e^{-s}\,ds/\Gamma(3/4)\). Its integral against any of the measures is bounded uniformly in the center by (3) and a dyadic sum. Schur's test therefore bounds the squared \(H^{-3/4}\) norm of \(h\,d\nu_{K_j}\) by a constant times \(\|h\|_{L^2(\nu_{K_j})}^2\). This proves the trace inequality. Approximate either limiting phase by smooth functions in \(H^{3/4}\), pass to the limit on the smooth functions by weak convergence of measures, and use the uniform inequality and strong convergence of the phases. Both have zero \(L^2(\nu)\) trace, because the original physical phases vanished on \(K_j\).

Since \(f\) is continuous, \(\nu\) is supported on its zeros. The fixed free wall strips near regular points of \(\partial W\) exclude those points from the limiting measure. The remaining wall points are critical zeros of the entire \(f\) and are finite, with zero mass by (3). Thus \(\nu(S)=1\). Inequality (3) gives \(\nu(E)\le C_1\mathcal H^1(E)\) by ball covers, with \(C_1\) fixed by the band. On each regular subarc, the \(\nu\) trace of \(b\) agrees with its ordinary Sobolev trace: use smooth approximation in \(H^1\) and the classical trace inequality on that smooth subarc, together with \(\nu\le C_1\mathcal H^1\). This gives \(\nu(\{g=0\})=1\) and proves (1) with \(\ell=1/C_1\). In particular a set consisting of two sign-transition points could respect the earlier two-arc sign bound but has too little length to support these matches.

## A continuous trace must vanish on an interval

The compact separator (2) contains a continuum \(C_j\) meeting both side edges \(a=-1,1\) of the rectangle. This is the planar crossing lemma: on increasingly fine square grids take the cells meeting the compact separator. If no touching chain of these cells connects the two side edges, a path through the unmarked cells joins the two ends (follow the boundary of the end-reachable cells). A chain on every sufficiently fine grid has a connected Hausdorff limit in the separator meeting both sides. Pass to Hausdorff limits \(C_j\to C\) and \(K_j\to K_\infty\) in their compact reporting sets. The continuum \(C\) still joins the two edges even when \(K_j\) itself has unbounded component count.

On a neighborhood of the rectangle use the nonnegative functions
\[
    h_j(p)=\min_{i=1,2}\bigl(|U_j(X_i(p))|+\operatorname{dist}(X_i(p),K_j)\bigr),
\]
where \(U_j\) is the rotated, zero-filled native total. The functions vanish on \(C_j\). They are locally bounded in \(H^1\) and converge strongly in \(L^2\) to the analogous \(h\) made from \(f+ib,K_\infty\): both coordinate maps are smooth local diffeomorphisms, distances converge uniformly, and modulus and minimum are Lipschitz. Apply planar Dirichlet stability in a slightly larger parameter rectangle to the **one connected** compact set \(C_j\), with a cutoff equal to one on the original rectangle. The weak \(H^1\) limit \(h\) vanishes quasi-everywhere on \(C\). This step places no component bound on the physical solid. [Planar Mosco stability](https://doi.org/10.3934/cpaa.2015.14.1987)

If \(g\) is continuous along \(S\), \(b\) has a continuous representative from both sides up to every regular interior subarc. Locally a bounded Helmholtz solution with continuous Dirichlet trace on a smooth arc takes that trace continuously, by the local Dirichlet boundary estimate (or subtract its Poisson lift and a continuous volume potential). Put
\[
       T=\overline{\{x\in S:g(x)=0\}}\ \cup\
                   \{x\in\partial W:\nabla f(x)=0\}.
\]
Then \(C\subset X_1^{-1}(T)\cup X_2^{-1}(T)\). In detail \(K_\infty\subset\bar W\) misses every regular outer wall point by the same fixed free strips. A track point off \(K_\infty\) gives a locally positive distance term. If it is in \(K_\infty\setminus T\), then either \(f\ne0\) or it lies on an interior regular arc with \(g\ne0\), where the corresponding pressure modulus is bounded below locally. If both tracks missed \(T\), the limit \(h\) would have a positive lower bound on that neighborhood. Every relative neighborhood of any point of the spanning continuum contains a subset of positive planar capacity (its radial distance image contains an interval). This contradicts quasi-everywhere vanishing there.

If \(g\) had no zero interval, \(T\) would be a compact totally disconnected subset of a simple closed curve or arc with at most finitely many extra points. The preimages of \(T\) under the two local diffeomorphisms are relatively closed and totally disconnected. Their finite union cannot contain a nontrivial continuum. For an elementary verification, intersect such a putative compact continuum with the two closed sets. They give compact zero-dimensional subsets. Any point outside the first belongs to the second, where a small clopen neighborhood can be chosen disjoint from the first; it is then clopen also in the continuum. If the continuum lies wholly in the first it is already a point. The spanning \(C\) contradicts this. This proves the interval test.

The sign and moment conditions previously allowed a smooth trace that changed sign through two isolated zeros. The tests here exclude that possibility even for arbitrarily fragmented inner material. They still allow measured traces with genuine zero arcs, and at Sobolev regularity they allow more complicated positive-length zero sets. A passing trace does not establish an exact rival. The result concerns accumulation at this resonance; the remaining frequencies and transverse-wall pairs are outside its conclusion.
