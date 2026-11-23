# One incident wave and planar ovals parametrized by Laurent polynomials

Fix either the sound-soft or sound-hard condition, any \(k>0\), and any one incident plane wave. Identify the plane with \(\mathbb C\). Consider Jordan obstacles whose exterior is parametrized conformally by
\[
z=f(t)=at+a_0+\sum_{j=1}^{p}b_jt^{-j},\qquad a b_p\ne0,\quad p\ge1,\qquad |t|>1.
\]
Assume the map is one-to-one and regular up to the unit circle. Arbitrary finite critical multiplicities and repeated critical values are allowed by the extension following Experiment 2. The degree, coefficients, location and axes may all be unknown.

**Result.** If two such obstacles have identical data, their maps satisfy \(f_1(t)=f_2(c t)\) for a complex constant \(c\ne0\). Thus the two physical boundaries are circles of possibly different radii in the parameter plane of a *single* map, projected into the physical plane. For any measured pattern only finitely many such radii can occur. If the two obstacles have the same area, then they coincide. There is full one-wave uniqueness on all translated, rotated and rescaled copies of the explicit nonconic ovals in Experiment 4 when their relative distortion is specified.

The \(p=1\) case is the usual parametrization of ellipses. The earlier [ellipse experiment](phase-ellipses.md) determines even the remaining radius in that case. The proof below uses finite Fourier coupling in place of separation of variables.

## Experiment 1. Can the exterior field be continued across every finite branch point?

Put \(t=e^{s+i\theta}\). The physical total field, pulled back to \(s\ge0\), satisfies
\[
U_{ss}+U_{\theta\theta}+V(s,\theta)U=0,\qquad
V=k^2|t f'(t)|^2.
\]
At \(s=0\) either \(U=0\) or \(U_s=0\). On every real compact \(s\)-interval \(V=\sum_{|m|\le M}v_m(s)e^{im\theta}\) with bounded coefficients and \(M=p+1\). Its coefficients are entire functions of \(s\). Zeros of \(f'\) cause zeros of the potential while the principal part retains ellipticity.

We prove the physical boundary Cauchy data decrease faster in Fourier degree than \(e^{-b|n|}\) for every \(b>0\). Fix \(L>0\). Reflect \(U\) oddly for soft data and evenly for hard data across \(s=0\) on \([-L,L]\), reflecting \(V\) evenly. These give a weak solution and a bounded potential with the same degree bound in \(\theta\). They agree with the physical field and potential on the positive side. With \(u_n(s)\) the Fourier coefficients of the reflected field, the scalar equation on the interval is
\[
(-\partial_s^2+n^2)u_n=\sum_{|m|\le M}v_m(s)u_{n-m}.
\]
The reflected field is bounded on this compact cylinder. All its coefficients, including the two endpoint traces, are uniformly bounded.

For \(|n|\ge1\) the one-dimensional Dirichlet Green kernel on \([-L,L]\) is dominated by \(e^{-|n||s-s'|}/(2|n|)\), by the maximum principle or the explicit hyperbolic-sine formula. The homogeneous solution interpolating the two endpoint traces is bounded by \(C_L e^{-|n|(L-|s|)}\). For \(0<\alpha<1\) and an integer \(K>0\) set \(w(s)=\alpha(L-|s|)\) and
\[
H_K=\sup_{n,s}e^{w(s)\min(|n|,K)}|u_n(s)|.
\]
This is initially finite, with a bound possibly depending on \(K\). In the convolution the exponent transfers from \((n,s)\) to \((n-m,s')\) at a cost at most \(\alpha|n||s-s'|+\alpha L M\). Green representation therefore bounds the weighted \(n\)-th coefficient by \(C_L+C_{L,\alpha}H_K/n^2\), independently of \(K\). Choose \(n_0\) so the second factor is at most \(1/2\) for \(|n|>n_0\). The finitely many lower modes are bounded independently of \(K\) by the original uniform bound times \(e^{\alpha L n_0}\). Taking the supremum proves that \(H_K\) is uniformly bounded. Let \(K\) increase to infinity.

On a small interval about zero the same bound on \(u_n\) yields exponential bounds on \(u_n''\) from the mode equation, with the polynomial factor \(1+n^2\). Difference quotients or the elementary one-dimensional interpolation estimate then bound \(|u_n'(0)|\) with the same polynomial loss. Taking \(L\) arbitrarily large gives the claimed bounds on both Cauchy traces. All estimates are for a fixed finite strip before \(L\) is increased.

Use the *original*, unreflected \(V\) to solve the Cauchy system toward negative \(s\). Here are details that ensure global continuation on every compact real interval. In the variable \(\tau=-s\), fix \(0\le\tau\le T\) and \(b>0\). Use the norm
\[
\sum_n e^{(b+T-\tau)|n|}\big(|u_n|+|u'_n|/(1+|n|)\big).
\]
The free propagator for \(u_n''=n^2u_n\) is bounded by \(C_T e^{|n|(\tau-\sigma)}\) on each normalized pair from time \(\sigma\) to \(\tau\), including degree zero. This exponential is covered by the decreasing weight. The forcing in the first-order system has vanishing first component and second component \(-\sum_m v_m(-\sigma)u_{n-m}/(1+|n|)\) in normalized coordinates. Its operator norm is bounded by \(e^{M(b+T)}\sum_m\sup|v_m|\). Duhamel iteration thus converges, with the \(j\)-th iterated kernel bounded by a constant to the \(j\)-th power times \(T^j/j!\). Uniqueness on overlapping strips gives the same continuation. The arbitrary positive Fourier width yields every angular derivative. Radial derivatives follow from the ODE and its differentiated forms. Analytic elliptic regularity gives real analyticity on the entire cylinder with the original \(V\). The positive and negative solutions match in both Cauchy traces, so are also a weak solution across \(s=0\) of the original analytic equation.

**What worked.** Homogeneity of the *total* boundary condition permits reflection even when the conformal metric itself lacks reflection symmetry. The outer collar can have any width in log radius. High Fourier degrees from its two distant ends are exponentially damped, and the bounded shifts in Fourier index cost a constant on any finite collar.

**Where it stops.** A general analytic exterior conformal map has infinitely many negative Laurent coefficients. Its metric need not have Fourier coefficients summable with the exponential weights of arbitrary size used above.

## Experiment 2. Read the branched covering from one exterior germ

Let \(P\) be the finite critical values of \(f\). The map \(f:\mathbb C^*\to\mathbb C\), restricted away from \(P\) and its preimages, is an unbranched connected covering of degree \(q=p+1\). It is the restriction of a rational map of the sphere. By Experiment 1 the exterior germ of the field continues along every path avoiding \(P\), by lifting it to the parameter plane and projecting the analytic solution through local inverse charts. All sheets over an ordinary base point are accessible by lifts of loops because the covering space is connected.

A small loop enclosing just one critical value exchanges precisely two sheets when conjugated to the base point along an access path. These based loops generate the fundamental group of the punctured finite plane. Their transpositions act transitively and hence generate \(S_q\): draw an edge for each transposition, observe that the graph is connected by transitivity, and use paths to generate all transpositions. This argument includes \(q=2\). At the base point declare two sheets equivalent when they yield identical field germs. Continuation along loops preserves equivalence. Since \(S_q\) is transitive on ordered pairs of distinct sheets, one equivalence between different sheets would make *all* sheets equivalent.

If that happened, the field would descend to a single-valued solution on \(\mathbb C\setminus P\). It is bounded near every finite critical value since all finitely many preimages there are ordinary finite points of \(\mathbb C^*\) and the pulled-back solution is smooth. The singularities of the descended Helmholtz solution are removable. For example, in a punctured disk about such a point, each angular Fourier mode satisfies the Bessel ODE and boundedness eliminates the singular Bessel solution, including the logarithmic degree-zero mode. The regular solutions sum to a smooth field at the point by the usual disk expansion, or by the removable-point theorem. The scattered field would now be an entire outgoing solution and would vanish. A single plane wave does not satisfy the Dirichlet trace, and cannot have zero normal derivative at a support maximum in direction \(d\). This contradiction proves that every sheet gives a distinct germ.

Suppose \(f_1,f_2\) give the same far field and put \(P_*=P_1\cup P_2\). Rellich's lemma identifies their physical germs far away. Over \(\mathbb C\setminus P_*\) all their germs are matched by continuation along the same paths. Removing the finitely many extra fibers leaves each covering connected, so every sheet occurs. The distinct-germ property shows that this matching defines an isomorphism of coverings. In local holomorphic inverse charts the isomorphism is \(t\mapsto f_2^{-1}(f_1(t))\), hence holomorphic even though the matched *fields* are only real analytic. The degrees match. Also the sets \(P_1,P_2\) match since an element acting as a transposition on one cover cannot act as the identity on the other.

The isomorphism extends over all omitted points, including the two poles over infinity. In detail, a small punctured disk about an omitted parameter point maps under \(f_1\) into a small punctured target neighborhood. The inverse image of that neighborhood under \(f_2\) is contained in a disjoint union of small neighborhoods of its preimages, using compactness of the rational sphere. The isomorphism must map the connected punctured disk into just one of these. Using a local coordinate there, the resulting bounded holomorphic function extends. Its inverse extends by the same reasoning. The extended map is a biholomorphism of the sphere, hence Möbius. It fixes infinity because the matched exterior inverse branches \(t_1,t_2\) both go to infinity along the same physical ray to infinity. It fixes zero because zero is the only other pole. Thus it takes the form \(t\mapsto c t\), and \(f_1(t)=f_2(ct)\).

**What worked.** It is possible to distinguish *all* finite sheets even though any particular local loop may fix the physical sheet. The full permutation action on the available analytic continuations supplies the obstruction.

**Extension to every finite Laurent chart.** A loop around infinity fixes the native inverse sheet and cycles all \(p\) inverse sheets at the other pole. The monodromy action is transitive, hence doubly transitive. The distinct-germ, removability and covering arguments above now apply with arbitrary local critical permutations, including several ramifications over one value. In the covering comparison it suffices that a small loop around a branch value acts nontrivially. In the gauge \(\zeta=at\), the data determine \(a_0\) and every \(A_j=a^j b_j\). The remaining parameter is the radius \(\lvert a\rvert\), equal to logarithmic capacity. Prescribing capacity or material area determines it. This result also compares the two possible homogeneous wall labels. [Proof and explicit examples of repeated critical data](finite-laurent-monodromy-audit.md)

## Experiment 3. Restrict the remaining radii

Use one compatible map \(f\) as the coordinate system for every candidate in the class. Write \(R\) for the candidate's boundary radius in that plane. Its physical exterior corresponds to \(|t|>R\), and its exterior field equals the continued \(U\) there by uniqueness of continuation from infinity. Consequently
\[
U(\log R,\theta)=0\quad\hbox{for soft data},\qquad
U_s(\log R,\theta)=0\quad\hbox{for hard data},
\]
for every angle.

All these radii have a positive lower bound since each exterior map is regular and univalent for \(|t|\ge R\), whereas \(f'\) has a nonzero critical point. Indeed \(t^{p+1} f'(t)\) has nonzero constant term \(-p b_p\) and degree \(p+1\). There is also an upper bound. As \(R\to\infty\), the physical levels leave every fixed ball since \(f(t)=at+O(1)\). For soft data the total physical field has modulus near one there. For hard data a support maximum of a level in direction \(d\) has outward normal \(d\), and uniform decay of the outgoing gradient there is incompatible with the required normal derivative of the incident plane wave. In these tests the fixed physical solution is defined throughout all sufficiently large levels.

If infinitely many distinct radii occurred in the resulting compact interval of positive radii, analytic dependence on \(s\) for each fixed \(\theta\) would force the relevant trace to vanish identically for all \(s,\theta\). For hard data, \(U\) would be independent of \(s\). This contradicts the oscillating incident wave plus decaying scattered field along a parameter ray with \(\Re(\bar d a e^{i\theta})\ne0\); for soft data the total field itself would vanish. There are therefore only finitely many radii.

Two admissible radii \(R_1<R_2\) have strictly nested images and strictly different enclosed areas, since the open separating annulus maps injectively and its image has positive area. Throughout the class, equality of area together with one complex far field thus implies equality of the obstacles at any frequency. The area need only be equal for the pair; reconstruction of its value is not required for this implication.

**What worked.** The branch-point continuation remains regular in log coordinates even at the lower endpoint of the admissible exterior radii. This rules out accumulation of candidate radii at that endpoint.

**Where it stops.** Distinct radii could both satisfy the same type of trace condition at isolated levels. In the general finite Laurent family the angular coefficient in \(V\) depends on \(s\), so the separated shell cutoff available for ellipses does not apply.

## Experiment 4. A nonconic family fully distinguished by a single wave

Take \(f(t)=a_0+a t+b t^{-p}\), \(p\ge2\), with a prescribed ratio \(\delta_p=|b/a|\) satisfying \(0<\delta_p<1/p\). The degree \(p\) can vary and need not be known in advance (choose a known ratio for each degree). The coefficients may have arbitrary phases and \(|a|\), \(a_0\) are unrestricted. For \(|t|,|u|\ge1\), the difference factorization of \(t^{-p}-u^{-p}\) gives \(|t^{-p}-u^{-p}|\le p|t-u|\). Thus \(f\) is injective on the closed exterior, regular there by \(p|b|<|a|\), and conformally parametrizes a Jordan exterior. The critical parameters satisfy \(t^{p+1}=p b/a\). They are simple, and their images \(a_0+(1+1/p)at\) are distinct. They form the vertices of a regular polygon of order \(p+1\).

If two such curves have identical data, Experiment 2 forces the same \(p\) and \(f_1(t)=f_2(ct)\). Comparing coefficients gives \(|b_1/a_1|=|b_2/a_2||c|^{-(p+1)}\). The prescribed positive ratio yields \(|c|=1\), so the physical levels and obstacles coincide. These noncircular ovals have rotational symmetry of order \(p+1\) and are not ellipses: an ellipse with a rotation of order greater than two would be a circle, whose normalized conformal exterior parametrizations have no pole of order \(p\) at the origin.

**What worked.** The critical-value count recovers the unknown degree, and a dimensionless distortion fixes the last radius. This includes arbitrary sizes, translations and rotations with unbounded \(k|a|\).

**Where it stops.** Without fixing the ratio, the regular polygon fixes the product \(a^p b\) and the center, while the unit-circle image can still vary with the remaining radius. Experiment 3 bounds the ambiguity to a finite set for the actual measured field.

## Experiment 5. Check sheet permutations on two nonconic examples

The deterministic [inverse-root test](critical-loops.py) used \(f(t)=t+(4p)^{-1}t^{-p}\) for \(p=2,3\). It moved the roots of \(t^{p+1}-zt^p+(4p)^{-1}=0\) along a path from one common base point to a small loop about each critical value and back. At each step it selected the permutation minimizing total squared root displacement. Doubling the discretization from 90 to 180 samples per path segment gave the same final permutations. Every loop exchanged precisely two roots. The generated groups had orders 6 and 24 respectively. For the finer paths the largest step displacement divided by the preceding minimum sheet separation was 0.1592 and 0.1449.

**What worked.** Independent tracking reproduced the full permutation groups predicted by the local branch and covering calculation. **Where it stops.** Tracking inverse coordinates only checks the maps. The distinctness of the physical field germs on the sheets needs the removability and radiation argument in Experiment 2.
