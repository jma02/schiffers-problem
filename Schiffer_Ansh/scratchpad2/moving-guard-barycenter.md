# Angular detectors for obstacles of unknown position

Fix \(k>0\), incident direction \(d\), dimension \(n\ge2\), and a nonzero physical soft far column \(f\). Use the spherical probability measure and the dimensional optical normalization \(\Re(cy(d))=\|y\|_2^2\). Let \(H\) be a closed bounded convex body with \(\lambda_2(H^\circ)>k^2\). Rivals have connected exterior and sit in any rigid pose \(gH\). Given \(\eta>0\), a bad pair of rival and pose has \(\max_{x\in C_f}\operatorname{dist}(x,gH)\ge\eta\).

## The exact carrier and the two types of limits

A compact convex carrier \(C\) supports a single-valued real Helmholtz continuation of the outgoing far germ on \(\mathbb R^n\setminus C\), agreeing with the outgoing germ near infinity. \(C_f\) is the intersection over these carriers and is itself a carrier. Indeed the exterior of the union of any two convex compacta is path connected. For a point outside both choose one strict separating normal from each compactum; some nonzero direction has nonnegative dot product with both normals, including the antiparallel case by a perpendicular direction. The resulting ray escapes both to the common outer region. The individual continuations agree on their overlaps and glue. Their intersection is nonempty for nonzero \(f\), by uniqueness for an entire outgoing Helmholtz field.

The [all-dimensional fixed-guard proof, §4](../scratchpad/one-wave-second-guard-threshold.md) and the [nonround guard audit](nonround-second-guard-audit.md) give a common reporting-sphere \(H^{1/2}\) trace bound in the body frame and precompactness of the recentered far patterns in uniform angular norm. Compactly varying incoming directions and rigid rotations preserve these estimates. For a nonsmooth convex body use smooth convex outer enlargements decreasing to it, with \(\lambda_2>k^2\) by spectral outer continuity. A lower-dimensional convex set may be treated by its thin smooth outer enlargements, whose first Dirichlet eigenvalues tend to infinity. Include the complete phase of a translation \(t\) as \(e^{ik(d-\omega)\cdot t}\).

* For bounded bad poses select a convergent pose \(g_j\to g_*\). Uniform trace bounds on each successively smaller smooth enlargement of \(g_*H\) give diagonal local field convergence on \(\mathbb R^n\setminus g_*H\). Each compact exterior subset is eventually in the free exterior. All limits agree with the limiting far outgoing solution by propagation from a common sphere. If the limiting column were \(f\), the carrier definition would give \(C_f\subset g_*H\), contradicting the closed excess condition.
* For escaping translations the columns tend weakly to zero. For each \(L^2\) angular test, the products of recentered columns with its conjugate form a precompact set in \(L^1\). Fourier integrals of an \(L^1\) density on a sphere vanish at Euclidean infinity, uniformly on this set by a finite net. The individual assertion follows by smooth approximation and the decaying spherical stationary-phase bound. This is uniform over arbitrary directions of escape.

Let \(Y\) be the weak \(L^2\) closure of the bad columns, adjoining zero. It is compact metrizable in a fixed ball of \(L^2\), and \(f\notin Y\). Every element is continuous, satisfies the optical identity, and has the same uniform supremum bound. For a bounded-pose limit these facts follow from uniform far convergence; the additional element zero also has them. In particular \(\delta=\min_{y\in Y}\|y-f\|_2>0\) by weak lower semicontinuity. For an arbitrary aperture \(E\) of positive measure the matched filter \(\Re\int_E\bar f y\) excludes far translations. On the remaining bounded poses the optical identity and approximation by aperture functionals on a fixed reporting sphere give one further real signed detector. The test therefore handles every enclosing pose of a matching rival.

## One signed detector on an aperture of full support

Let \(S=\operatorname{supp}({\bf1}_E\,d\omega)\), so continuity of a pattern extends an almost-everywhere equality on \(E\) to all of \(S\). If \(S\) is the whole sphere then just **one** real signed weight in \(L^2(E)\) suffices, including for unbounded translations. More generally this holds if \(d\in S\) and \(\|f\|_{L^2(S^c)}<\delta/2\).

If \(f|_E\) belonged to the norm-closed convex hull of the restrictions of \(Y\), take a sequence of convex combinations and consider their empirical probability measures on \(Y\) with its weak topology. Compact metrizability gives a limiting probability \(\nu\). Each continuous linear angular test passes to the limit, giving a barycenter equal to \(f\) on \(E\). The pointwise evaluation \(y\mapsto y(\omega)\) on \(Y\) is Borel: for each individual continuous \(y\) it is the limit of its averages over shrinking caps. Thus \(b(\omega)=\int_Y y(\omega)\,d\nu\) is defined. The uniform supremum bound and dominated convergence make \(b\) continuous on the sphere. Fubini identifies \(b\) with the \(L^2\) barycenter; joint measurability follows, for example, by using continuous cap averages first. Consequently \(b=f\) throughout \(S\).

In particular \(b(d)=f(d)\). Averaging the optical identity, *after* constructing this genuine probability on continuous limiting columns, gives
\[
 \int_Y\|y\|_2^2\,d\nu=\Re(c b(d))=\|f\|_2^2.
\]
Jensen's inequality gives \(\|b\|_{L^2(S^c)}\le\|f\|_{L^2(S^c)}\). It follows that
\[
 \delta^2\le\int_Y\|y-f\|_2^2\,d\nu
 =2\Re\langle f,f-b\rangle_{S^c}\le 4\|f\|_{L^2(S^c)}^2 .
\]
This contradicts the stated hypothesis, including the case \(S^c=\varnothing\). Real Hilbert separation yields a single angular weight with a strict uniform margin from \(f|_E\). The proof does not assume continuity of forward point evaluation under a weakly escaping sequence of columns. Such continuity fails even for translates of one ball.

## What can be fixed before choosing the reference

For every positive-measure \(E\), choose a countable dense real list in complex \(L^2(E)\) once. For each \(f,H,\eta\), a finite prefix has a positive detection tolerance for all bad poses. Otherwise select a sequence becoming arbitrarily close on longer prefixes. The common norm bound and density give a weak cluster point in \(Y\) agreeing with \(f\) on \(E\). A bounded-pose limit is real analytic in angle, so this equality forces the full column \(f\). An escaping limit is zero, whereas \(f\) is nonzero on a positive-measure subset of \(E\). Both alternatives are impossible.

Raw point receivers exhibit a genuine obstruction. Take any true small soft ball enclosed by \(H\), and prescribe any finite collection of receivers \(\omega_i\). Translating the ball by \(Tv\), for a fixed nonzero \(v\), multiplies its sampled columns by \(\exp(ikT(d-\omega_i)\cdot v)\). There are arbitrarily large \(T\) at which all these factors approach one simultaneously. For instance, take any convergent subsequence of the vectors of phases at integral times and subtract pairs of times whose separation tends to infinity. The sampled far fields then converge to the true readings while the enclosing guard escapes. This rules out every positive tolerance for finitely many raw point samples on this example.

**What worked.** Optical conservation makes the reference an extreme point even after mixing bounded-pose limits and escaped mass, provided the aperture determines the continuous barycenter at forward and almost all of its energy. **Limit.** A barycenter over unbounded poses need only be continuous. Positive angular measure suffices to identify one analytic far pattern but does not by itself analytically continue this barycenter, so the one-weight conclusion above does not follow on an arbitrary small aperture.
