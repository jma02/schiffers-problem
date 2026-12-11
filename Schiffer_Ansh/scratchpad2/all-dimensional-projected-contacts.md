# Filled projection and nonanalytic contacts for arbitrary admissible solids

Take any bounded nonempty one-sided $C^2$ sound-soft obstacle $K$ with connected exterior, any $n\ge2$, any prescribed incident plane and $k>0$. Let $\Sigma=\partial K$. Use the [pointwise confinement theorem](all-dimensional-complex-confinement.md), which includes arbitrary relative branch shifts on several source components.

**Theorem.** Suppose $X_j$ are points on common complex hypersurface germs of the physical total and its reflected conjugate, continued together in the complement of the source quadrics, and
\[
                     |\lambda_j|\to\infty,\qquad X_j/\lambda_j\to h\ne0.
\]
Then $h^2=0$, $X_j^2/\lambda_j$ is bounded, and every cluster point $c$ of this ratio satisfies
\[
                      c\in \widehat{2h\cdot\Sigma}\setminus (2h\cdot K^\circ).
\]
The hat denotes the filled planar compact set, adjoining all bounded complementary components. No restriction on $d\cdot h$, the component count or a common path is required.

In the plane this implies that if one physical characteristic tends to infinity along joint hypersurface germs, every limit of the other is on the corresponding **nonanalytic locus** of the wall. In particular every planar analytic solid, including a finite disjoint union, has bounded common hypersurface germs on the physical continuation domain.

## 1. Free offsets form an open and closed cluster set

The size and nullity assertions have already been proved. Normalize first by $\xi=d\cdot X$ when $d\cdot h\ne0$, so the normalized limiting vector satisfies $d\cdot h=1$. Use $q=X^2/\xi$, $b=(q,\beta)$, $X=\xi F(q/\xi,\beta)$ as in §4 of the pointwise theorem. Near a free companion $b_*=(c,\beta_*)$ with $c\notin2h\cdot\Sigma$, a full product
\[
                        |\xi|>T_0,\qquad b\in B
\]
satisfies $|S_y|=|(X-y)^2|\asymp|\xi|$ uniformly on the sources. If an access reaches it, the whole product is in the physical continuation component. There is one common log turn along the exterior $\xi$ variable, but different initial accesses can give arbitrarily different relative shifts.

For odd dimensions or connected source walls the open and closed property was proved in [§3 of the connected even theorem](uniform-even-complex-confinement.md). We give the uniformization of the argument for the remaining case. Work in even dimension. On one chosen determination of the log of $\xi$, changes from a reference access add integral multiples of the entire Bessel jump pairs $(P_i,Q_i)$, one per source component. Write $P=\sum P_i$, $Q=\sum Q_i$. Both are nontrivial, since the regular Bessel kernel is a nonzero multiple of the average of plane waves over the unit sphere and its integrated density is the measured nonzero far amplitude, up to constants, reversal or conjugation. This follows also by expanding the plane-wave average and matching the regular radial solution. The vanishing of such a Herglotz wave would give zero density by injectivity of the Fourier transform of a finite measure. The physical column cannot vanish by Rellich and the nonzero incident trace.

Fix a relative pattern $m=(m_i)$ that occurs on the product and let $U_m,U_m^*$ be the corresponding total fields. All its common-turn translates have their joint hypersurfaces in the single-valued divisor
\[
       G_m=U_m Q-U_m^*P
           =G_0+\sum_i m_i(P_i Q-Q_i P).
\]
It is nonzero by the imaginary-ray argument in [§3 of the general infinity theorem](complex-infinity-all-dimensions.md), since each fixed pattern retains the same sublinear exponential order for the scattered terms in this product. Locally the projection of the union of the common hypersurfaces for this pattern and all its common turns is a closed analytic union of factors of $G_m$. Denote the reduced projection by $Z_m$. We need not assume the union over different relative patterns is analytic.

Suppose an escaping sequence has companions tending to $b_*$. Choose its patterns $m(j)$. The divisors above belong to a fixed finite-dimensional vector space of holomorphic functions. Divide the defining functions by their coefficient norms in a basis and pass to locally uniform convergence to a nonzero $G_\infty$. It is convenient to change coordinates by using the old companion $b+a/\xi$ in terms of a new companion $b$, for a fixed small vector $a$. This preserves limiting companions. Choose $a$ so that $G_\infty(\xi,b_*+a/\xi)$ is not identically zero, possible since otherwise varying $a,\xi$ gives an open zero set. After the change restrict to a smaller product as necessary. Choose $T>T_0$ such that the limiting function has no zeros on $|\xi|=T$ over $b_*$. Shrink $B$ so that the limiting function and every sufficiently late normalized defining function are nonzero on this circle over the closed ball. We henceforth omit early terms. In particular every vertical restriction here is nontrivial.

### Controlling the number of roots

For each selected pattern the projection of $Z_m$ in $|\xi|>T$ has a constant regular degree $N_m$, possibly infinite. To recall the argument, take countably many finite Weierstrass charts and remove their local reduced discriminants in the base. Regular values are dense and can be joined by piecewise linear paths missing these countably many complex analytic pieces. A path may also end at any one prescribed exceptional value while avoiding them before arrival. In real dimension $2(n-1)$ each discarded piece has codimension at least two. The cone from an endpoint over any such piece, excluding the endpoint itself, has measure zero, so a generic intermediate vertex suffices.

A regular inverse branch lifts each such path. The continued determination remains joint by identity along the branch. A bounded subsequence as a stop is approached gives a finite limit by isolating a cluster root with a circle missing the limiting fiber and using the absence of a lower exit at $|\xi|=T$. If instead $|\xi|\to\infty$, the path is forbidden by the finite free limit theorem, since the shear disappears in the limit. Thus lifting both ways gives constant regular degree. If the degree is finite, projection is proper over the ball. Indeed all lifts of a regular path approaching any chosen base point have finite endpoints. Their local Weierstrass neighborhoods consume the whole degree, counting multiplicity. Additional roots near that base point outside these neighborhoods would supply extra roots over nearby regular values, which is impossible.

If the selected degrees are unbounded, pass to a subsequence tending to infinity, allowing infinite degree. At each target regular for all the selected patterns, arbitrarily large radii must occur. For a fixed target the compact vertical root counts of the normalized functions are uniformly bounded by convergence to the nontrivial limiting vertical restriction and the argument principle on slightly enlarged compact annuli. The targets regular for every selected pattern are dense. By diagonal selection every point of the ball is therefore a limiting companion for escape.

Otherwise let the degrees be bounded by $N$. Use on the ball the nonnegative harmonic functions
\[
                    H_j(b)=\sum_{\xi\ {\rm over}\ b}\log(|\xi|/T)
\]
on $Z_{m(j)}$, with multiplicities. Indeed each is locally the logarithm of the modulus of a nonvanishing fiber product divided by the appropriate power of $T$, by properness and Weierstrass preparation. At the companions of the escaping points these functions tend to infinity. By Harnack the same holds at every fixed point of the ball. Since the number of terms is bounded, this again forces escape at each companion.

This proves openness. Closedness relative to the free companions is immediate by diagonal selection. Moving $c$ in the unbounded component of $\mathbb C\setminus 2h\cdot\Sigma$ at fixed direction would therefore preserve the cluster property to arbitrarily large finite values, contradicting the uniform bound. This proves the filled projection assertion for $d\cdot h\ne0$.

## 2. Perpendicular incidences and the physical side

If $d\cdot h=0$, normalize instead by $\xi=e\cdot X$ with $e\cdot h\ne0$ and use the chart $q=X^2/\xi,\ \eta=d\cdot X/\xi,\ \beta'$ of the pointwise theorem. Suppose after normalization $c$ is outside the filled projection. Choose a polynomial $P_0$ with $|P_0(c)|>1>\max_\Sigma |P_0(2h\cdot y)|$. For fixed large $|\xi|$ and fixed remaining companions close to the limit use the domain
\[
          |P_0(q)|>1,\qquad |q|<M,\qquad |\eta|<\epsilon.
\]
Take $M$ sufficiently large and the angular chart sufficiently small. There are no joint hypersurface points on $|q|=M$ by the uniform bound. On $|\eta|=\epsilon$ with $|P_0(q)|\ge1$ there are none for sufficiently large $|\xi|$ by the preceding result and compactness, preserving the strict separation from the projected source at nearby directions. Throughout the closed product with $|P_0|\ge1$, $|S_y|\asymp|\xi|$ uniformly.

On the lifted slice the joint hypersurface part has dimension at least one through each proposed point. Record one actual logarithm $L_i=\log S_{y_i}$ for a chosen source point on each component. It is enough to use this discrete cover, since continuing in the source along its component determines all other source logarithms from those choices. Distinct access paths yielding the same choices give the same kernels. For a fixed $\xi$ use the pluriharmonic function
\[
                    \log|P_0(q)|+\delta\sum_i(\Re(L_i^2)-C)
\]
where $C$ dominates every $(\Re L_i)^2$ on this closed product. It is nonpositive on $|P_0(q)|=1$ and tends uniformly to minus infinity as any imaginary log becomes unbounded, with $\delta>0$ fixed. If a proposed joint point existed, choose $\delta$ small enough to make its value positive. A positive maximum would be attained on the lifted analytic slice since compact base sets with bounded logarithms have compact inverse images after these bounds are imposed. The maximum principle forces constancy on a positive-dimensional component, which would then be compact. This is impossible since $q,\eta$ are holomorphic coordinates with discrete fibers. This proves the filled projection in the remaining case.

On the physical continuation component the moving real sphere of [§5 of the general theorem](complex-infinity-all-dimensions.md) avoids every interior material point. Thus a limiting value in $2h\cdot K^\circ$ is impossible by transverse inversion on a real two-disk. The result is invariant under the complex rescaling back to the given $\lambda_j$.

A further elementary restriction applies to holes in the projection. If a real loop $\gamma$ in $K$ has nonzero winding under $2h\cdot\gamma$ around $c$, no such physical cluster exists. Indeed $y\mapsto (X-y)^2$ has zero winding on every material loop at the real exterior start and never vanishes there during continuation. Divide by $\lambda_j$ and take a uniform limit on the loop.

## 3. Nonanalytic contacts and planar boundedness

Both the pointwise bound and the upper inclusion in the filled projection apply also to a Green representation using single and double layers on one compact smooth source surface, possibly disconnected. Use the same distance determinations for all kernels on each component. In the ordinary angular chart a source derivative brings in $(X-y)/\sqrt{S_y}$, bounded there and holomorphic in $1/R,h,\theta$ for the finite-parameter transfer of [§3 of the pointwise proof](all-dimensional-complex-confinement.md). The leading amplitudes are the combined far amplitudes, so the Rellich independence proof uses the combined term on each component. In the imbalanced chart and in the separated free product, derivatives cost at most polynomial factors in the large coordinates. The logarithmic coefficients remain entire after differentiation and the common jump still has the measured amplitude by the Green formula. Thus the estimates, parameter normalization and jump argument used above all persist.

In the plane put $z=X_1+iX_2$, $w=X_1-iX_2$. If $|z|\to\infty$ then $w$ is bounded by the size estimate since $X^2=zw$. With $\lambda=z$ the limiting direction is $(1/2,1/(2i))$. Therefore the possible limiting $w$ lie in the conjugate of $K$ minus its interior, since the filled projection of the source is precisely the conjugate solid by connectedness of the exterior. If the corresponding boundary point has an analytic neighborhood, deform just that wall patch inward as in [the analytic contact proof](analytic-contacts-at-infinity.md). The new filled solid still has connected exterior, and misses that point. The representation on its boundary continues on every original access since the new wall lies in $K$. This contradicts the filled projection inclusion for the new representation. The same argument interchanges $z,w$. Hence for a planar solid with analytic walls the union of all such physical complex hypersurface germs is bounded, even when the solid is disconnected.

In any dimension the same inward deformation proves boundedness for analytic obstacles for which the complement of every planar projection of the open interior is connected. Indeed after a small uniform erosion to $K'\Subset K^\circ$, the connected unbounded set $\mathbb C\setminus (2h\cdot K^\circ)$ misses $2h\cdot K'$ and thus its polynomial hull. This includes analytic star-shaped obstacles.

These constraints concern the possible unbounded portion of the joint hypersurface. They do not forbid a competing wall whose complexification remains bounded in the physical continuation domain, or give a general reason for that complexification to escape.
