# Uniform confinement of complex rival hypersurfaces in odd dimensions

Let $n\ge3$ be odd. Fix any admissible $C^2$ sound-soft obstacle $K$, frequency $k>0$ and traveling plane wave of direction $d$. Write $\Sigma=\partial K$. Use the jointly continued total field and reflected conjugate of the [complex infinity theorem](complex-infinity-all-dimensions.md). Take all points $X$ on their common **complex hypersurface** germs in the source-free domain, allowing every continuation from the physical exterior. Norms are Hermitian and $X^2$ is the bilinear square.

**Theorem.** There is a constant $C$ for these data such that
\[
                             |X^2|\le C(1+\|X\|).
\]
More precisely, take any sequence of these points with $X_j/\lambda_j\to h\ne0$, $|\lambda_j|\to\infty$. Then $h^2=0$ and **every** cluster point of $X_j^2/\lambda_j$ belongs to
\[
                 \widehat{2h\cdot\Sigma}\ \setminus\ (2h\cdot K^\circ).       \tag{1}
\]
Here the hat fills the bounded complementary components of a compact planar set, equivalently its one-variable polynomial hull. There is no assumption on $d\cdot h$, a common curve, a path to infinity, convergence of the second ratio or the topology of the solid.

**Corollary.** If $K$ has analytic boundary and is star-shaped about an interior point, the union of the indicated hypersurface germs in the physical continuation component is bounded in $\mathbb C^n$. In particular this holds for analytic convex obstacles, at all frequencies and incidences. This is a bound on common complex hypersurfaces. It does not exclude a bounded complexification of a second real wall.

## 1. No sequence with unbounded second ratio

At a nonisotropic limiting direction, choose the square root $r$ of $X^2$ at each point so that $X/r$ converges after selection and $|\arg r|\le\pi/2$. In odd dimension all distance determinations differ from the direct roots at large $|r|$ by one sign per connected source component. There are finitely many patterns. For a fixed pattern the proof of §1 of the [general theorem](complex-infinity-all-dimensions.md) excludes a **sequence** of joint hypersurface germs. The product transition and simple radial graph arguments use the separate germs only. No winding step is needed. Thus the limit direction of any escaping convergent projective sequence is null.

First suppose $d\cdot h\ne0$. If $|X_j^2/\lambda_j|\to\infty$, use the coordinates
\[
                \xi=d\cdot X,\qquad s=\xi/\sqrt{X^2},\qquad v=\xi/X^2
\]
and companion $\beta$ from [the odd-dimensional null-end proof](odd-null-infinity.md). We have $|s_j|\to\infty$, $v_j\to0$ and $\beta_j$ converging to an interior chart point. Pass to a fixed sign pattern. Work on the full product $|s|>s_0$, $0<|v|<v_0$ and the small companion ball using that pattern, whether or not its every point is reached by the original access. Write $Z$ for the reduced common hypersurface part there. The two inputs we need from §§3–4 of that proof are:

* There is no accumulation at $v=0$ on compact $(s,\beta)$ patches.
* In $.45R<|s|<1.1R$, $\beta$ in a smaller ball and $|v|<\delta/4$, the values of $\log|\xi|$ on $Z$ are covered by intervals of total length at most $C/\log(1/\delta)+O_\delta(R^{-2})$. This is equation (7) there, with fixed nested annuli chosen to contain the indicated range. Its volume argument counts all points.

Fix $\delta$ small and then $R_0$ large enough that this length is less than $1/10$ for every $R\ge R_0$. Take a point with $|s|=R$ and $|v|<\delta/32$. The connected component of $Z$ in the indicated range containing this point has oscillation of $\log|\xi|$ at most $1/10$, since its image is connected. Thus throughout it
\[
                |v|\le 1.1^2 e^{1/10}|v_{\rm start}|<\delta/4 .
\]
The projection to the entire open base annulus times the companion ball is proper. Indeed $v$ stays strictly off the outer cutoff and cannot approach zero over compact bases. Its fibers are finite by compactness and holomorphy in one variable. It is onto by properness and equality of source and target dimensions, or local preparation and connectedness of the base. Here a connected component of the pure analytic set is a closed union of locally finitely many irreducible components.

Consequently there is a point with $s$ halved, the same companion, and $|v_{\rm next}|\le e^{1/10}|v_{\rm start}|/4$. Iterate until $R_0\le|s|\le 2R_0$. An initial sequence as above would give $v\to0$ on this compact annulus with the companions in a fixed compact set. This contradicts the first input.

### Directions perpendicular to the incidence

Let now $d\cdot h=0$. Pick a real unit vector $e$ with $e\cdot h\ne0$. Use the same $s,v$ coordinates with $\xi=e\cdot X$ and $Y=X/\xi$. Near $h/(e\cdot h)$ take
\[
                    Y^2=s^{-2},\qquad \eta=d\cdot Y,\qquad \beta'
\]
as coordinates on $e\cdot Y=1$. The differentials are independent because the null vector orthogonal to $d$ cannot lie in the complex span of $d,e$ with $e\cdot Y=1$. Fix a small disk $|\eta|<\epsilon$ and a relatively compact companion patch around the limit. On $|\eta|=\epsilon$ there are no joint hypersurface points for all sufficiently large $|s|$ and sufficiently small $|v|$. Otherwise take a convergent angular subsequence with $|s|\to\infty$, $v\to0$ and use the preceding nonperpendicular result. The argument applies to each of the finitely many sign patterns.

At a hypothetical point of the sequence freeze $s,\beta'$ and consider the analytic intersection with the remaining $(v,\eta)$ bidisk, $v\ne0$. It has dimension at least one. In this product the direct source roots are available just as before and all determinations are finite sign choices. Projection of the intersection to the punctured $v$-disk is proper by the exclusion at $|\eta|=\epsilon$, with finite fibers since a compact analytic subset of an open disk is finite. Hence it covers the disk. Taking $v\to0$ at this fixed $s$ produces a sequence with limiting direction of square $s^{-2}\ne0$ after selection. This contradicts the nonisotropic exclusion.

We have ruled out an unbounded ratio along any converging sequence of normalized directions, by taking a subsequence along which the modulus tends to infinity. Compactness on the Hermitian unit sphere proves the uniform bound.

## 2. The filled projection of the physical source

First ignore the exclusion of $2h\cdot K^\circ$ and prove containment in the polynomial hull. For this part all estimates hold for any local square-root determinations, including every sign pattern with offsets constant on source components. On a small ball of source-free points, continuous square roots in the source exist whenever one such determination is available. They propagate along any path in the source-free product by lifting the logarithmic increments continuously in the source. The property is locally constant, by using source distance ratios near one. Thus in the charts below the union of the common hypersurface parts on the available determinations is closed analytic, being locally a finite union. The bounds of §1 hold for this larger union, since its estimates near large nonisotropic directions and near $v=0$ applied to every sign pattern on the full product.

Normalize first by $\xi=d\cdot X$ when $d\cdot h\ne0$, so $d\cdot h=1$ after rescaling. Set $q=X^2/\xi$, $Y=X/\xi$, and use $\beta$ completing $Y^2=q/\xi$ on the hyperplane $d\cdot Y=1$. If a limiting $q_0$ lies outside the hull, take a polynomial $P$ with
\[
                   |P(q_0)|>1,\qquad
                   \sup_{y\in\Sigma}|P(2h\cdot y)|<1.
\]
Choose a fixed $M$ so large that no joint hypersurface points occur for $|q|=M$ in this near-direction chart at large $|\xi|$, by §1 and boundedness of $Y$. For $\beta$ sufficiently close to its limiting value and $|\xi|$ sufficiently large, the region $|q|\le M$, $|P(q)|\ge1$ satisfies
\[
                 |(X-y)^2|=|\xi(q-2Y\cdot y)+y^2|\asymp|\xi|
\]
uniformly on $\Sigma$. In particular there is no source boundary in this product. The incident bound on all determinations is $|\Im\xi|\le C\sqrt{|\xi|}$. Thus on either relevant sector take $\xi=\pm t^2$, $\Re t>0$, obtaining $|\Im t|\le B$ for all joint points at large radius.

Fix the companion $\beta$ of any proposed point and intersect the hypersurface union with the two coordinates $(t,q)$. There is a positive-dimensional analytic germ at that point. Work on $T_0<\Re t<T_1$, $|\Im t|<B+1$, $|q|<M$, $|P(q)|>1$, with $T_0$ fixed large. On the intersection $\log |P(q)|$ is bounded above by
\[
        C_0\cos(a\Im t)\left(e^{-a(\Re t-T_0)}+e^{-a(T_1-\Re t)}\right),
                 \qquad a(B+1)<\pi/3,\quad a>0 .
\]
Indeed this is harmonic in $t$ and dominates on both vertical sides for large fixed $C_0$. On $|P(q)|=1$ the left side vanishes. There are no other boundaries on the analytic set by the choices of $M$ and $B$. Use the maximum principle on its positive-dimensional components, none of which can be compact in this open product. Both sides are pluriharmonic there. Send $T_1$ to infinity. This contradicts $q\to q_0$ with $\Re t\to\infty$.

For $d\cdot h=0$ normalize by $\xi=e\cdot X$ as in §1 and use $q,\eta,\beta'$. Choose the separating polynomial as above for the limiting direction with $e\cdot h=1$. Take $|\eta|\le\epsilon$ and the companion range small enough that the strict upper bound on the projected source persists with a uniform margin, including at the limiting null directions in this chart. For $|\eta|=\epsilon$ the preceding result and compactness exclude $|P(q)|\ge1$ at all sufficiently large $|\xi|$ and $|q|\le M$. At fixed $\xi,\beta'$ the analytic intersection in $(q,\eta)$ again has dimension at least one. On $|q|<M$, $|P(q)|>1$, $|\eta|<\epsilon$ it can have boundary only at $|P|=1$. The maximum principle for $\log|P(q)|$ excludes such a point. Rescaling back to the original $\lambda_j$ gives the claimed hull since planar polynomial hulls commute with nonzero complex dilations.

Finally, on the physical continuation component every $(X-y)^2$ is nonzero for $y\in K$. This is the moving real sphere argument of [§5 of the general proof](complex-infinity-all-dimensions.md). A limiting value in $2h\cdot K^\circ$ gives an interior zero by the same transverse inversion as there, applied to the sequence. This proves (1).

## 3. Boundedness after inward continuation

The upper bound and the polynomial hull inclusion in §§1–2 also hold for a representation by both single and double layers on a smaller smooth source wall. Here the two contributions are considered together on each wall with the same distance determination. We detail the estimates needed for this use.

* At nonisotropic infinity differentiating in the source preserves the radial powers and the two signs, since the derivatives of a direct distance are uniformly bounded. It gives the corresponding differentiated angular far amplitude. A vanishing leading amplitude still deletes the whole radial sign by Rellich for the combined potential.
* In the null chart of the odd-dimensional proof the source derivative of $r_y$ is $O(|s|)$, holomorphic through $v=0$, from $r_y=(s/v)(1-2vY\cdot y+v^2y^2/s^2)^{1/2}$. Differentiation preserves the vanishing order in $v$ and the $\exp(C|s|)$ bound on coefficients. Hence the resultant and the volume estimates apply unchanged.
* In the separated region of §2 differentiation costs only polynomial factors in $|\xi|$, which are absorbed in the incident bound.

Suppose $K$ is analytic and star-shaped about $x_0\in K^\circ$. Take a homothetic copy $K'=x_0+\rho(K-x_0)$ with $\rho<1$ sufficiently close to one. Then $K'\Subset K^\circ$. Indeed a noninterior point on a radial segment strictly before its endpoint would force an interval of boundary along that ray, since scaling any later interior ball toward the center gives an interior ball there. A compact analytic hypersurface cannot contain a line segment, by continuing the line in its analytic defining charts. The thin region between the two walls lies in the continuation collar of the physical solution by analytic Dirichlet regularity.

Use Green's representation on $\partial K'$ for the exterior scattered field, with both layers. All original accesses avoid every source quadric there since $K'\subset K$. Therefore any escaping sequence satisfies the upper inclusion in (1) with $\Sigma'=\partial K'$ in place of $\Sigma$, while still avoiding $2h\cdot K^\circ$ in the limit. But $2h\cdot K'$ is a compact star-shaped planar set and therefore equals its polynomial hull. Hence
\[
                 \widehat{2h\cdot\Sigma'}\subseteq 2h\cdot K'
                                      \subseteq 2h\cdot K^\circ .
\]
This is impossible. Every unbounded sequence would have a subsequence with normalized direction converging on the Hermitian unit sphere. This proves the corollary.

The compact-source estimates use finitely many square-root signs. The even-dimensional turn analysis for a continuing path does not by itself give this pointwise result. Even in odd dimensions a bounded joint hypersurface may reach the boundary of the continuation domain at finite complex points. The proof does not forbid that alternative.

## 4. Additional consequences

The boundedness corollary extends to an analytic $K$ for which the complement of every orthogonal two-dimensional projection of $K^\circ$ is connected in the projection plane. Indeed erode the whole wall by a sufficiently small inward displacement to get $K'\Subset K^\circ$ with the same layer representation argument. The set $\mathbb C\setminus (2h\cdot K^\circ)$ is connected and unbounded since the two parts of $h$ form a scaled orthogonal pair. It is disjoint from $2h\cdot K'$ and therefore also from its polynomial hull. The contradiction in §3 applies. For instance the condition holds for the union of two disjoint analytic convex bodies. In a projection their open convex images either intersect, in which case the union is star-shaped, or are separated by a line. In the latter case each point outside the union can escape to infinity in its closed half-plane while avoiding the one open convex image there. To see this choose a supporting separation through the point from that image and follow a ray in the intersection of the two closed half-planes through the point, parallel to the separating line if needed.

There is also a rate for the convex hull estimate in §2 on compact angular charts with $d\cdot h\ne0$. Normalize by $\xi=d\cdot X$, put $h=F(0,\beta)$ and $q=X^2/\xi$. Uniformly in $|\alpha|=1$,
\[
             \Re(\alpha q)\le\max_{y\in\Sigma}\Re(2\alpha h\cdot y)
                                  +C/|\xi|.
\]
Indeed for fixed $\beta,\alpha$ let $u$ be the left side minus the maximum. The uniform bound on $q$ gives $Y=h+O(1/|\xi|)$. Wherever $u>C_1/|\xi|$ with $C_1$ sufficiently large, $\Re(\alpha (X-y)^2/\xi)\ge1/|\xi|$ for all sources. Thus $1\le|(X-y)^2|\le C|\xi|$, enough for the same strip bound with uniform constants. On the resulting slice compare $u$ to the two exponential barriers of §2 plus $2C_1\Re(t^{-2})$. This last term dominates $C_1/|\xi|$ at the new curved boundary since $\Re(t^{-2})\ge 1/(2|t|^2)$ far down the strip. The other boundaries are as before. Sending $T_1\to\infty$ gives the estimate since the remaining exponential decays faster than $|t|^{-2}$. The argument is uniform over compact subcharts.
