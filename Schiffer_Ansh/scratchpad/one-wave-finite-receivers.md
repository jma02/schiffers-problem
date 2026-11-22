# Uniform finite receivers for one measured plane wave on analytic parameter families

Let \(P\) be a compact subset of a real analytic parameter manifold of dimension \(p\). Fix the frequency and incident direction. Suppose the complex far field \(F(t,\omega)\) is jointly real analytic on a neighborhood of \(P\times S^{n-1}\), \(n\ge2\). The family can include finitely many charts and discrete wall types, by treating each ordered chart pair. The parameters need not be unique descriptions of the physical obstacles.

## Experiment 1. Sampling all differences by the same receivers

Put \(m=2p+1\). There is an open dense set of ordered \(m\)-tuples of receiver directions such that, for each such tuple \(\Omega=(\omega_1,\ldots,\omega_m)\), some \(c,C>0\) give, for every \(t,t'\in P\),
\[
 c\|F(t,\cdot)-F(t',\cdot)\|_{L^2}
 \le \max_{1\le j\le m}|F(t,\omega_j)-F(t',\omega_j)|
 \le C\|F(t,\cdot)-F(t',\cdot)\|_{L^2}.
\]
In particular each receiver can be placed in any prescribed nonempty open patch. Every parameter pair gives exactly the same decision on equality of the full column and equality of the sampled complex far-field coefficients. Finite sampling uses just the original incident plane wave.

Write \(x=(t,t')\), \(f(x,\omega)=F(t,\omega)-F(t',\omega)\), and \(g(x)=\int|f(x,\omega)|^2d\omega\). Joint analyticity and compactness of the receiver sphere make \(g\) real analytic by locally uniform complexification in the parameters. Thicken the compact parameter set to finitely many closed coordinate boxes with interiors covering it. On a parameter component with \(g\equiv0\) the comparison is automatic. For the remaining components take a proper embedded resolution of the analytic function \(g\) near the compact pair boxes. Locally in the resolved space,
\[
   g\circ\pi(y)=u(y)y^{2\beta},\qquad u>0 .
\]
Nonnegativity in a full open neighborhood forces all exponents to be even, as is seen by crossing each of the coordinate planes away from the others. Use finitely many compact subboxes of the resolution charts to cover the inverse image of the parameter boxes. [Real analytic resolution](https://arxiv.org/abs/alg-geom/9508005)

In such a chart \(f(\pi(y),\omega)=y^\beta h(y,\omega)\) jointly real analytically. To see this, fix all coordinates apart from \(y_i\), away from the other coordinate planes, and expand the far field as a convergent Taylor series in \(y_i\). The first nonidentically zero coefficient on the receiver sphere has strictly positive squared integral. The order of \(g\circ\pi\) in \(y_i\) is therefore twice that Taylor order. Hence each coefficient of order below \(\beta_i\) vanishes, even on the other planes by continuity. Analytic divisibility in the coordinate variables gives divisibility by their product. The extended analytic function satisfies \(\int |h(y,\omega)|^2d\omega=u(y)>0\) *at every point of the chart*, by continuity from the complement of the coordinate planes. Compactness bounds the pointwise maximum of \(h\) and places a positive lower bound on its \(L^2\) norm on the finitely many closed subboxes.

For each \(y\), its zero angles have dimension at most \(n-2\), since at least one real phase of \(h(y,\cdot)\) is a nonzero real analytic function on the connected sphere. In each compact chart consider the joint set of \(y\) and tuples of \(m\) angles on which all the values vanish. This compact subanalytic set has dimension at most \(2p+m(n-2)\) by the dimension bound on its fibers. Its projection is compact subanalytic of dimension at most the same. For \(m>2p\) it has empty interior in the space of tuples; take the complement of the finite union of these projections. At any tuple in the complement the maximum sampled modulus of \(h\) has a strictly positive minimum over all compact subboxes. Multiplying back by the monomial gives both inequalities, uniformly even for pairs arbitrarily close to exact collisions. [Subanalytic strata and projections](https://www.numdam.org/item/PMIHES_1988__67__5_0/)

**What worked.** Resolving the squared column norm gives a compact family of nonzero normalized patterns that includes limits along colliding parameter pairs. This controls the relative size of small signals and applies even if multiple shapes share their full column. The construction is deterministic. An ordered tuple with rational stereographic coordinates exists in every product of receiver patches.

**What remains.** The constants depend on the model and receiver locations. The dimension argument gives neither a uniform constant across model families nor a finite receiver count for the unrestricted infinite-dimensional class of shapes.

## Experiment 2. Physical applicability and a uniform measurement protocol

One sufficient setting is an analytic family in the parameters of smooth enough boundary diffeomorphisms, with connected exterior and the same wall condition on every transported boundary component. Pull back the outgoing variational problem to a fixed enclosing ball with the exterior Dirichlet-to-Neumann map. The uniformly invertible local coordinate change acts analytically on the coefficients and incident data. The inverse of the resulting bounded isomorphism is analytic locally by its Neumann series. The far field is recovered by a compact-boundary Green formula, whose receiver kernel is analytic. These statements concern analyticity in the finite shape parameters; the reference surface can be only \(C^2\). One can combine finitely many such families with different numbers of components or fixed assignments of wall labels.

If a common physical experimental parameter \(s\) ranges in a compact subset of a \(q\)-dimensional analytic parameter manifold, apply the proof to \(F(s,t,\omega)-F(s,t',\omega)\) in \(q+2p\) variables. It gives \(q+2p+1\) fixed receivers with one norm comparison simultaneously for every such \(s\). For instance \(s\) can range over a compact positive frequency interval and a closed range of incident directions. Each comparison still uses one prescribed wave.

**What worked.** The sampling estimate preserves any previously proved lower stability bound for the full far field on the model, including a Hölder estimate. **Limit.** Equal full columns remain a possible ambiguity whenever the given family admits them.


## Experiment 3. Fixed references, real readings and unrestricted surfaces

Against one specified reference shape, the family of differences depends on only \(p\) parameters. The same proof gives \(p+1\) receivers for the norm comparison, even when the reference lies outside the model. For two model families of dimensions \(p_1,p_2\) the count is \(p_1+p_2+1\).

One can retain a real quadrature per receiver by choosing a phase independently at each receiver. In the incidence-set argument replace \(h(y,\omega)\) by \(\mathrm{Re}(e^{i\theta}h(y,\omega))\) on \(S^{n-1}\times S^1\). This function is nonzero somewhere for each \(y\). Its zero set therefore still has codimension at least one. The same dimension count and compactness supply a uniform lower bound in any prescribed open patches of angle-phase space.

For unrestricted smooth wall variations there is a complementary obstruction. At any smooth obstacle, pick \(2M+1\) disjoint local velocities on one wall patch with independent linearized far fields. The independent local boundary sources and Rellich's lemma verify this step for a soft or hard patch. On the resulting finite-dimensional chart the full far field is locally injective by its derivative. Borsuk-Ulam applied to the \(2M\) real readings of \(M\) complex receivers on a small parameter sphere provides two distinct nearby shapes with exactly equal sampled readings and different full columns. The proof also constructs a physical finite-parameter family on which \(2p\) *real* quadratures fail throughout an open set of instrument choices. [Independent proof and sharpness checks](finite-receivers-audit.md)

**What worked.** The number of receivers measures the number of independently varying geometric parameters across the comparison. **Limit.** Sampling results on an analytic model do not assert uniqueness against unrestricted rivals.
