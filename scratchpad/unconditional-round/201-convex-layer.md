# Third Dirichlet eigenvalue of an outer layer around a planar convex body

For any compact convex planar body \(D\) with interior and any \(h>0\), write \(D_h=\{x:\operatorname{dist}(x,D)<h\}\). The open layer satisfies
\[
             h^2\lambda_3(D_h\setminus D)\ge j_{0,1}^2+8/5 > (2.717)^2.
\]
Accordingly a matching sound-soft rival \(K\) protruding from convex \(D\) must have \(k\sup_{x\in K}\operatorname{dist}(x,D)>2.717\). The rival can be nonconvex and disconnected. Two distinct matching convex bodies have Hausdorff distance greater than \(2.717/k\) at every size. If neither contains the other the bound applies in both directions. The earlier first-eigenvalue argument gave \(j_{0,1}/k=2.4048\ldots/k\). The third eigenvalue can be used because one complex physical chamber provides two real modes and its strictly lower ground state. [Earlier one-sided bound](../../Schiffer_Ansh/scratchpad/range.md) · [Chamber comparison](201-last-component.md) · [Rational verification of constants](201-convex-layer.py)

To see the scattering implication, the convex closure of the layer's outer body contains both candidates if \(K\subset\overline{D_h}\). Its outside belongs to the unbounded joint exterior. A nonzero point of the native field just inside a protruding part of \(K\) belongs to a bounded chamber behind the joint exterior, disjoint from \(D\). Thus its three modes have zero extensions inside \(D_h\setminus D\). In particular a chamber abutting its outer boundary still belongs to the open layer, by openness of the chamber. For a convex native body of scaled enclosing radius \(2.33\) a proper contained rival is already impossible, so the directional clearance is required of every distinct rival. More generally, if a convex core \(S\subset D\) is known and \(D,K\subset\overline{S_h}\), the same argument with the layer about \(S\) excludes a protruding rival when \(kh\le2.717\).

## Parallel coordinates on an outer polygon layer

First take a convex polygon and scale \(h=1\). The outside annulus divides into rectangles normal to its edges and unit circular sectors centered at its vertices. Let \(s\) denote arclength on the outer parallel curve and \(t\in(0,1)\) distance from the polygon, along a normal. Write \(E\) for the edge portions of the \(s\)-circle and \(C\) for the circular portions. The sum of the exterior turning angles gives \(|C|=2\pi\). In these coordinates the area factor is \(w=1\) over \(E\) and \(w=t\) over \(C\), and
\[
 M=\int w|u|^2\,dt\,ds,\qquad
 Q=\int\left(w|u_t|^2+w^{-1}|u_s|^2\right)dt\,ds.
\]
One can begin with smooth functions compactly supported in the annulus. Their normal-coordinate expressions agree along the interfaces for \(t>0\). All the inequalities and the constraints below extend by density to the Dirichlet form domain.

Write \(j=j_{0,1}\). Let \(\phi(t)\) be the positive multiple of \(J_0(jt)\) normalized in \(L^2((0,1),t\,dt)\). The first two purely radial disk energies are \(j^2\) and \(j_{0,2}^2\). Define
\[
 f(s)=\int_0^1t\phi(t)u(s,t)\,dt,\quad
 X=\int_E\!\int_0^1 |u|^2dt\,ds,\quad
 Y=\int_C\!\int_0^1t|u-f\phi|^2dt\,ds.
\]
Then \(M=X+Y+\int_C|f|^2ds\). On each edge fiber the normal coordinate has both ends Dirichlet. On each sector fiber the outer endpoint is Dirichlet, with the usual regular radial form domain allowed at zero. The one-dimensional variational inequalities give
\[
 Q-j^2M\ge \alpha X+\beta Y+T,\quad
 \alpha=\pi^2-j^2,\quad \beta=j_{0,2}^2-j^2,\quad
 T=\int w^{-1}|u_s|^2dt\,ds.
\]
For the angular derivative and edge mass, Cauchy–Schwarz gives
\[
 X\ge e^{-1}\int_E|f|^2ds,\qquad
 T\ge e^{-1}\int_E|f'|^2ds+c^{-1}\int_C|f'|^2ds,
\]
where the rational upper bounds \(e=17/40\) and \(c=11/50\) dominate \(\int_0^1 t^2\phi^2dt\) and \(\int_0^1t^3\phi^2dt\), respectively. This also gives \(f\in H^1\) on the outer circle, so the point constraints in the next step are continuous on the form domain.

## Two angular constraints

Choose two points partitioning the outer circle into two intervals each containing total sector length \(\pi\). Impose vanishing of \(f\) at these two points, at cost at most two dimensions. Set \(\gamma=8/5\); both \(\alpha\) and \(\beta\) exceed \(\gamma\). To prove \(Q\ge(j^2+\gamma)M\) on this constrained space it suffices to bound \(T+(\alpha-\gamma)X-\gamma\int_C|f|^2ds\) below by zero.

On each of the two intervals introduce \(dz=e\,ds\) on edges and \(dz=c\,ds\) on sectors, and extend \(g(z)=f(s)\) by zero to the line. The angular kinetic term is bounded below by \(\int |g'|^2 dz\). The mass term outside the transformed sectors has coefficient at least \(A=(\alpha-\gamma)/e^2\), and the mass on the sectors has coefficient \(-B=-\gamma/c\). The transformed sectors on the interval have total length \(L=\pi c\). Symmetric decreasing rearrangement of \(|g|\) decreases its derivative energy, preserves its squared norm and puts at least as much squared norm in \([-L/2,L/2]\) as the original function had on the sectors. Hence it suffices to prove nonnegativity for potential \(-B\) on the centered interval and \(A\) outside. [Rearrangement of derivative energy](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AF260C057408D4FC3E944E142C1C5607/S0008414X00021118a.pdf/a-general-integral-inequality-for-the-derivative-of-an-equimeasurable-rearrangement.pdf)

The required elementary inequalities are
\[
 z_0=\sqrt B L/2=\frac\pi2\sqrt{\gamma c}<\frac\pi2,
 \qquad \sqrt B\tan z_0<\sqrt A.
\]
They make \(v=\cos(\sqrt B z)\) inside the interval, continued as \(\cos z_0\exp[-\sqrt A(|z|-L/2)]\) outside, a positive supersolution. The outward derivative jumps make \(-v''+Vv\) a nonnegative measure on the two interfaces, with zero residual elsewhere. The ground-state identity \(\int(|g'|^2+V|g|^2)=\int v^2|(g/v)'|^2+\int(|g|^2/v)(-v''+Vv)\) proves the inequality by density. Summing both intervals proves the constrained Rayleigh bound, and min–max gives the asserted third-eigenvalue bound for every polygon.

For general convex \(D\), take an inscribed polygon \(P\) with Hausdorff error less than \(\epsilon\). Then \(D_h\setminus D\subset P_{h+\epsilon}\setminus P\). Domain monotonicity, scaling and \(\epsilon\downarrow0\) complete the proof. No smoothness or curvature bound enters the spectral estimate.

The [standard-library verifier](201-convex-layer.py) brackets \(j\) between \(2.4048255\) and \(2.4048256\). Odd and even truncations of the \(J_0\) series give the signs. The first two terms of the \(J_1\) series give \(J_1(x)\ge(x/2)(1-x^2/8)>0\) before \(\sqrt8\), so the bracket is at the first root and \(j_{0,2}^2>8\). The script integrates the square of a truncated polynomial exactly, bounding its remainder and the movement between the two root endpoints uniformly, to verify \(e,c\). Alternating sine and cosine bounds prove the strict interface inequality. All roundings use rational arithmetic.

```sh
python3 -IB scratchpad/unconditional-round/201-convex-layer.py
```

## A list bound for a layer of any fixed scaled width below π

Suppose every candidate contains one common convex core \(S\) and is contained in \(\overline{S_h}\). The core can have arbitrarily large diameter. Write \(L\) for the number of candidates in this class giving the prescribed far field; the candidate walls can be disconnected and nonconvex. The following bounds do not depend on the core's perimeter.

| Upper bound for \(kh\) | Upper bound for \(L\) |
|---:|---:|
| 2.717 | 1 |
| 2.99 | 2 |
| 3.00 | 4 |
| 3.10 | 8 |

For any fixed \(kh<\pi\) a finite bound follows in the same way. In the angular proof impose \(q\) point constraints, dividing the outer circle into intervals containing total sector length \(2\pi/q\) apiece. For \(\gamma=(kh)^2-j^2>0\) use
\[
 z_q=\pi\sqrt{\gamma c}/q<\pi/2,\qquad
 \sqrt{\gamma/c}\tan z_q<\sqrt{\alpha-\gamma}/e.
\]
Here \(\beta>\alpha\) since \(j_{0,2}>\pi\). For example \(J_1(x)>0\) through \(\pi\) follows from its alternating cubic lower polynomial in \(x^2/4\), as checked by the script. A sufficiently large \(q\) satisfies both displayed strict inequalities. They persist after slightly increasing \(\gamma\), so the count through \(k^2\) in \(S_h\setminus S\) is at most \(q\). Positive \(\gamma\) can also be used when \(kh\le j\). The [rational verifier](201-convex-layer.py) gives \(q=2,5,6,11\) at the four tabulated endpoints.

Run the comparison tree on any finite sublist in the indicated class. The charged chambers for growing collective exteriors lie in their successive differences. These differences miss \(S\) and lie in \(S_h\) because the outside of the convex outer body is common unbounded fluid. In a fixed-exterior step, the charged chamber is taken from the fluid of a member of the class inside a locked component, hence it also avoids \(S\) and lies within \(S_h\). The terminal gluing preserves this common core: the nonowners used to replace locked components each contain the part of \(S\) in the corresponding component. The disjoint witnesses on a path thus supply three modes apiece in the same layer. The tree depth is at most \(\lfloor q/3\rfloor\), giving \(L\le2^{\lfloor q/3\rfloor}\). [Growing and fixed collective exteriors](../../finite_list_short.tex)

## Sharp upper endpoint for the perimeter-independent spectral count

Already at \(kh=\pi\), convex cores can have arbitrarily many Dirichlet layer eigenvalues **strictly below** \(k^2\). This tests the spectral estimate used to count candidates and does not construct any matching solids.

Set \(h=1\) and take a regular \(N\)-gon, whose side length will be chosen large. On the unit circular sector at one vertex take \(u_0(s,t)=\sin(\pi t)\). Its sector energy minus \(\pi^2\) times its mass is zero since \(\int_0^1t\cos(2\pi t)dt=0\). Perturb this trial there by \(\epsilon\chi(s)g(t)\), with \(g(t)=\sin(2\pi t)\) and \(\chi\) smooth, nonnegative, supported strictly inside the sector's outer arclength interval and of positive integral. The coefficient of \(2\epsilon\int\chi\) in the threshold quadratic form is
\[
 \int_0^1t(u_0'g'-\pi^2u_0g)dt
 =-\int_0^1\pi\cos(\pi t)\sin(2\pi t)dt=-4/3.
\]
The remaining sector cost is finite and quadratic in \(\epsilon\), including the angular derivative term because \(g(t)=O(t)\) at the vertex. Fix \(\epsilon>0\) small enough to make the sector defect negative. Across its two seams continue \(u_0\) over the adjoining edge rectangles, multiplying by a linear longitudinal cutoff decreasing from one to zero in length \(L\). On each rectangle the radial part is exactly at threshold and the cutoff costs \(1/(2L)\). For each fixed \(N\), make \(L\) large enough to retain a negative total defect, and choose polygon sides longer than \(2L\). The \(N\) pasted trials are then disjoint, with Rayleigh quotient below \(\pi^2\) throughout their span. Min–max proves the assertion. It also holds for smooth convex cores: approximate the trials in their Dirichlet spaces by smooth functions supported strictly in the disjoint trial regions, preserving the strict quotients. Approximating the polygon by smooth convex bodies in Hausdorff distance keeps all these compact supports inside the corresponding open unit layers.
