# A rival missing the true component leaves an inward gap of many wavelengths

There is a quantitative separation at every illuminated arc. Let \(D\) be a fixed planar real-analytic Jordan body of strictly positive curvature, \(d\) a fixed incident direction, and \(J\) any nonempty compact subarc of \(d\cdot\nu<0\). Fix a reference length \(\ell>0\). For every \(C>0\) and all sufficiently large \(k\), any admissible sound-soft \(C^2\) rival \(B\) with identical complex far field for this one wave satisfies
\[
       \operatorname{dist}(J,B)\le C\,\frac{\log(2+k\ell)}{k}
       \quad\Longrightarrow\quad
       \overline D\text{ is a whole component of }B.
\]
Here and below distances are taken between closed solids or the indicated closed sets. Along any sequence of matching rivals lacking the true component the ratio \(k\operatorname{dist}(J,B)/\log(2+k\ell)\) therefore tends to infinity. The last section proves this stronger estimate by carrying the curvature-dependent reflected amplitude through the wall.

Let \(D\) be a fixed planar sound-soft Jordan body with real-analytic, strictly positively curved boundary. Fix any real traveling direction \(d\). For every \(M>0\), for all sufficiently large \(k\), every admissible equal-column rival \(B\) satisfies
\[
     \sup_{y\in\overline D}\operatorname{dist}(y,B)\le M/k
       \quad\Longrightarrow\quad
       \overline D\text{ is a whole component of }B.
\]
In particular a connected rival under this one-sided approximation is exactly \(D\). No nesting, normal graph, curvature, number of components or size control is imposed on the competing geometry, beyond the usual \(C^2\) boundary and connected exterior. Equivalently, along any sequence \(k\to\infty\), every equal-data sequence missing the true component has \(k\sup_{\bar D}\operatorname{dist}(\cdot,B)\to\infty\). The assertion uses just the measured wave at each individual frequency. The threshold may depend on \(D,d,M\).

In fact only **one interior point** needs to be approximated. A point \(p\) of the illuminated reference wall can be chosen, depending on \(D,d,M\), so that the hypothesis can be replaced by
\[
                 \operatorname{dist}(p-2(M+1)\nu(p)/k,B)\le M/k .
\]
Here \(\nu\) is the outward normal. This observation concerns exact equality of far fields and gives a spatial test at the wavelength scale.

## Uniform analytic continuation across an illuminated wall on that scale

Write \(\Gamma=\partial D\). On each closed subarc strictly inside \(d\cdot\nu<0\), the normalized exterior total satisfies the boundary asymptotic
\[
              k^{-1}e^{-ikd\cdot q}\partial_\nu U_k(q)
                          =2i\,d\cdot\nu(q)+o(1)
\]
uniformly there. The physical exterior field is uniformly bounded on an outer neighborhood of a slightly smaller subarc. One way to obtain this second assertion and the needed physical access is the illuminated reflected-ray estimate: for all large \(k\) the scattered modulus is less than one on every open reflected ray from the subarc. These rays fill a whole one-sided collar and each leads to infinity. Any equal-data rival avoids the open rays by the farthest-hit argument, since \(|U_k|>0\) on each ray. [Convex boundary-current expansion](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_137.pdf) · [Reflected-ray estimate down to the wall](../Schiffer_Ansh/scratchpad/illuminated-rays.md)

Fix \(A<\infty\). At a wall point \(q\) in the smaller subarc rotate into tangent and outward-normal coordinates and put
\[
               u_{k,q}(X)=e^{-ikd\cdot q}U_k(q+X/k)
\]
with this rotation understood on \(X\). The native fields extend analytically to the *whole* real ball \(|X|<A\) for all large \(k\), with uniform bounds on each fixed order of derivatives there. The bound can depend on \(A\). Here it matters that \(A\) can be arbitrarily large while held fixed during \(k\to\infty\).

For details, lift \(u_{k,q}\) to the harmonic function \(e^Y u_{k,q}(X)\) in one additional real dimension. In a ball of radius \(L\) about the boundary point it has zero Dirichlet data on the analytic side and is bounded by \(2e^L\) in the exterior for all sufficiently large \(k\) at fixed \(L\). Use the local Cauchy estimates for harmonic functions up to an analytic Dirichlet boundary. After scaling this ball to unit size, they bound the derivatives at its center by \(C_L C_0^j j!\) in order \(j\). The radius constant \(C_0\) can be chosen independent of \(L\) when \(k\) is sufficiently large depending on \(L\). Indeed the wall in these unit coordinates is the graph \(g(hX_1)/h\), constant in the lifted \(Y\)-direction, where \(h=L/k\) and \(g(0)=g'(0)=0\). The graph charts on the compact illuminated arc have a common complex radius and bound. For \(h\) small these rescaled graphs and their flattenings are uniformly bounded on a fixed complex unit neighborhood and tend to the flat charts; ellipticity and the local second-order Dirichlet estimate are uniform there. The local analytic estimates depend on precisely these analytic coefficient and ellipticity bounds. The first Sobolev norm on a smaller unit half-ball is bounded in terms of \(e^L\) by the zero-Dirichlet Caccioppoli estimate. Sobolev embedding after a fixed extra number of derivatives gives the displayed pointwise bound. Scaling back supplies \(C_L(C_0/L)^j j!\). Choose \(L\) larger than a dimension-dependent multiple of \(A C_0\). The Taylor series now extends across \(|X|\le A\), with uniform derivative bounds and a slightly larger common convergence ball. This argument permits growth of \(C_L\) with \(L\); it uses no bounds on the unknown rival field. [Costabel–Dauge–Nicaise, Remark 2.6.8 and Theorem 2.7.1(i), estimate (2.68)](https://costabel.perso.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.pdf#page=104)

Along any sequence \(q_j\to q_*,\,k_j\to\infty\), compactness on this ball gives \(C^1\) convergence on smaller balls after extraction. The scaled Helmholtz equation has wavenumber one and the boundary graphs converge to the tangent line. The boundary trace of the limit is zero. At each point of that line its normal derivative follows from the displayed current estimate applied at the nearby actual wall point, including the incident phase acquired in the tangential displacement. Thus on a neighborhood the limit has the Cauchy data of
\[
       u_*(X)= e^{i d_t X_t}
               \big(e^{i d_n X_n}-e^{-i d_n X_n}\big),
       \qquad d_n=d\cdot\nu(q_*),\quad d_t=d\cdot\tau(q_*).
\]
Elliptic Cauchy uniqueness identifies the analytic limit throughout the ball. This also identifies every subsequential limit and gives uniformity in \(q\) on the chosen compact subarc.

## A normal segment with only the true wall zero

Set \(A=4(M+1)\), increasing the ball used above slightly when needed. Positive curvature lets us choose an open illuminated subarc \(J\) with a compact closure on which \(0<\beta_-\le -d\cdot\nu<\pi/(4A)\). For \(q\in\bar J\), the imaginary part of the limiting normal derivative at \(X_t=0\) equals \(2d_n\cos(d_n X_n)\). It has one sign and is uniformly separated from zero for \(-A\le X_n\le0\). The uniform \(C^1\) convergence, and the exact zero at \(q\), imply that the continued total has no zero at any point
\[
                 q-s\nu(q),\qquad q\in\bar J,\quad 0<s\le A/k .
\]
In particular this also controls depths \(o(1/k)\).

Suppose an interior point of a rival lies on one of these segments with foot in \(J\) and depth strictly smaller than \(A/k\). From the accessible exterior collar, travel along its normal inward to the first meeting with the closed rival. Up to this first hit, the continued total agrees with the rival field by real analytic continuation from the common exterior. The Dirichlet condition forces a zero there, so the first meeting must be the foot \(q\) itself. The same is true on an open interval of nearby feet, since the original hit farther in was an interior point and normal coordinates are a diffeomorphism in this thin tubular neighborhood. Every foot in this interval is therefore a common wall point with the same exterior side.

Such an open common arc extends through the whole connected true wall. For clarity the analytic true Dirichlet problem extends the total across a collar of the entire real-analytic boundary at this fixed \(k\). At an endpoint of a shared arc, the rival exterior locally forms a connected half-neighborhood. In that neighborhood the extended true solution agrees with the physical rival by analytic continuation from the shared exterior side. A nontrivial real phase of the true field has, at a zero, a leading harmonic homogeneous polynomial; its zero half-arcs have simple, distinct limiting ray directions by the angular implicit function theorem in polar coordinates. The regular tangent of a \(C^1\) wall selects the unique continuation of the previous analytic branch. Consequently the shared arc is both open and closed upon continuation around the true Jordan boundary. Its bounded side is a whole rival component since the rival exterior is connected. [Planar nodal branch argument](nonalgebraic-rival-wall-patches.md)

Finally take \(p\) in the interior of \(J\). A closed ball of radius \((M+1/2)/k\) about \(p-2(M+1)\nu(p)/k\) lies in the tested normal tube, at strictly positive depths \(<A/k\), with feet in \(J\) for all sufficiently large \(k\). This follows from the signed-distance tubular coordinates, or directly from the Lipschitz bound one for distance and the local nearest-point projection. If the distance in the one-point test is \(\le M/k\), this larger ball contains an interior rival point since a \(C^2\) solid is the closure of its interior. The preceding argument supplies the full true component. The same test follows from the one-sided Hausdorff bound since its center is in \(D\).

## Curvature gives separation beyond any fixed multiple of logarithmically many wavelengths

Enlarge \(J\) slightly inside the open illuminated arc. All estimates below are uniform even on a slightly larger arc than \(J\). At \(q\) let \(\beta=-d\cdot\nu(q)>0\), \(a=d+2\beta\nu(q)\) and \(w_k=U_k-u^{\rm inc}_k\). Use the reflected ray coordinate \(t\) and define
\[
       V_{k,q}(t)=e^{-ik(d\cdot q+t)}w_k(q+t a).
\]
The exact soft trace gives \(V_{k,q}(0)=-1\). On \(0\le t\le t_0\), the stationary-phase estimate for the physical field gives
\[
       V_{k,q}(t)=-(1+2\kappa(q)t/\beta)^{-1/2}+O_{C^1}(k^{-1}).
\]
In particular \(\Re V'_{k,q}(0)=\kappa(q)/\beta+O(k^{-1})\), uniformly positive. For each fixed integer \(N\) one also has \(\|V_{k,q}\|_{C^N[0,t_0]}\le C_N\). Indeed in the local two-variable stationary-phase proof the critical value is exactly \(t\). After removal of \(e^{ikt}\) the Morse change of variables puts the remaining phase in a fixed quadratic form. Differentiating \(N\) times acts only on the smooth transformed amplitude with bounded jets of each fixed order. The complementary terms stay rapidly decreasing after \(N\) derivatives by performing more integrations by parts. The tangential Fourier representation at the wall keeps the stationary Hessian nondegenerate at \(t=0\). [Physical ray expansion and complementary estimates](../Schiffer_Ansh/scratchpad/illuminated-rays.md)

We record the growth bound for the continuation since its dependence on radius matters. For \(R\ge1\) and \(R/k\) sufficiently small the scaled trace \(V_{k,q}(s/k)\) extends holomorphically to \(|s|\le R\), where it is bounded by \(C_1 e^{C_2 R}\). In the harmonic-lift proof above take \(L=\Lambda R\), where \(\Lambda\) is a sufficiently large fixed constant. The lifted solution has modulus at most \(2e^L\) on the real exterior ball because the open outgoing rays fill a fixed outer collar. On the rescaled unit ball the flattened analytic graph, ellipticity constants and local Dirichlet estimates are uniform whenever \(L/k\) is small. The derivative bounds used above therefore take the explicit form \(C e^L(C_0/L)^j j!\) in the scaled spatial coordinates. The factor \(C e^L\) follows by linearity from the unit-scale exterior sup bound, Caccioppoli on a smaller half-ball, and the uniform analytic estimate there. Summing the Taylor series in the single complex direction \(s a\) for \(|s|\le R\) gives \(C'e^L\). Removing the incident wave and factoring \(e^{-is}\) costs at most two further factors \(e^R\). This proves the stated bound with constants independent of \(R,k,q\). Overlapping real continuations agree on a collar by their common exterior values.

Fix \(A>0\), set \(S=A\log(2+k\ell)\), and fix a disk \(|z|<T\) with \(T>5\). Let \(P_{k,q}\) denote the degree \(N-1\) Taylor polynomial of \(V_{k,q}(t)\) at \(t=0\) and put
\[
        E_{k,q}(z)=V_{k,q}(S z/k)-P_{k,q}(S z/k).
\]
For all sufficiently large \(k\) the preceding holomorphic bound gives \(|E|\le C_N e^{C_2 TS}\) on the disk. The polynomial is bounded since each of its finitely many coefficients is bounded and \(TS/k\to0\). On the real slit \(2\le z\le3\) the real Taylor remainder estimate gives \(|E|\le C_N(3S/k)^N\). The harmonic measure of the slit in the slit disk has a positive minimum \(\omega_0\) on a fixed closed complex neighborhood of \([-1,0]\) disjoint from the slit and outer circle. Apply the maximum principle to \(\log|E|\) with these two boundary bounds. The resulting bound on this neighborhood is
\[
       C_{N,A,T}\,(3S/k)^{N\omega_0} e^{C_2 TS}.
\]
Choosing \(N\) after \(A,T,\omega_0\) makes this \(O(k^{-3})\), even including the logarithmic factor. Cauchy's estimate on a smaller neighborhood gives the same order for \(\partial_z E\). In the physical coordinate \(t\), uniformly for \(-S/k\le t\le0\), it follows that
\[
       V_{k,q}(t)=-1+o(1),\qquad
       V'_{k,q}(t)=V'_{k,q}(0)+o(1).
\]
Here the derivative error from \(E\) is \(O(k^{-2}/S)\), and the bounded higher coefficients of \(P_{k,q}\) contribute \(O_N(S/k)\) to its change of slope. Consequently \(\partial_t|V_{k,q}(t)|^2\) is strictly negative throughout. The exact trace gives \(|w_k(q+t a)|>1\) for \(-S/k\le t<0\), so the continued total has no zero on any of these backward ray segments. The real incident wave has modulus one.

The map \((q,t)\mapsto q+t a(q)\) is a diffeomorphism in a fixed collar locally along the arc. Its transverse Jacobian at \(t=0\) is \(\beta\), uniformly positive, and the inverse has a uniform Lipschitz bound on smaller patches. A finite cover of \(J\) by such patches within the enlarged arc shows that its two-sided open Euclidean neighborhood of radius \(c S/k\) lies in their images with \(|t|<S/k\), for a uniform \(c>0\). Every positive ray is accessible from infinity and avoids \(B\). If an interior rival point is in this neighborhood on the negative side, travel from positive \(t\) along its ray towards it. Through the first hit the uniquely continued true field has its only possible zero at \(t=0\). The hit must therefore be \(q\). The interior point persists on nearby rays, giving an open common arc, hence the full true component by the argument above. An interior rival point at \(t=0\) would already intersect the positive collar. Since the closed rival is the closure of its interior, absence of the true component gives \(\operatorname{dist}(J,B)\ge cS/k\). Choosing \(A>C/c\) proves the claim, including the non-strict inequality in its hypothesis.
