# One plane wave for an arbitrary number of separated soft configurations

In dimension \(n\ge3\), let \(s=(n-1)/2\). There are positive constants \(\epsilon_n,\kappa_n\) such that the following holds. A bounded admissible sound-soft obstacle is contained in a finite union of balls \(B_a(c_i)\). Each ball can contain arbitrarily many pieces of arbitrary shape. Suppose
\[
 ka\le\kappa_n,\qquad H=\max_i\sum_{j\ne i}(a/|c_i-c_j|)^s\le\epsilon_n .
\]
Then one traveling plane wave determines the obstacle against **every** admissible sound-soft rival, at any incidence. There is no bound on the number of occupied balls, the overall diameter or the total capacity. No condition is imposed on the rival. Constants are qualitative. The condition on the distances uses the physical size \(a\) and stays fixed as \(k\) tends to zero.

## Experiment 1. Small frequency for each local scattering problem, uniformly in the contents

Scale to \(a=1\) and denote the scaled frequency by \(p\). In each ball \(B_1(c_i)\) write \(D_i\) for the part of the true obstacle it contains. The smallness of \(H\) makes all the balls disjoint with any needed fixed margin. Use fixed local coordinates and take the enclosing sphere of radius 3. For incident Helmholtz data \(h\) regular on \(B_4\), the total solution on \(B_3\) belongs to the closed \(H^1(B_3)\) subspace of functions vanishing on \(D_i\); the boundary forcing is \(\partial_r h-\Lambda_p h\) on \(\partial B_3\), with \(\Lambda_p\) the outgoing exterior Dirichlet-to-Neumann operator.

At every \(p>0\), the real part of the negative DtN multiplier on angular harmonics of degree \(\ell\) is at least \((n-2)/6\). Its radial solution is proportional to \(r^{-(n-2)/2}H^{(1)}_{\ell+(n-2)/2}(pr)\). Nicholson's positive integral for the squared Hankel modulus, with \(K_0\) strictly decreasing on the positive axis, shows that this modulus decreases. The Poincaré inequality with boundary term consequently gives a positive \(H^1(B_3)\) bound for the real outgoing form when \(p\) is sufficiently small, independently of the Dirichlet subspace. To bound the forcing uniformly, choose a smooth radial cutoff \(\eta\) zero on \(B_1\) and one outside \(B_2\). Solve for \(U-\eta h\) with the volume forcing supported in \(1<r<2\) given by the commutator of the Laplacian with the cutoff. It has norm bounded by \(C\|h\|_{H^1(B_4)}\), and \(U-\eta h\) has a homogeneous outgoing condition on the outer sphere. Coercivity gives the claimed local solution bound. On a free annulus \(2<r<3\) this solution is precisely the outgoing field \(w\); interior estimates give uniformly bounded Cauchy data for its Green representation. [Nicholson's integral, DLMF 10.9.30](https://dlmf.nist.gov/10.9.E30)

For \(0<p\le p_0\), \(r\ge4\), the outgoing kernel and any fixed number of its Cartesian derivatives are bounded by \(C r^{-s}\), with scaling \(a=1\). For \(pr\le1\) this follows from its Newtonian bound \(C r^{2-n}\) and differentiated small-argument Hankel bounds. For \(pr\ge1\) its leading bound is \(C p^{(n-3)/2}r^{-s}\) with the same upper bound on the derivatives. Here \(n\ge3\) matters both at zero frequency and at large distance. These bounds apply equally to points in a fixed local room around a different distant center.

**What worked.** The static sphere operator is coercive on the whole Sobolev space. Its estimate survives every choice of interior Dirichlet obstacles. **Limit.** In two dimensions its constant angular multiplier tends to zero and the outgoing kernel is logarithmic at small argument.

## Experiment 2. A uniform bound on multiple scattering and a single local discrepancy

Use the product space of incoming regular solutions on the balls \(B_4(c_i)\), with the maximum of the local \(H^1\) norms. Let \(w_j[h_j]\) be the isolated outgoing field of room \(j\). The transfer map sends a vector \(h\) to \((\sum_{j\ne i}w_j[h_j])_i\). The layer estimate and kernel decay show its operator norm is at most \(CH\), independent of the number of centers. For \(CH<1/2\) the system \(h_i=I+\sum_{j\ne i}w_j[h_j]\) is invertible by the convergent geometric series, with every local norm bounded by the same \(C_1\). Patching \(I+\sum_jw_j[h_j]\) gives the actual total field. The finite sum is outgoing after subtracting \(I\) and satisfies the true zero traces.

For any point \(x\) outside all \(B_T(c_i)\), choose a nearest center \(c_i\). Then \(|x-c_j|\ge |c_i-c_j|/2\) for \(j\ne i\). The representation of the individual fields yields
\[
             |U(x)-I(x)|\le C_2(T^{-s}+2^sH).
\]
Fix \(T\) so the first term is less than \(1/4\); take \(\epsilon_n\) small enough for the remaining term to be less than \(1/4\), the transfer estimate to hold, and the closed \(B_T(c_i)\) to be disjoint. The open exterior of these finitely many disjoint balls is connected. Every point in it can be reached from infinity through nonzero true field. By equality of the data, any rival meeting such a path for the first time would have zero trace at a nonzero point of the true field. Hence this region lies in the unbounded joint exterior \(G\).

If the obstacles differ, one of their exteriors contains a nonempty discrepancy component outside \(\bar G\). Such a component is connected and is confined to **one** \(B_T(c_i)\). Both real phases are Dirichlet eigenfunctions there; already their first nonzero phase requires volume at least \(\omega_n(j_{n/2-1,1}/p)^n\), or use the two-phase bound. Taking \(\kappa_n\) sufficiently small makes this exceed the volume of one ball \(B_T\). This proves the claim. The full [discrepancy argument](finitely-many.md) permits a disconnected rival and nonsmooth discrepancy.

For example centers spaced along a geometric progression satisfy a uniformly small row sum when the initial separation is chosen large; any finite number of independently filled rooms is allowed. In \(n\ge4\) equally spaced centers on a line also work at sufficiently large fixed spacing since \(s>1\). In three dimensions that absolute-value estimate for an equally spaced chain grows logarithmically with its length.

**What worked.** A competitor can occupy only disjoint fixed-radius rooms. The Dirichlet volume cost applies within one room even if the total occupied or available volume is enormous. **Limit.** Absolute summation gives a sufficient separation rule. It does not decide a dense train of scatterers.

## Experiment 3. Explicit three-dimensional constants and different local radii

In \(\mathbb R^3\) allow the true rooms \(B_{a_i}(c_i)\) to have different positive radii. The following explicit pair of inequalities suffices for all-rival uniqueness:
\[
 k\max_i a_i\le 1/32,\qquad
 \max_i\sum_{j\ne i}\frac{a_j}{|c_i-c_j|}\le 1/256.
\]
The proof works in the Newton-energy space \(X_i\) of charges on the true boundary in room \(i\), with norm \(\|\sigma\|_*=\|\nabla S_0\sigma\|_2\). The Newton single-layer form is its inner product. This includes signed complex charges. The construction and trace interpretation for arbitrary smooth obstacles are detailed in the [single-obstacle capacity proof](capacity-independent.md). Use the product norm \(S=\max_i\|\sigma_i\|_*/\sqrt{4\pi a_i}\).

Let \(\chi_i\) be one in \(B_{a_i}\), linear in distance to the center down to zero at \(2a_i\), and zero beyond. Put \(b_i=\sqrt{4\pi a_i}\). Then \(\|\nabla\chi_i\|_2<2b_i,\ \|\chi_i\|_2<2a_i b_i\), and \(\sup_x\|\chi_i/|x-\cdot|\|_2<2b_i\) by spherical rearrangement. For any smooth test \(f\), its charge-dual norm divided by \(b_i\) costs at most \(2(\sup|f|+a_i\sup|\nabla f|)\) on \(B_{2a_i}\). The incident plane wave therefore costs at most \(2(1+1/32)\).

For the same-room Helmholtz minus Newton layer, write \(g=(e^{ikr}-1)/(4\pi r)\). The bounds \(4\pi|g|\le k,\ 4\pi|g'|\le k^2/2,\ 4\pi|g''|\le k^3/3\) follow by integrating \(ik e^{ikrt}\) for \(0<t<1\). A Cartesian derivative has gradient bounded by \((k^3/3+k^2/(2r))/(4\pi)\). With \(p_i=ka_i\), testing against \(\sigma_i\) thus gives
\[
 \sup|g*\sigma_i|\le(2p_i+p_i^2)S,\qquad
 a_i\sup|\nabla(g*\sigma_i)|\le \sqrt3(2+2p_i/3)p_i^2 S\le5p_i^2 S.
\]
Apply the cutoff once more on the receiving side. The norm of the self perturbation is at most \(4p_i+12p_i^2\) relative to the diagonal static isometry. The kernel estimates can first be used on smooth charges with a mollified \(g\) and then passed to the Newton-energy completion.

For centers at distance \(D_{ij}\) the row inequalities in both directions give \(D_{ij}\ge256\max(a_i,a_j)\). For \(x\in B_{2a_i}, y\in B_{2a_j}\), put \(r=|x-y|\ge D_{ij}/2\). Relative to \(1/(4\pi r)\), the outgoing kernel \(G\) has modulus one, first derivative bounded by \(k+1/r\), and directional Hessian norm bounded by \(k^2+3k/r+3/r^2\). Hence \(|G|,\ a_j|\nabla_yG|,\ a_i|\partial_{x_l}G|,\ a_i a_j|\nabla_y\partial_{x_l}G|\) are each at most \(2/(4\pi D_{ij})\). Applying the source cutoff to the first two gives \(|G*\sigma_j|\le 8(a_j/D_{ij})S\). Applying it to the last two and summing the three coordinates gives \(a_i|\nabla(G*\sigma_j)|\le8\sqrt3(a_j/D_{ij})S\). Thus testing again on the receiving room gives a transfer norm at most \(44a_j/D_{ij}\).

The full layer equation, preconditioned by the static isometry in each room, has perturbation norm at most
\[
 b=4/32+12/32^2+44/256<0.31 .
\]
The convergent geometric series gives \(S\le 2(1+1/32)/(1-b)<3\). Its resulting one physical scattered field is the sum of its outgoing Helmholtz potentials, since all Dirichlet traces have been enforced.

If \(x\notin\bigcup_i B_{64a_i}(c_i)\), the same source-cutoff calculation gives \(|G*\sigma_j(x)|\le8S a_j/|x-c_j|\). Choose a nearest center in ordinary distance and use \(|x-c_j|\ge D_{ij}/2\) for the others. The total scattered modulus there is at most
\[
 24(1/64+2/256)=9/16<1 .
\]
The enlarged closed balls are disjoint. Each possible discrepancy component must therefore be confined to one enlarged ball, whose dimensionless radius \(64ka_i\le2<\pi\) puts its first Dirichlet eigenvalue above \(k^2\). This excludes every rival.

**What worked.** The static charge norm can be scaled with each individual radius. Off-diagonal transfers have the source radius in the numerator, so widely different local radii and arbitrarily large total capacity are allowed. **Limit.** The constants bound absolute kernel transfers and leave coherent cancellation unused.
