# Actual planar soft obstacles with a prescribed signed logarithmic point-source quadrature

Fix an incident direction \(d\) and one real \(k>0\) at a time. We construct analytic planar soft generators whose *physical* projected source \(\Re(\partial_\nu U)\,ds\) has the same Fourier transform at \(|\xi|=k\) as finitely many explicitly weighted real point charges. Here \(\nu\) points out of the true solid. The point weights may have either sign. The same one measured column identifies each constructed generator among arbitrary bounded \(C^2\) planar sound-soft rivals with connected exterior. There are disconnected examples of unbounded electrical diameter, including examples with exactly zero total prescribed charge. The shapes in the perturbative branch can depend on the illumination. [Three-dimensional comparison](soft-physical-real-pole-domains.md) · [Exact recovery of the signed atomic representative](finite-atomic-angular-recovery.md)

## Experiment 1. A logarithmic static seed

Choose distinct sites \(p_j\) and nonzero real relative weights \(c_j\) with \(\sum_j c_j=1\). Choose a regular enclosing level of
\[
         g_0(x)=\sum_j c_j\log|x-p_j|-s.
\]
For any fixed sites and such weights this is possible by taking \(s\) sufficiently large. Indeed \(g_0=\log r-s+O(r^{-1})\) and \(\partial_r g_0=1/r+O(r^{-2})\) uniformly outside a fixed ball. The zero level in that exterior is a single analytic radial graph enclosing all sites; its **filled** solid is \(D_0\). With both signs, the function can have other levels inside the filled solid. Its outer wall \(\Gamma_0\) has \(q_0=\partial_\nu g_0>0\), and its logarithmic capacity is \(e^s\), since the normalized exterior Green function with its pole at infinity is precisely \(g_0\). The same construction works at a specified \(s\) by spatial dilation of the seed, with the corresponding dilation of all sites.

Choose at least three noncollinear sites with all weights different to obtain a seed with trivial Euclidean symmetry. Any symmetry preserves the normalized exterior Green function, and continuation of the two logarithmic sums on the complement of their combined sites preserves the weighted point configuration. All sufficiently small closed-wall deformations retain trivial symmetry: center each solid at its centroid, take a convergent subsequence of orthogonal symmetries if needed, and use a power staying a uniformly positive distance from the identity to obtain a nonidentity symmetry of the limit.

**What worked.** The exterior logarithmic Green flux fixes the *total relative charge* to one; negative individual charges are compatible with a regular enclosing wall. A single regular bounding level containing all sites cannot have zero total logarithmic charge, since its sign-definite conormal would have nonzero flux.

## Experiment 2. Remove the logarithmic constant from the physical scattering problem

Let \(\ell=\log(2/k)-\gamma,\ \tau=1/\ell\), so \(k=2e^{-\gamma-1/\tau}\) on the positive branch. Write \(\Phi_k=iH_0^{(1)}(k|x|)/4\), with \((\Delta+k^2)\Phi_k=-\delta_0\), and \(S_k\) for its boundary single-layer trace. On the bounded seed wall and nearby normal graphs,
\[
 S_k=(\ell+i\pi/2)(\textstyle\int\cdot\,ds)/(2\pi)+S_0+R_k,\qquad
 S_0(x,y)=-\log|x-y|/(2\pi).
\]
The remainder tends to zero in the usual single-layer mapping norm and its first shape-operator derivative; on a fixed-diameter family it is \(O(k^2(1+|\log k|))\). This follows from the convergent \(J_0,Y_0\) series: the remaining kernel is a smooth term plus \(|x-y|^2\) times a convergent analytic-series multiple of \(\log|x-y|\). Pullbacks and their shape derivatives have the same smoothing estimate. Work in the real little Hölder graph space \(h^{2,\alpha}\) with conormal target \(h^{1,\alpha}\), for instance; the boundary Jacobians are included in pulled-back integrals. [Planar scattering and its low-frequency integral equation](https://www.cambridge.org/core/journals/proceedings-of-the-royal-society-of-edinburgh-section-a-mathematics/article/abs/direct-and-inverse-scattering-problems-for-an-arbitrary-cylinder-dirichlet-boundary-conditions/AC6F134E557E09BF3740D1E541E2E5DB) · [Schauder-space shape dependence of Helmholtz layers](https://research.unipd.it/handle/11577/2273061)

The physical total \(U=I-\Phi_k*(q\,ds)\), \(I=e^{ikd\cdot x}\), has \(S_kq=I\). Conversely solving this equation gives the physical density for sufficiently small \(k\), by exterior uniqueness, the zero interior trace and interior nonresonance. Set \(\sigma=\ell q\) and introduce the scalar \(b\) so that the exact equations are
\[
 (S_0+R_k)\sigma+b=\ell(I-1),\qquad
 (1+i\pi\tau/2)\frac1{2\pi}\int_\Gamma\sigma\,ds-\tau b=1.             \tag{1}
\]
At \(\tau=0\) the bordered operator \((\sigma,b)\mapsto(S_0\sigma+b,\int\sigma)\) is invertible. Its unrestricted single-layer part is an elliptic operator of order minus one and index zero, and the added finite-dimensional augmentation likewise has index zero. In the kernel the potential has zero total charge, tends to zero at infinity and has constant boundary trace \(-b\); the unique bounded exterior harmonic function with constant boundary trace is constant, by inversion and removability at infinity. Thus \(b=0\), the potential is zero on both sides by Dirichlet uniqueness, and its jump gives \(\sigma=0\). This proof also applies on a wall of logarithmic capacity one where the unbordered map has a constant-mode defect.

It follows that for a graph \(f\), the \(\tau=0\) solution in (1) is \((q_f^G,\log\operatorname{cap}D_f)\), where \(q_f^G\) is the conormal of the normalized logarithmic Green solution. Equations (1) converge to this limit continuously, including the derivatives with respect to \(f\); \(\ell(I-1)\) tends to zero in the required norms. All normalized densities are bounded there and have imaginary part \(O(\tau)\), since the static solution is real and the operator and incident corrections are \(O(\tau)\).

**What worked.** The bordered inverse handles every capacity uniformly near the chosen seed. The physical flux normalization and its imaginary radiation correction retain their exact factors; simply asking for a harmonic incident constant at infinity in two dimensions would lose the solution.

## Experiment 3. Fix the physical strengths exactly by retaining the next mean-flux equation

Prescribe \(A(\tau)=(1-s\tau)^{-1}\) and solve on each neighboring solid
\[
 (\Delta+k^2)W=2\pi A(\tau)\sum_j c_j\delta_{p_j},\qquad W|_{\partial D_f}=0 .
\]
Interior uniqueness holds uniformly near the bounded seed. To see regular dependence choose the separated singular representative
\[
 \frac{\pi A}2\sum_j c_j\left[Y_0(k|x-p_j|)
                                  +(2\ell/\pi)J_0(k|x-p_j|)\right].
\]
Adding the regular \(J_0\) removes the divergent constant from \(Y_0\) while preserving its source. The result tends to \(A\sum c_j\log|x-p_j|\) on compact sets off its sites. The regular interior correction with its smooth wall data varies continuously in \(\tau\) and continuously differentiably in the wall graph. Its interior mass and first shape derivative stay bounded, since the logarithmic singularities are locally integrable at the fixed interior sites and the shape maps may be taken identical in neighborhoods of the sites.

Let \(R=\Re\sigma-\partial_\nu W\) on the wall. In the graph equation take the reference-wall mean-free projection of \(R\,ds_f/ds_0\), together with \(\int_{\Gamma_f}R\,ds/(2\pi\tau)\). Vanishing of these two equations is equivalent to \(R=0\) for positive \(\tau\). The second equation has a regular limit **for all neighboring graph parameters**, not only at the seed. By (1) and integration of the interior equation it equals
\[
 \Re\frac{b-i\pi/2}{1+i\pi\tau/2}
          -\frac{A(\tau)-1}{\tau}
          +\frac{k^2}{2\pi\tau}\int_{D_f}W\,dx
     \ \longrightarrow\ \log\operatorname{cap}D_f-s .                   \tag{2}
\]
Its shape derivative converges as well. At the seed the two unperturbed fields agree with \(g_0\) in a wall collar. Consequently their conormal shape derivative terms due solely to evaluation and the moving normal cancel. The mean-free graph derivative is
\[
             h\longmapsto
            (\Lambda^0_{\rm ext,bounded}-\Lambda^0_{\rm int})(-q_0h).   \tag{3}
\]
Both static maps use the same solid-outward normal; the exterior derivative is the bounded harmonic extension, because the coefficient of logarithmic growth was fixed. The difference maps onto all conormals of integral zero and has kernel the constant traces. This follows directly from the zero-charge single layer and its jump: for a zero-mean density choose its single-layer trace, whose bounded exterior and interior extensions have conormal difference minus that density. Conversely equal conormals glue to a bounded entire harmonic function. A bounded right inverse follows from the Schauder layer estimate. Multiplication by positive \(q_0\) in (3) therefore leaves kernel \(\mathbb R/q_0\). At \(h=1/q_0\), the exterior Green derivative has constant boundary trace \(-1\) and equals \(-1\) all the way to infinity. Differentiating the asymptotic \(\log r-\log\operatorname{cap}D_f\) then gives \(D\log\operatorname{cap}[1/q_0]=1\). Thus (2) and (3) together give a bounded isomorphism on the full graph space.

The parameter-continuous implicit function theorem now produces exact zeros \(f(\tau)\to0\) for all sufficiently small positive \(\tau\). It only needs uniform continuity in the parameter of the maps and their graph derivatives near the seed, as is seen directly by contraction after applying the inverse of the seed derivative. Alternatively one can fix the linear gauge \(\int q_0 f\,ds=0\), leave \(A\) adjustable and use the unscaled scalar flux as the missing equation; its derivative in \(A\) at zero is \(-1\). Equation (2) is stronger because it leaves **all the strengths prescribed**.

Glue \(W\) to \(\ell\Re U\) across the true wall. Matching their conormals and zero Dirichlet traces gives a real Helmholtz solution off the poles in the distributional sense. It is analytic across the wall, whose conormal remains positive; hence the actual zero wall is itself analytic. Green's identity against \(e^{-ik\omega\cdot x}\) gives for every \(\omega\in S^1\)
\[
         \int_{\partial D_f}e^{-ik\omega\cdot y}\Re q(y)\,ds
            =\frac{2\pi}{\ell-s}\sum_j c_j e^{-ik\omega\cdot p_j}.      \tag{4}
\]
Thus the realized source weights are exactly \(2\pi c_j/(\ell-s)\). A spatial dilation to any specified positive physical frequency preserves these two-dimensional weights, scaling the sites and the obstacle together.

**What worked.** Dividing the *mean* residual by \(\tau\) restores exactly the missing capacity derivative, while leaving the invertible mean-free shape equation intact. Applying an unscaled implicit function theorem with both the charge and all graph directions fixed would incorrectly assume invertibility.

## Experiment 4. Global zero geometry and all-rival identification

The measured real field on every hypothetical generator exterior is the same global function off the sites,
\[
 V(x)=\cos(kd\cdot x)+\frac{\pi A}{2\ell}
               \sum_j c_jY_0(k|x-p_j|)+ H(x),
 \qquad H(x)=\tfrac14\int_{\Gamma}J_0(k|x-y|)\Im q(y)\,ds .
\]
Indeed the outgoing layer with density \(\Re q\) agrees with the atomic outgoing field by (4) and Rellich. The remaining term uses \(\Im\Phi_k=J_0/4\), and its whole-space value is uniquely determined by the perpendicular projected far field through the circle Herglotz formula. Unique continuation extends the equality off the sites within each candidate's connected exterior. Any site must be strictly inside every generator because its logarithm diverges in every approaching exterior cone, whereas the physical field is bounded up to every \(C^2\) candidate wall. By (1), \(\|H\|_\infty\le C\tau^2,\ \|\nabla H\|_\infty\le Ck\tau^2\) using the real-circle integral for \(J_0\).

Here are uniform signs outside the true wall. On a fixed compact neighborhood of the exterior, including its moving Dirichlet collar, \(\ell V\to g_0\) away from the poles, with positive conormal bounded below at the wall. This also follows from the bordered representation: the exterior scaled field is \(\ell(I-1)-b-S_0\sigma-R_k\sigma\). For \(R\le r\le k^{-1/2}\) use the real \(Y_0(k r_j)\) series, with \(r_j=|x-p_j|\). The constant \(-A\ell\) from its sum cancels \(\ell\cos(kd\cdot x)\) up to \(O(1)+O(\ell k^2r^2)\), and the remaining term is \(A\sum c_j\log r_j=\log r+O(1)\) uniformly in that range (use \(A-1=O(1/\ell)\)). The Bessel-series remainder is bounded by \(Ck^2 r^2(1+\ell+|\log r|)\), hence uniformly bounded. Increasing fixed \(R\) makes \(\ell V>0\). For \(k^{-1/2}\le r\le\delta/k\) with fixed small \(\delta>0\), \(\cos(kd\cdot x)\ge\cos\delta\) and the full signed \(Y_0\) correction is bounded below by \(-1/2-o(1)-O(\delta^2)\). For signed weights use \(\sum c_j=1\): replace each \(Y_0(kr_j)\) by \(Y_0(kr)\), with an error \(O(1/r)\) since \(zY'_0(z)\) is bounded on a fixed small interval and the sites are fixed. Choose \(\delta\) sufficiently small.

In the last region \(kr\ge\delta\), the real Bessel functions and their first derivatives are uniformly bounded for all arguments \(k r_j\ge\delta/2\). Thus \(V=\cos(kd\cdot x)+O(\tau)\) and \(\partial_d V=-k\sin(kd\cdot x)+O(k\tau)\). Every zero lies in a fixed angular-width slab about \(kd\cdot x=\pi/2+\pi l\), where strict monotonicity in direction \(d\) holds and the two slab faces have opposite signs. Each transverse coordinate sees exactly one zero there, so each slab provides a regular unbounded graph. There are no other compact exterior zero components.

Negative prescribed weights may create internal compact zero curves. They do not spoil identification. The connected interior sign component next to the entire true wall contains a pole in its closure: otherwise it would give a nontrivial homogeneous zero-Dirichlet eigenfunction in a subdomain of \(D_f\) at \(k^2<\lambda_1(D_f)\). Positive-height truncations justify this even on a nonsmooth nodal frontier. Near a pole its monopole dominates, so a punctured neighborhood belongs to that component. Every rival contains the pole and cannot cut a sign component by its zero wall, hence must contain the whole interior collar and, by closure, the true wall. A connected rival exterior cannot enter the solid enclosed by this Jordan wall. Every further compact rival wall beyond the true wall would have to be one of the unbounded nodal graphs, impossible by the same-dimension local openness of a regular zero curve. A contact with the true regular zero curve likewise makes that full component common. This proves the claimed uniqueness against arbitrary admissible soft rivals.

**What worked.** The sign in the middle zone requires the combined total logarithmic coefficient; bounding the signed terms separately there needlessly loses the positivity. A negative internal charge can add nodal loops, but a subresonant interior nodal collar must reach a compulsory pole, which prevents replacing the true outer wall by those loops.

## Experiment 5. Separated physical clusters with either incident sign

Take any fixed finite number \(M\) of the regular connected seeds above. Their local sites, weights \(c_{ij}\) of total one, and constants \(s_i\) are fixed independently for each seed. Choose signs \(\eta_i\in\{1,-1\}\), a perpendicular unit vector \(d^\perp\), and distinct real \(a_i\). Place their centers at
\[
        C_i(k)=a_i k^{-2}d^\perp+
                         \frac{\pi(1-\eta_i)}{2k}d .
\]
The physical incident phase at the center is exactly \(\eta_i\). For distinct centers \(k|C_i-C_j|\to\infty\), so the electrical diameter is unbounded whenever \(M\ge2\). Use local normal-graph charts translated by these centers.

Give cluster \(i\) its own scalar \(b_i\) in (1). The first equation adds \(\sum_{j\ne i} S_{ij,k}\sigma_j\) to its left and has right side \(\ell(I_i-\eta_i)\), \(I_i=\eta_i e^{ikd\cdot x_{\rm local}}\). The second equation becomes \((1+i\pi\tau/2)\int_{\Gamma_i}\sigma_i/(2\pi)-\tau b_i=\eta_i\). For the shapes and their first graph derivatives the off-diagonal layer operators tend to zero. Indeed the Hankel kernel and each fixed finite argument derivative are \(O((k|C_i-C_j|)^{-1/2})\) on the two separated bounded charts, with additional \(k\) factors in spatial derivatives. The surface element and graph derivatives are bounded uniformly in local coordinates. The diagonal operators are exactly those already treated. In this explicit \(k^{-2}\) construction the off-diagonal bound is \(O(\sqrt k)\), in particular \(o(\tau)\). The limiting density and scalar are \(\eta_i q^G_i,\eta_i\log\operatorname{cap}D_i\). Therefore \(\Im\sigma_i=O(\tau)\).

Match those real densities to interior sources with multipliers \(\eta_i A_i(\tau)=\eta_i/(1-s_i\tau)\). The divided mean-flux residual tends in each cluster to \(\eta_i(\log\operatorname{cap}D_i-s_i)\). The full limiting graph derivative is the direct sum of the invertible one-cluster graph blocks with their factors \(\eta_i\). Hence the parameter-continuous implicit function theorem produces one genuine scattering configuration with all strengths fixed as
\[
          \frac{2\pi\eta_i c_{ij}}{\ell-s_i},
            \qquad \text{at }C_i(k)+p_{ij},\quad i=1,\ldots,M .
\]
No differentiation with respect to the rapidly rotating factor in the long-range Hankel asymptotic is required. Two opposite \(\eta_i\) and identical \(s_i\) realize **exactly zero total global monopole charge**, even though each cluster is bounded by a regular wall with its own local sign. Individual relative weights within each cluster can have either sign as well.

The global uniqueness proof is uniform in this varying separation. Outside every \(\delta/k\) center neighborhood all arguments in the finite \(Y_0\) sum are at least \(\delta/2\), so the full cosine and axial derivative estimates of Experiment 4 still hold. The neighborhoods are disjoint and lie entirely outside the enlarged cosine nodal slabs, since the incident phase at their centers is \(+1\) or \(-1\). Inside the \(i\)-th neighborhood, multiply the real field by \(\eta_i\). In its own coordinates the same near, intermediate, and logarithmic sign estimates apply. Every other cluster contributes \(O(1/\ell)\) to \(V\), and hence \(O(1)\) to \(\ell V\) throughout this neighborhood; on fixed local compacts its actual normalized contribution tends to zero by the large-separation asymptotic. The constant \(R\) can be chosen for all the finitely many clusters. The Herglotz correction remains uniformly \(O(\tau^2)\) with its gradient \(O(k\tau^2)\) by the sum of the physical \(\Im q\)-norms. Consequently all additional exterior zero contours are regular unbounded axial graphs. In each separate true component the sign collar must reach at least one local pole by the same subresonance argument; hence every true component is required individually, even for a rival with unrestricted component count.

The finite-cluster construction can also be read at a single prescribed frequency after dilation, since the two-dimensional point weights are invariant under simultaneous wavenumber and coordinate scaling. The explicit \(k^{-2}\) separations then give examples whose scaled diameters diverge. A fixed seed with all sites held in a bounded region, by contrast, yields only electrically small examples as \(k\to0\).

**What worked.** Separate bordered masses for physically separated clusters let a single traveling wave excite monopoles with opposite signs and known equal absolute totals. The far transverse separation avoids the zeros of the incident cosine and makes the coupling small even after shape differentiation. The analysis assumes a fixed finite number of clusters and supplies no uniform threshold as that number grows.

## Experiment 6. Check the divided mean against the exact disk Fourier mode

For a disk of radius \(a\), the circular physical constant mode has integrated complex conormal \(-4i/H_0^{(1)}(ka)\) by the Bessel Wronskian. Testing its radial interior point-source equation with \(J_0(kr)\) gives the corresponding real atomic weight
\[
    -4\,J_0(ka)Y_0(ka)/(J_0(ka)^2+Y_0(ka)^2).
\]
Solve the scalar equality to \(2\pi/(\ell-s)\) in \(\log a\). Its small-\(k\) solution obeys \((\ell-s)(\log a-s)\to\pi^2/4\): with \(L=\ell-\log a\), the left source weight is \(2\pi L/(L^2+\pi^2/4)\) up to exponentially small errors. The [standard-library radial check](planar_atomic_log_mode.py) evaluated the convergent real Bessel series at \(s=0.3\). For \(\ell=10,20,40,80\) the scaled shifts were \(2.535740,\ 2.483291,\ 2.471276,\ 2.468360\), approaching \(2.467401\). This also locates the sign of the capacity shift arising from the \(+i\pi/2\) radiation constant in (1).

**What worked.** The exact circular mean independently checks the sign and normalization of the fixed physical weight. Matching this one mode is insufficient at any given positive frequency for a true circular obstacle under a traveling plane wave; the other angular modes require the shape correction in Experiment 3.
