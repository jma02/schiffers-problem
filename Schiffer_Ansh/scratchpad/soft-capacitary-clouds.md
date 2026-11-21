# Interacting capacitary clusters and long prolate enclosures in three dimensions

Fix one travelling plane wave of wave number \(k>0\) and arbitrary direction. Newton capacity is normalized by \(\operatorname{cap}(B_a)=4\pi a\). All uniqueness statements below compare with every admissible sound-soft rival, without an enclosure, symmetry, component count or capacity assumption on the rival.

## Experiment 1. Estimate the radiating correction from a bounded static trace

For a compact smooth solid \(K\), possibly with many components, let \(p_K\) be its Newtonian equilibrium potential, one on \(K\), vanishing at infinity. Given \(f\in C(\partial K;\mathbb C)\), let \(V[f]\) be its continuous harmonic extension to the interior and all exterior components, vanishing at infinity. Applying the scalar maximum principle to every rotated real part gives \(|V[f](x)|\le\|f\|_\infty p_K(x)\). Its distributional charge \(\sigma=-\Delta V[f]\) is compactly supported on \(\partial K\) and \(S_0\sigma=V[f]\), since their difference is entire harmonic and vanishes at infinity.

Put \(G(x)=e^{ik|x|}/(4\pi|x|)\), \(g(x)=G(x)-1/(4\pi|x|)\). The radiating field of this charge is \(V[f]+v[f]\), where \(v[f]=g*\sigma\). For a nonnegative, compactly supported, smooth cutoff \(\chi\) identically one on a neighborhood of \(K\), integration by parts gives
\[
 v[f](x)=-\int V[f](y)\big\{ g(x-y)\Delta\chi(y)
     +2\nabla\chi(y)\cdot\nabla_y g(x-y)+\chi(y)\Delta_y g(x-y)\big\}\,dy .
\]
The distributional identity \(\Delta g=-k^2G\) holds throughout space. The integral \(g(r)=(ik/(4\pi))\int_0^1e^{ikrt}\,dt\) and the explicit radiating kernel give
\[
 4\pi|g(r)|\le\min(k,2/r),\qquad
 4\pi|\nabla g(r)|\le\min(k^2/2,k/r+2/r^2).
\]
Hence \(\|v[f]\|_\infty\le \mathcal T_k(\chi)\|f\|_\infty\) where
\[
 \mathcal T_k(\chi)=\sup_x\frac1{4\pi}\int
 \left\{\frac{4k|\Delta\chi(y)|+12k^2|\nabla\chi(y)|}{1+k|x-y|}
             +\frac{k^2\chi(y)}{|x-y|}\right\}dy .
\]
For \(kr\le1\) use the constant kernel bounds and for \(kr\ge1\) the decaying ones. All singularities in the integral are locally integrable in dimension three. The identity can be proved first with a mollified \(g\) and passed to distributions and then continuous functions; the convolutions of the locally integrable derivative kernels with the bounded compactly supported \(V\Delta\chi,V\nabla\chi,V\chi\) are continuous by local \(L^1\) translation continuity. This avoids assumptions on derivatives of the boundary function. It also works with cutoffs constant near the obstacle and smooth where their derivatives are supported.

For one cluster, the trace equation on \(C(\partial K)\) is \(f+v[f]|_{\partial K}=-I\). If \(\mathcal T_k(\chi)<1\), it is invertible by a geometric series, with \(\|f\|_\infty\le(1-\mathcal T_k)^{-1}\). The field \(I+V[f]+v[f]\) has the correct zero boundary data and an outgoing correction. The radiation property is inherited from the outgoing fundamental solution acting on a fixed compactly supported distribution. Local elliptic boundary regularity at the smooth zero wall, or uniqueness of the continuous exterior Dirichlet problem, identifies the field with the physical total.

**What worked.** Harmonic extensions of continuous boundary values can be estimated without bounds on the charge variation or energy. Two derivatives are moved from the unknown extension onto known kernels and cutoffs. **Where it stops.** Bounding the absolute kernels discards oscillation over many wavelengths.

## Experiment 2. A local capacity criterion even below the clearance of the capacitary radii

Partition the true soft solid into finitely many pairwise disjoint compact smooth clusters \(K_i\). Set \(p_i=p_{K_i}\), \(c_i=\operatorname{cap}(K_i)=4\pi a_i\), \(d_i(x)=\operatorname{dist}(x,K_i)\). Define
\[
 H_0=\max_i\sup_{y\in K_i}\sum_{j\ne i}p_j(y),\qquad
 H_k=\max_i\sup_{y\in K_i}\sum_j\frac{k a_j}{1+k d_j(y)} .
\]
Then the two explicit bounds
\[
                         H_0\le1/32,\qquad H_k\le1/4096
\]
suffice for determination by the one wave. Both rows are computed from just the actual obstacle. There is no bound on total capacity, diameter or number of clusters. Separations can be arbitrarily smaller than the individual capacitary radii.

Take a smooth nondecreasing \(\eta\) rising from zero at \(1/4\) to one at \(1/2\) with unimodal derivative of supremum at most 8. Such a derivative is obtained by smoothing a unit-area symmetric trapezoid supported strictly inside this interval. Then \(\int|\eta''|\le16\), \(\int|\eta'|^2\le8\). Put \(\chi_i=\eta(p_i)\). The equilibrium energy identity \(\int F(p_i)|\nabla p_i|^2=c_i\int_0^1 F(t)\,dt\) follows by testing the equilibrium equation with a primitive of \(F\). The level \(\{p_i\ge1/4\}\) has capacity at most \(4c_i\), by truncating \(4p_i\), and volume at most \((64/3)c_i a_i^2\) by isocapacity. Moreover \(p_i(x)\le a_i/d_i(x)\) by its positive equilibrium measure. Consequently
\[
 \int|\Delta\chi_i|\le16c_i,\qquad
 \int|\nabla\chi_i|\le14c_i a_i,\qquad
 \sup_x\int_{\operatorname{supp}\chi_i}|x-y|^{-1}\,dy\le8c_i a_i .
\]
The second inequality is Cauchy–Schwarz and the last is rearrangement against the ball of radius \(4a_i\). The support is contained in the closed \(4a_i\)-neighborhood of \(K_i\). These estimates are independent of its shape.

For \(ka_i\le1/8\), the original, unrelaxed integral in Experiment 1 gives
\[
             |v_i[f_i](x)|\le 200\|f_i\|_\infty
                          \frac{k a_i}{1+k d_i(x)} .
\]
Indeed its global bound is \((16ka_i+22k^2a_i^2)\|f_i\|_\infty\). If \(d_i(x)\ge1/k\), the kernel's distance to the cutoff support is at least \(d_i(x)/2\). The three integral terms are bounded, in units \(\|f_i\|_\infty a_i/d_i(x)\), by \(64,\ 280ka_i,\ (128/3)k^2a_i^2\), whose sum is less than 100. These two bounds yield the stated estimate. In the theorem \(ka_i\le H_k\).

The space of all static boundary traces has the maximum of their continuous norms. Its physical trace equation has identity diagonal from \(V_i[f_i]|_{\partial K_i}=f_i\), the remaining static interactions from other clusters, and the radiating corrections \(v_j[f_j]\). The last two operators together have norm at most \(H_0+200H_k<1/2\). Solving gives \(\max_i\|f_i\|_\infty<2\), independently of the count. The total wave is \(I+\sum_i(V_i[f_i]+v_i[f_i])\), with the same physical identification as above.

There is a pointwise bound on simultaneous static interactions throughout space. Write \(S(x)=\sum_i p_i(x)\) and \(m(x)=\max_i p_i(x)\). For \(i\ne j\), integrate the triangle kernel inequality
\[
 \frac{1}{|x-y|\,|x-z|}
 \le\frac{1}{|y-z|}\left(\frac1{|x-y|}+\frac1{|x-z|}\right)
\]
over the two equilibrium measures divided by \(4\pi\). Summing over unordered pairs yields \(\sum_{i<j}p_i(x)p_j(x)\le H_0 S(x)\). Since \(S(S-m)\le S^2-\sum_i p_i^2\), we obtain \(S-m\le2H_0\). Also \(\sum_i k a_i/(1+k d_i(x))\le2H_k\) everywhere: select a nearest point \(y\) in the union and use \(d_j(y)\le 2d_j(x)\) for every \(j\).

Choose a common regular level \(s\in(1/8,1/7)\) of the finite collection \(p_i\) on their free exteriors. The compact sets \(L_i=\{p_i\ge s\}\) are pairwise disjoint since \(s>2H_0\). Outside their union the scattered modulus is at most
\[
                  2(1/7+2H_0+400H_k)<1 .
\]
Each complement \(\{p_i<s\}\) is connected: a bounded component would have constant boundary data \(s\) for its harmonic \(p_i<s\), contradicting the minimum principle. The disjoint union also has connected complement. For example, each \(L_i\) is a compact smooth manifold with boundary at this regular level; its degree-two cohomology is zero by Alexander duality in the compactified three-space. Degree-two cohomology of the finite disjoint union is the direct sum, and duality applied again proves connectedness. Removing infinity preserves connectivity of this open three-dimensional complement. [Alexander duality, Hatcher, Corollary 3.45](https://pi.math.cornell.edu/~Hatcher/AT/ATch3.pdf)

The whole open exterior of the \(L_i\) is accessible from infinity by paths on which the true total is nonzero. An equal-data soft rival cannot meet such a path for the first time at its zero wall. Each connected bounded discrepancy between the two exteriors must therefore fit in one \(L_i\). Its nonzero Dirichlet eigenfunction at \(k^2\) requires volume at least that of the ball of radius \(\pi/k\) by Faber–Krahn. Yet \(\operatorname{cap}(L_i)\le c_i/s\), so its volume is at most that of a ball of radius \(a_i/s<\pi/k\). This proves uniqueness. [Discrepancy lemma](finitely-many.md)

**What worked.** The interaction cost at small separation is the actual equilibrium potential of the neighboring cluster. The two-equilibrium-measure inequality carries the boundary row to every point without a clearance hypothesis. Confined rooms are selected by static potential and have controlled capacities even when their diameters are arbitrarily large. **Where it stops.** Several high-potential nearby clusters may require grouping them. The criterion is sufficient, and its constants were chosen for direct verification.

## Experiment 3. Two crossed needles with clearance far below their capacitary radii

For a prolate spheroid with focal half-length \(L\) and minor semiaxis \(b\), let \(T=\operatorname{arsinh}(L/b)\). The potential is the uniform line potential of its focal segment divided by \(2T\). Integrating the kernel along the segment gives constant value one on the spheroid; its far coefficient gives \(a=L/T\). At perpendicular distance \(\rho>0\) from its axis the potential is at most \(\operatorname{arsinh}(L/\rho)/T\), since the centered axial position maximizes that line integral.

Take two congruent needles on orthogonal skew axes with clearance between axes \(\delta=a/T\), with \(a>0\) fixed and \(T\to\infty\), so \(L=aT,\ b=L/\sinh T\). Their projections cross, while their physical separation divided by \(a\) tends to zero. On either solid the other potential is at most \(\operatorname{arsinh}(L/(\delta-b))/T=O(\log T/T)\). Choose \(2ka<1/8192\). For large \(T\) the hypotheses of Experiment 2 hold. One can put arbitrarily many such pairs sufficiently far apart: their inter-pair static and dynamic sums tend to zero at large separations for each count. The total capacity can grow without bound. For example each pair contains a needle of capacity \(4\pi a\); as the pairs are translated far apart the capacity of their union is at least arbitrarily close to the sum of the capacities of one chosen needle per pair, by the positive equilibrium-measure energy trial. Direct substitution of a capacitary radius into a distance-denominator row would fail already for a single pair.

**What worked.** The exact line potential distinguishes two thin strands with a small absolute gap from two closely spaced solid balls. **Where it stops.** This example still uses small capacity for each individual cluster.

## Experiment 4. Polynomially thin single rods with both length and capacity unbounded

Scale space by \(k\) so that the wave number becomes one. Suppose the entire true solid \(K\) lies in a prolate spheroid \(B\) with dimensionless focal half-length \(L\ge1\) and minor semiaxis \(b>0\). The explicit sufficient condition
\[
          T=\operatorname{arsinh}(L/b)\ \ge\ 4096\log(2+L)
\]
ensures uniqueness against every sound-soft rival. This is polynomial thinning as \(L\to\infty\). The solid can be the full connected prolate or arbitrary smooth contents. In the equality case even the full prolate has capacitary radius \(L/T\to\infty\); thus neither its physical size nor its total dimensionless capacity is bounded.

Put \(p=p_B\), and use in Experiment 1 the cutoff \(\chi=\eta(p)\) from Experiment 2. Monotonicity of equilibrium potentials gives \(p_K\le p\). For \(0<t<1\), the level \(p=t\) is a confocal spheroid with major and minor semiaxes
\[
                A_t=L\coth(tT),\qquad B_t=L\operatorname{csch}(tT).
\]
Here are the derivative and measure details. In prolate coordinates \(z=L\xi u,\ \rho=L\sqrt{\xi^2-1}\sqrt{1-u^2}\), \(-1\le u\le1\), with azimuth \(\theta\), integrating the focal line potential yields \(p=(2T)^{-1}\log((\xi+1)/(\xi-1))\) in the exterior. The area element of the level is \(B_t\sqrt{A_t^2(1-u^2)+B_t^2 u^2}\,du\,d\theta\le A_t B_t\,du\,d\theta\). The length scale of \(\xi\) is \(L\sqrt{(\xi^2-u^2)/(\xi^2-1)}\); multiplying the area element by the gradient magnitude gives exactly
\[
                 |\nabla p|\,dS=(L/T)\,du\,d\theta .
\]
Thus the projected equilibrium flux has constant density along the axial coordinate \(z=A_t u\). For any \(x\), replacing the distance in the kernel by \(|z-x_3|\) yields
\[
 \begin{split}
 (4\pi)^{-1}\int_{p=t}\frac{|\nabla p|\,dS}{1+|x-y|}
     &\le \frac L{TA_t}\log(1+A_t),\\
 (4\pi)^{-1}\int_{p=t}\frac{dS}{1+|x-y|}
     &\le B_t\log(1+A_t).
 \end{split}
\]
The centered interval of length \(2A_t\) maximizes the one-dimensional integral. On the transition range \(1/4<t<1/2\) write \(A=A_{1/4}\le2L,\ B_*=B_{1/4}\le3Le^{-T/4}\). Coarea, \(\Delta\chi=\eta''(p)|\nabla p|^2\) and \(\int|\eta''|\le16,\ \int\eta'=1\) bound the first two contributions to \(\mathcal T_1\) by \(64\log(1+2L)/T\) and \(12B_*\log(1+2L)\).

For the Newton-volume term, the support lies in the cylinder of half-length \(A\) and radius \(B_*\). The maximum of its Newton integral occurs when the axial interval and each transverse disk are centered relative to \(x\), by one- and two-dimensional radial rearrangement. In the resulting integral use \(1/|x-y|\le1/|y_\perp|\) for \(|y_3|\le B_*\), and \(1/|x-y|\le1/|y_3|\) outside this central slab. After dividing by \(4\pi\) the bound is \(B_*^2(1+\tfrac12\log(A/B_*))\). Since \(A/B_*=\cosh(T/4)\), this is at most \(9L^2e^{-T/2}(1+T/8)\). We have proved
\[
 \mathcal T_1(\chi)\le
 \frac{64\log(1+2L)}T+36Le^{-T/4}\log(1+2L)
             +9L^2e^{-T/2}(1+T/8)<1/8.
\]
For the last inequality, \(\log(1+2L)\le2\log(2+L)\) gives \(1/32\) for the first term. The second is at most \(72(2+L)^{-1022}\). In the third, \((1+T/8)e^{-T/2}\le e^{-3T/8}\) and hence the term is at most \(9(2+L)^{-1534}\). Also \(B_*<1\).

Invert the single continuous trace equation to get \(\|f\|_\infty\le8/7\). Outside the confocal ellipsoid \(L_{1/2}=\{p\ge1/2\}\) the scattered field has magnitude at most \((8/7)(1/2+1/8)=5/7\). Its exterior is connected, so every discrepancy is contained in \(L_{1/2}\). This ellipsoid has transverse half-width \(B_{1/2}\le B_*<1\). The slab Poincaré inequality in a transverse coordinate gives \(\lambda_1^D\ge(\pi/(2B_{1/2}))^2>1\) on each discrepancy, impossible for the physical wave. This completes the proof.

**What worked.** The truncated Newton kernel sees an axial logarithm of length rather than the total energy of the long rod. The enclosing prolate's uniform axial flux density divides that logarithm by \(\operatorname{arsinh}(L/b)\), and its tiny transverse width excludes discrepancies. **Where it stops.** The estimate retains the absolute longitudinal logarithm even for a fixed positive transverse radius. It gives no length-independent theorem at fixed thickness, and the displayed power is a deliberately coarse sufficient one.

## Experiment 5. One intrinsic test eliminates the partition and all clearance assumptions

Let \(K\) be any actual compact admissible three-dimensional sound-soft solid, with Newton equilibrium measure \(\mu_K\) normalized by \(\mu_K(K)=\operatorname{cap}(K)\). Define the dimensionless number
\[
 h_k(K)=\sup_x\int\frac{k}{4\pi(1+k|x-y|)}\,d\mu_K(y).
\]
If \(h_k(K)\le1/2048\), then one plane wave of wave number \(k\), in any direction, determines \(K\) among **all** admissible sound-soft rivals. No cluster decomposition or global diameter, capacity, volume or component-count bound enters the theorem. In particular, the separate static row \(H_0\) from Experiment 2 can be dropped altogether.

Scale to \(k=1\), write \(N(x)=1/(4\pi|x|)\), \(J(x)=1/(4\pi(1+|x|))\), \(p=N*\mu_K\), and \(h=\|J*\mu_K\|_\infty\). Direct radial differentiation gives \(J=N*\rho\) with the positive unit-mass density \(\rho(r)=2/(4\pi r(1+r)^3)\); there is no point mass at zero since \(J\) is bounded there with bounded radial derivative. Therefore \(h=\|\rho*p\|_\infty\).

For \(0<t<1\) a regular value of \(p\), the measure \(\nu_t=-\Delta\min(p,t)\) is \(|\nabla p|\,dS\) on \(\{p=t\}\), by Green's identity on its exterior side. Its Newton potential is precisely \(\min(p,t)\) because both vanish at infinity. Positivity now yields
\[
           J*\nu_t=\rho*\min(p,t)\le \rho*p=J*\mu_K .
\]
Only regular values in the smooth free range \(1/4<t<1/2\) are needed. The other levels have parameter measure zero by Sard, so coarea gives, for the cutoff \(\chi=\eta(p)\) of Experiment 2,
\[
                  J*|\Delta\chi|\le16h,\qquad
                  J*|\nabla\chi|^2\le8h .
\]
Indeed their level weights are \(|\eta''(t)|\) and \(|\eta'(t)|^2\), respectively. Derivatives are supported away from the obstacle where \(p\) is smooth, and the cutoff is smooth and identically one in a neighborhood of \(K\).

Let \(H=\mathbf1_{\{p\ge1/4\}}\) and \(N_{\rm near}=\mathbf1_{\{|x|\le1\}}N\). On \(|x|\ge1\), \(N(x)\le2J(x)\), so \(p\le N_{\rm near}*\mu_K+2h\). If \(h\le1/16\), it follows that \(H\le 8N_{\rm near}*\mu_K\). The radial Newton integral gives
\[
 N*N_{\rm near}(r)=
 \begin{cases}(1-r/2)/(4\pi),&0\le r\le1,\\
               1/(8\pi r),&r\ge1 .
 \end{cases}
\]
This is bounded by \(2J\), hence \(N*H\le16h\). Since \(J\le N\), weighted Cauchy–Schwarz also gives \(J*|\nabla\chi|\le\sqrt{128}\,h\). The global radiating correction estimate from Experiment 1 becomes
\[
        \mathcal T_1(\chi)\le(4\cdot16+12\sqrt{128}+16)h
                    <216h <1/8 .
\]
It applies to the exact boundary trace equation on the Banach space \(C(\partial K;\mathbb C)\). Only positivity and local integrability of the known kernels and the static \(C^0\) Dirichlet maximum principle entered the operator norm. The distributional charge of a merely continuous trace may have unbounded variation. It is handled as \(-\Delta V[f]\), without ever bounding its variation or solving an equation in a space of finite measures. For each fixed admissible smooth wall the harmonic extensions exist and are continuous, interior and exterior. Approximate continuous traces by smooth traces in the uniform norm; \(V[f_n]\to V[f]\) uniformly by the maximum principle, \(-\Delta V[f_n]\to-\Delta V[f]\) in distributions, and the dynamic corrections converge uniformly by the established operator bound. The distributional identity with the outgoing potential follows by continuity of convolution on fixed compactly supported distributions, or directly from the cutoff integration by parts. Only the positive geometric equilibrium measure enters the hypothesis, so no uniform smoothness of varying geometries or of their surface charge densities is required.

We obtain \(\|f\|_\infty\le8/7\), and the total scattered modulus is at most \(5/7\) outside \(L=\{p\ge1/2\}\). Its open exterior is connected by the harmonic minimum principle, as in Experiment 2, even if \(1/2\) is a critical level. Thus every discrepancy is confined to \(L\). For any bounded measurable set \(L\) and any \(u\in\dot H^1(\mathbb R^3)\),
\[
       \int_L |u|^2\le \|N*\mathbf1_L\|_\infty
                                    \int_{\mathbb R^3}|\nabla u|^2 .
\]
To prove this, use the Schur test on the symmetric positive kernel \(N(x-y)\) restricted to \(L\times L\). For \(g\in L^2(L)\) it gives \(\|\nabla N*(g\mathbf1_L)\|_2^2\le\|N*\mathbf1_L\|_\infty\|g\|_2^2\). Duality against \(\nabla u\) proves the inequality. Here \(\|N*\mathbf1_L\|_\infty\le16h<1\), excluding a nonzero Dirichlet discrepancy mode at frequency one by its energy identity. This proves the theorem.

The scalar is monotone under harmonic upper barriers. If \(\mu\ge0\) is compactly supported and \(p\le N*\mu\), then \(h\le\|J*\mu\|_\infty\) by convolution with \(\rho\). For a cover by compact smooth sets \(K_i\), the positive superharmonic sum \(\sum_i p_i\) dominates \(p_K\) by the minimum principle. Thus it suffices to bound the potential of \(\sum_i\mu_{K_i}\) against the truncated kernel. In physical units this is at most \(\sup_x\sum_i k a_i/(1+k\operatorname{dist}(x,K_i))\), which is at most \(2H_k\) by the nearest-point argument. The covering sets may overlap or touch and need not partition the actual solid. In particular \(H_k\le1/4096\) alone suffices.

**What worked.** The truncated Newton kernel is itself a Newton potential of a positive density. Equilibrium level charges can therefore be controlled by one smoothed potential, and the same number controls the Newton potential of all available discrepancy volume. **Where it stops.** The estimate is a sufficient smallness test on the true geometry; no bound here computes it from the measured column alone.

## Experiment 6. The actual power threshold of the Yukawa comparison on long prolates

In the dimensionless units of Experiment 4, let \(b=L^{-M}\) for a fixed \(M>2\). **Every admissible sound-soft obstacle inside the corresponding prolate is determined by one wave for all sufficiently large \(L\)**. The threshold in \(L\) may depend on \(M\), and the direction is arbitrary. In physical units use dimensionless focal half-length \(kL_{\mathrm{phys}}\) and minor semiaxis \(kb_{\mathrm{phys}}\). The comparison also covers smaller minor semiaxes by inclusion.

We use the positive Yukawa comparison and its pointwise improvement. Write \(N=1/(4\pi r)\), \(Y_m=e^{-mr}N\), \(p=N*\mu_K\), \(h_m(x)=(N-Y_m)*\mu_K(x)\), \(H_m=\|h_m\|_\infty\) and \(A_m=1+m^{-2}\). The sufficient condition is \(3A_m H_m<1\). To verify it briefly, the bounded static Yukawa extension of trace \(f\) obeys \(|V[f]|\le\|f\|_\infty (p-h_m)/(1-H_m)\) by comparison at the wall, and its outgoing correction to the Yukawa potential obeys \(|(1+m^2)G*V[f]|\le\|f\|_\infty A_m h_m/(1-H_m)\) by \(|G|=N\) and \(m^2N*Y_m=N-Y_m\). Inverting the boundary system therefore gives
\[
                |w(x)|\le\frac{p(x)+(A_m-1)H_m}
                                {1-(1+A_m)H_m}.
\]
Choose \(A_m H_m<t<1-2A_mH_m\); the scattered modulus is less than one outside the level \(p\ge t\), whose exterior is connected. On this level \(Y_m*\mu_K\ge t-H_m\), so \(N*\mathbf1_{\{p\ge t\}}\le H_m/(m^2(t-H_m))<1\). The Newton Schur estimate eliminates every discrepancy. For a subset \(K\) of the prolate, \(H_m(K)\le H_m(\mathrm{prolate})\) since \(h_m=m^2Y_m*p\) is a positive average of its monotone equilibrium potential. [Positive Yukawa comparison](soft-yukawa-comparison.md)

For the full prolate let \(A=(L^2+b^2)^{1/2}\) be its major semiaxis. Its equilibrium flux measure is \((L/T)\,du\,d\theta\), \(z=Au\), by Experiment 4 at \(p=1\). The kernel \((1-e^{-mr})/r\) is radially decreasing. Bounding the distance below by its axial separation gives, for \(mA\ge1\),
\[
 H_m\le \frac{L}{AT}\int_0^A\frac{1-e^{-ms}}s\,ds
              \le\frac{L}{AT}(1+\log(mA)).
\]
Conversely, evaluating at the origin and using \(|y|\le b+A|u|\) on the prolate wall gives \(H_m\ge [L/(AT)]\int_b^{A+b}(1-e^{-ms})\,ds/s\). For fixed \(m\) and \(b\le1\) this lower integral is \(\log A+O_m(1)\) as \(A\to\infty\). Thus at \(b=L^{-M}\), \(H_m\to1/(M+1)\), because \(T=\operatorname{arsinh}(L/b)\sim(M+1)\log L\) and \(A/L\to1\). Select a fixed \(m>0\) large enough that \(3(1+m^{-2})<M+1\). The sufficient condition holds for large \(L\), proving the asserted power range.

For comparison the original intrinsic scalar \(h_1\) itself is bracketed exactly by
\[
 \frac{L}{AT}\log\!\left(1+\frac{A}{1+b}\right)
       \ \le h_1\le\frac{L}{AT}\log(1+A).
\]
The upper bound again uses the axial difference and the lower uses distance at the center. Thus a fixed positive \(b\) gives \(h_1\to1\), no matter how small that fixed cross-section is. When \(M\le2\), the fixed-\(m\) sufficient comparison \(3A_mH_m<1\) cannot hold asymptotically for \(b=L^{-M}\). This is an obstruction to that comparison and does not establish failure of uniqueness at those powers.

**What worked.** The explicit axial flux identifies the exact logarithmic growth of both smoothed potentials, and separating the Yukawa decay scale from the physical wave number improves the admissible powers. **Where it stops.** This estimate does not cover a fixed three-dimensional thickness while the length grows without bound.
