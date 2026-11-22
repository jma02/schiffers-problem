# One-wave uniqueness for sound-soft obstacles of small capacity

Use one incident plane wave \(I=e^{ikd\cdot x}\), \(k>0\), and its complete complex far field. A rival may have arbitrary diameter, position and component count. Write \(D\) for the true obstacle, \(E=\mathbb R^N\setminus\overline D\) for its exterior and \(w=u^s_D\) for its outgoing scattered field.

**Theorem.** In every dimension \(N\ge2\), for every fixed enclosing radius \(R>0\) and every \(k>0\), there is \(\gamma(N,k,R)>0\) such that each admissible sound-soft \(D\subset B_R\) whose relative \(H^1\) capacity is smaller than \(\gamma\) is uniquely determined among all admissible sound-soft obstacles. The same \(\gamma\) works for every incident direction and every shape in \(B_R\). In particular, in three dimensions, any prescribed finite-length smooth embedded space curve, including a line segment or a knot of arbitrarily large diameter, has a tube thin enough that **every** admissible obstacle inside it is uniquely determined among unrestricted rivals.

There is also an explicit sufficient test, for \(N\ge3\), involving only the scattered field of the candidate. Write \(\omega_N=|B_1|\), \(\nu=N/2-1\), and \(j_{\nu,1}\) for the first positive zero of \(J_\nu\). Then
\[
 {\cal E}(D)=\int_{E\cap\{|w|<1\}}|\nabla|w||^2\,dx
 \ \le\ (N-2)N\omega_N
       \left(2^{1/N}\frac{j_{\nu,1}}k\right)^{N-2}
 \quad\Longrightarrow\quad D\text{ is uniquely determined}.
\]
In three dimensions the right-hand side is \(4\pi^2 2^{1/3}/k\). This sufficient inequality uses the field for the proposed candidate in its physical exterior, without any competing obstacle's field.

For the narrower question about a second *enclosing* wall there is a larger threshold. Set \(V_k=2\omega_N(j_{\nu,1}/k)^N\). If
\[
 {\cal E}(D)\le (N-2)N\omega_N
       \left(\frac{|D|+V_k}{\omega_N}\right)^{(N-2)/N},
\]
then every rival lies inside \(D\). In particular this excludes all larger nested rivals at arbitrary frequency.

## Experiment 1. Fill the unbounded common exterior using the scattered amplitude

Suppose \(D'\) has equal data, let \(G\) be the unbounded component of the intersection of the two exteriors and put \(H=\mathbb R^N\setminus G\). This compact set contains both obstacle closures and all bounded pockets behind their union. Rellich and unique continuation equate both total fields throughout \(G\). Their respective boundary conditions, continuity from the exterior and \(|I|=1\) imply \(|w|=1\) on \(\partial G\), with traces taken from \(G\). Every such boundary point is on at least one true or rival wall.

For \(N\ge3\) use the Newtonian capacity normalized by \(\operatorname{cap}(B_s)=(N-2)N\omega_Ns^{N-2}\), defined by minimizing the Dirichlet integral of compactly supported smooth functions at least one near the set. Then
\[
                         \operatorname{cap}(H)\le {\cal E}(D).
\]
Indeed assign the value one on \(H\) and \(\min(1,(1+\delta)|w|)\) on \(G\), for \(\delta>0\). This assignment is one on an open neighborhood of the whole compact \(H\). Continuity of the trace from \(G\) proves this even at rough contacts of the two walls. Its gradient squared integral is at most \((1+\delta)^2 {\cal E}(D)\). The amplitude has finite exterior Dirichlet energy since the differentiated outgoing expansion gives \(|\nabla |w||\le|\nabla(e^{-ik|x|}w)|=O(|x|^{-(N+1)/2})\) almost everywhere near infinity. Multiply the test by a smooth cutoff on \(B_{2T}\) equal to one on \(B_T\) with gradient \(O(1/T)\). Its extra squared-gradient term is \(O(1/T)\), using \(|w|=O(|x|^{-(N-1)/2})\); the cross term tends to zero by Cauchy–Schwarz. Mollifying away from infinity preserves the value one on a smaller neighborhood of \(H\). Send \(T\to\infty\), then \(\delta\downarrow0\).

If the obstacles differ, at least one exterior contains a bounded discrepancy component \(C\subset H\) where both real projections of its total field are independent Dirichlet eigenfunctions at \(k^2\). Independence follows from the pure plane-wave asymptotics and continuation. The simplicity and positivity of the ground state make each nonzero real projection sign-changing. Its positive and negative nodal sets both have volume at least \(\omega_N(j_{\nu,1}/k)^N\) by Faber–Krahn. The combined bound for \(C\) is strict, since equality would make the two open sign sets equal to two balls up to measure zero, whose closures cannot cover a connected open \(C\) meeting both interiors. The continuity and \(H_0^1\)-truncations needed when \(C\) has rough boundary are detailed in the scratchpad experiment on real and imaginary parts, \(\mathrm{phase.md}\). Thus \(|H|>2\omega_N(j_{\nu,1}/k)^N\). The isocapacitary inequality states that a ball minimizes capacity for the prescribed volume. Applying it to \(H\) proves the explicit criterion. [Isocapacitary inequality](https://ems.press/journals/rmi/articles/17452)

If \(D'\not\subset D\), an open subset of \(D'\) lies in \(E\) by regular openness. Any point of that subset lies in a discrepancy component of \(E\setminus\overline G\). Thus we can choose \(C\) disjoint from \(D\), and \(H\) contains both. This improves \(|H|>V_k\) to \(|H|>|D|+V_k\) and proves the one-sided version.

**What worked.** Clipping the scattered amplitude uses its constant boundary modulus on the *entire* outer boundary of the union, including exposed rival patches; filling the union's holes cannot increase the test's Dirichlet energy. **Limitation.** The integral involves the field in the exterior of a candidate, and the displayed estimate alone gives no way to evaluate it directly from finitely sampled observations.

## Experiment 2. A uniform estimate at any fixed \(kR\)

Take \(S=R+4/k\), set \(B=B_S\), and define the relative capacity by the infimum of \(\int_B|\nabla\psi|^2\) over smooth functions compactly supported in \(B\) and at least one on an open neighborhood of \(\overline D\). The capacity has the same infimum using real \(H^1_0(B)\) cutoffs equal to one there and in \([0,1]\), by truncation and approximation. Poincaré bounds their full \(H^1\) norm by a fixed multiple of the square root of their energy.

For \(N\ge3\) one may use ordinary whole-space Newtonian capacity in the smallness hypothesis. To see this, multiply a whole-space trial cutoff by a fixed smooth cutoff supported in \(B\) and identically one near \(\overline B_R\). On the support of its gradient, Hölder and the homogeneous Sobolev inequality bound the trial cutoff's \(L^2\) norm by a constant times its global gradient norm. The resulting relative capacity is at most a fixed multiple of the Newtonian capacity.

Extend \(w\) inside \(D\) by \(-I\), giving an \(H^1(B)\) function because the wall traces agree. The following estimate holds uniformly for sufficiently small relative capacity:
\[
   \|w\|_{H^1(B)} \ \le\ C(N,k,R)\sqrt{\operatorname{cap}_B(\overline D)}. \tag{1}
\]
For details use \(V_D=\{\phi\in H^1(B):\phi=0\ \text{a.e. in }D\}\) and
\[
 A(v,\phi)=\int_B(\nabla v\cdot\nabla\bar\phi-k^2v\bar\phi)
           -\langle T(v|_{\partial B}),\phi|_{\partial B}\rangle ,
\]
where \(T\) is the exact outgoing DtN map on the sphere. This is a bounded form. The real parts of the spherical DtN multipliers are bounded above by a constant because their large-degree leading term is \(-\ell/S+O(1)\). Thus
\(\Re A(v,v)\ge\|\nabla v\|_2^2-k^2\|v\|_2^2-C\|v\|_{L^2(\partial B)}^2\). The multipliers follow by differentiating \(r^{-\nu}H_{\ell+\nu}^{(1)}(kr)\). [Fixed-argument Bessel asymptotics](https://dlmf.nist.gov/10.19)

There are constants \(C,\varepsilon>0\) such that all such \(V_D\) with \(\operatorname{cap}_B(\overline D)<\varepsilon\) satisfy \(\|v\|_{H^1(B)}\le C\sup_{\|\phi\|_{H^1}=1,\,\phi\in V_D}|A(v,\phi)|\) for \(v\in V_D\). Otherwise take normalized counterexamples \(v_j\), residuals tending to zero and capacities tending to zero. Extract a weak \(H^1\) limit \(v\) and strong \(L^2\) limits in the ball and on the sphere. Choose near-minimizing cutoffs \(\psi_j\) above. For each smooth \(\phi\) on the closed ball the functions \((1-\psi_j)\phi\in V_{D_j}\) converge strongly to \(\phi\) in \(H^1(B)\), independently of how the sets \(D_j\) move. Consequently \(A(v,\phi)=0\) for every \(\phi\in H^1(B)\). Attaching the outgoing solution outside the sphere gives an entire outgoing Helmholtz field, hence zero. The displayed real-form inequality and residual tested against \(v_j\) then force \(\|\nabla v_j\|_2\to0\), contradicting normalization.

The lift \(b=-\psi I\) has \(H^1(B)\) norm at most \(C\sqrt{\operatorname{cap}_B(\overline D)}\), uniformly in \(d\), after choosing a cutoff within twice the infimum. Now \(w-b\in V_D\), \(A(w,\phi)=0\) for \(\phi\in V_D\) by the exterior weak equation, and the uniform estimate proves (1).

Choose a radial cutoff zero on \(B_R\), equal to one outside \(B_{R+1/k}\). Applying the outgoing Green formula to its product with \(w\) shows that
\[
  \sup_{|x|\ge R+2/k}|w(x)|\le C(N,k,R)\|w\|_{H^1(B)} .
\]
Indeed the source is supported in the cutoff annulus and consists of a bounded multiple of \(w\) and bounded multiples of its first derivatives. The outgoing free kernel is uniformly bounded at separations at least \(1/k\), by its large-distance asymptotics.

For sufficiently small capacity the displayed supremum is less than one. Both obstacles then lie strictly in \(B_{R+2/k}\), since a rival reaching farther would have a farthest boundary point approachable from \(G\) along its outward radial ray, where \(|w|=1\). Consequently \(H\subset B_{R+2/k}\). Choose a smooth cutoff \(\eta\) equal to one on this ball and compactly supported in \(B\). Put \(f=1\) on \(H\) and \(f=\min(1,2|\eta w|)\) on \(G\). As in Experiment 1 this is one in a neighborhood of the rough \(\partial G\), so \(f\in H^1_0(B)\). Now
\[
 |H|\le\|f\|_{L^2(B)}^2
 \le \lambda_1(B)^{-1}\|\nabla f\|_{L^2(B)}^2
 \le C(N,k,R)\|w\|_{H^1(B)}^2
 \le C'(N,k,R)\operatorname{cap}_B(\overline D).
\]
This contradicts the discrepancy lower bound for \(D\ne D'\) when the capacity is sufficiently small. The proof applies also in dimension two, where whole-space Newtonian capacity would be inappropriate.

**What worked.** Geometry and direction disappear from the small-capacity forward estimate after replacing each test by its product with a capacitary cutoff. The distant-field estimate provides a common enclosure without placing any prior restriction on the rival. **Limitation.** The compactness proof gives no explicit numerical threshold \(\gamma(N,k,R)\). In particular it does not show uniformity as \(R\to\infty\).

## Experiment 3. Obstacles much longer than a wavelength

Take any fixed smooth compact embedded curve \(K\subset\mathbb R^3\), possibly with endpoints. For sufficiently small \(t\), its tube has volume \(O_K(t^2)\). On a small tube consider a cutoff equal to one for \(\operatorname{dist}(x,K)\le\epsilon\), zero for distance at least \(\sqrt\epsilon\), and linear in \(\log\operatorname{dist}(x,K)\) in between (rescale lengths once to use dimensionless parameters). Each dyadic annulus \(\{t<\operatorname{dist}<2t\}\) contributes at most \(C_K/|\log\epsilon|^2\) to its energy by the tube volume bound and almost-everywhere Lipschitz derivative bound. There are \(O(|\log\epsilon|)\) annuli. Hence the relative capacities of the shrinking tubes are \(O_K(1/|\log\epsilon|)\to0\). A slightly larger inner cutoff radius supplies a neighborhood of the closed tube, and arbitrary admissible obstacles in it are covered by capacity monotonicity. This proves the geometric instance in the theorem. The same proof applies to any fixed compact set with tube-volume bound \(O(t^2)\) in its ambient dimension.

**What worked.** The example permits arbitrarily large \(k\,\operatorname{diam}(D)\) and imposes no topology, curvature, parametrization, or diameter constraint on the other obstacle. **Limitation.** A fixed codimension-one surface has positive capacity and its thinning is outside this particular argument.
