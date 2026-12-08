# Which way can a large hidden pressure peak point?

Fix the same physical traveling plane \(p=e^{ikd\cdot x}\) used for the measured far field. Let \(C\) be a bounded chamber of the total field \(U\) of one candidate with one-sided \(C^2\) walls, \(B\) a smooth bounded reporting region whose boundary is in the known native fluid, \(P=C\cap B\), and \(f=\mathbf1_C U|_{\partial B}\). The assignment on the reporting surface can be proposed and tested. Instead one can take the entire native fluid in \(B\) with its full measured trace. The native zeros inside the reporting region are unobserved.

Suppose \(\lambda_2(P)\ge\ell>k^2\). It suffices that \(\lambda_2(B)\ge\ell\). There is at most one hidden low mode in \(P\). At every point where the pressure is large enough to exceed the bound below, all such values are close to **one ray** in the complex plane. If the nonzero rim values lie in a known closed sector \(K\) of opening strictly less than \(\pi\), one of the following holds.

* All the hidden pressures belong to \(K\).
* The first Dirichlet eigenvalue of \(P\) is strictly below \(k^2\). There is one unit vector \(\zeta\in-K\) such that at **every** \(x\in P\)
  \[
    \operatorname{dist}(U(x),\mathbb R_+\zeta)\le E(x),\qquad
    E(x)=\inf_{s>0} e^{k^2s}\left[
      H(x)+\frac{k^2\|H\|_{L^2(B)}\sqrt{K_B(2s;x,x)}}{\ell-k^2}\right].       \tag{1}
  \]
  Here \(H\) is the ordinary harmonic extension of \(|f|\) to the empty reporting region, \(K_B\) its Dirichlet heat kernel, and \(\mathbb R_+=[0,\infty)\).

For the sector statement assume each component of \(P\) meets an open assigned rim patch with nonzero trace in its boundary. For a connected chamber that reaches outside \(B\), take a path from any component to the outside; at its first exit the chamber contains a whole neighborhood of the exit point. A chamber wholly inside \(B\) already needs three modes at or below \(k^2\), by the two independent traveling-wave quadratures and the simple positive ground state. When the rim spans the whole target plane, (1) still holds for some unrestricted ray if there is one low mode; otherwise \(|U|\le E\). These statements permit multiple components of the solid and of the cut chamber.

## The direction of the ground mode

Let \(A\) be the positive Dirichlet Laplacian of \(P\) and let \(h\) be the ordinary harmonic function with the same weak boundary values in \(P\) as \(U\). Equivalently \(h-U\in H^1_0(P)\) and \(\int_P\nabla h\cdot\nabla\overline v=0\) for all \(v\in H^1_0(P)\). At every clock angle the real projection of \(h\) is bounded above by the empty-region harmonic lift of the positive part of that projection of \(f\). In particular \(|h|\le H\), and \(h\) takes values in \(K\) if \(f\) does. This is the weak harmonic maximum principle. To handle rough chamber frontiers compare with the native continuous field, which is zero there: the positive excess of that field over its empty-region majorant is in \(H^1_0(P)\) by truncation above positive levels. Adding \(h-U\in H^1_0(P)\) preserves the admissibility of the positive-part test. [Trace and heat-kernel bounds for chamber projections](318-hidden-loops.md)

Put \(v=U-h\). In \(P\) it satisfies \((A-k^2)v=k^2h\). If \(\lambda=\lambda_1(P)<\ell\), its eigenfunction \(\phi\) is simple, nonnegative, of unit \(L^2\) norm and strictly positive on the supporting component. With \(\langle h,\phi\rangle=\int_P h\phi\), write \(v=c\phi+w\), \(w\perp\phi\). Then
\[
 (\lambda-k^2)c=k^2\langle h,\phi\rangle,\qquad
 \|w\|_2\le k^2\|H\|_2/(\ell-k^2).                                      \tag{2}
\]
When \(f\) lies in the pointed sector, its projection on the central direction is nonnegative on the rim and strictly positive on a patch of the supporting component. Its harmonic continuation is strictly positive there and in that component. The number \(\langle h,\phi\rangle\) is therefore a nonzero member of \(K\). At \(\lambda=k^2\) this contradicts the first identity. If \(\lambda>k^2\), the subcritical maximum principle for each supporting half-plane gives \(U\in K\). If \(\lambda<k^2\), then \(c/|c|\in-K\). Without the sector hypothesis, exact resonance allows a free \(c\), while the same estimate for \(w\) holds. When there is no eigenvalue below \(\ell\), take \(c\phi=0\).

For every \(s>0\) variation of constants gives the pointwise identity
\[
 U=h+e^{(k^2-\lambda)s}c\phi+
       e^{k^2s}e^{-sA}w + k^2\int_0^s e^{k^2t} e^{-tA}h\,dt .
\]
The second term takes values on the single ray through \(c\). The absolute value of the sum of the first and last terms is at most \(e^{k^2s}H(x)\), by positivity of the killed heat flow and \(e^{-tA}H\le H\). The heat row norm in the other term is at most \(\sqrt{K_B(2s;x,x)}\), by Dirichlet domain monotonicity. This proves (1). For the unrestricted case \(c=0\), any ray may be used. All quantities on the right of (1) are determined by the assigned rim trace and the empty region. Only the true coefficients *along* the ray remain unknown. For a particular unit target normal \(n\), the projected error obeys the same one-sided upper bound with \(H(x)\) replaced by the lift of \((\Re(\bar n f))_+\) at \(x\), and \(\|H\|_2\) by the norm of the lift of \(|\Re(\bar n f)|\). This follows by applying the three term estimates after real projection at the same \(s\).

## Testing a last rival

Known pressure samples in \(P\) from the assigned collar or another observed patch restrict the ray. Any sample with \(|U(x)|>E(x)\) restricts \(\arg\zeta\) to the closed angular interval about \(\arg U(x)\) of half-width \(\arcsin(E(x)/|U(x)|)\). Intersect all the intervals and, in the second case, the antipodal rim sector. A known value outside \(K\) rules out the first case. An empty intersection rules out the second. Where a winding loop of floor \(r\) is required, its phase relative to the prescribed incident plane takes the value \(\pi\) somewhere, with \(U(x)=-a p(x)\), \(a\ge r\). At a proposed hidden location the first case requires \(-p(x)\in K\); in the second case \(r\,\operatorname{dist}(-p(x),\mathbb R_+\zeta)\le E(x)\). The known factor \(p(x)\) locates the admissible return along the incident axis. A return anywhere in the measured exterior must also be considered. [Winding and the opposed return](317-scattered-peak.md)

The test has an amplitude-independent consequence. A nonzero chamber trace on a single **ray** on all its assigned patches is impossible with \(\lambda_2(P)>k^2\). Rotate the ray to be real and positive. The imaginary quadrature then lies in \(H^1_0(P)\), is nontrivial by traveling-wave continuation in the connected native exterior, and must be an eigenfunction at \(k^2\). With only one available mode it would be a ground state. The nonnegative real rim data contradict ground-state compatibility in (2). More generally each connected component of the cut with such a nonzero one-ray trace costs at least two Dirichlet modes through \(k^2\), whenever the two quadratures are independent there. This uses the Dirichlet spectrum of the **cut** and does not require a whole chamber inside the reporting region. For disjoint cut pieces their two-mode costs add. The same count works at any size: for any \(\ell>k^2\), every disjoint cut that violates both alternatives of the sector test with this \(\ell\) has at least two eigenvalues strictly below \(\ell\).

At the second disk resonance the one-ray exclusion fails already for the local wall equation. For \(k=1,\ b=j_{1,1}\) the independent real and imaginary parts of
\[
       U(r,\theta)=J_0(r)/J_0(b)+iJ_1(r)\cos\theta
\]
solve the regular Helmholtz equation in \(B_b\) and its rim value is identically one. Small circles about the interior points \(r=j_{0,1},\ \theta=\pi/2,3\pi/2\) have nonzero winding, as the two gradients there are independent. This is local boundary data. It does not establish a physical scattering rival. In the actual problem arbitrary assigned rim values can surround the origin, and the known exterior can contain the required return. These remain obstacles to ruling out every isolated pair.
