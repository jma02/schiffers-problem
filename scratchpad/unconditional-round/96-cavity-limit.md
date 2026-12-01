# What an exact one-plane return would require of a closing passage

Let \(K\Subset O^\circ\) be smooth sound-soft solids with connected exteriors in \(\mathbb R^n\), \(n\ge2\), and let \(C=O^\circ\setminus K\). Fix the incident plane \(e^{ikd\cdot x}\), with \(0<k_-\le k\le k_+\). At an exact far-field match, \(U=U_K|_C\) has zero trace on both walls. Its real and imaginary parts are independent real Dirichlet eigenfunctions at \(k^2\). A real linear dependence on an open subset would continue through the connected exterior of \(K\) and contradict the traveling plane at infinity. On the complete outer wall their conormals are the two physical quadratures of \(q_O=\partial_\nu U_O\), where \(\nu\) points out of \(O\). The cap, passage and clearance tests below apply independently.

## A capacity bound uniform over all outer and inner shapes

Let \(B\) be a ball of radius \(R\) containing the solids, \(\Lambda=k_+^2\), \(T=R^2/(2n)\), and \(M=(e\Lambda/(2\pi n))^{n/4}\). Write \(\gamma=\operatorname{cap}_B(S)\) for the relative Dirichlet capacity of any compact cut \(S\Subset B\), using the energy \(\int_B|\nabla p|^2\). For any open \(G\subset B\) and any \(\lambda_i(G)\le\Lambda\), whenever \(2M^2 T\gamma<1\),
\[
 \lambda_i(G)\ \le\ \lambda_i(G\setminus S)\ \le\
 \frac{\lambda_i(G)+M^2(1+2\Lambda T)\gamma}{1-2M^2T\gamma}.             \tag{A}
\]
It therefore costs only \(O(\gamma)\) to cap an arbitrarily short or irregular mouth, uniformly in all other geometry. At a one-plane return, apply (A) to the two equal slots of \(G=C\). If the cut divides the shell into a cavity and an outer part whose ground eigenvalue exceeds the upper endpoint, both levels in this one-sided window must belong to the capped cavity.

For a consequence requiring no mouth at all, assume \(O^\circ\) connected and write \(m=\#\{i:\lambda_i(O^\circ)<k^2\}\). Every strictly buried matching solid satisfies \(m\ge3\) and
\[
 \boxed{\displaystyle \operatorname{cap}_B(K)\ \ge\
       \frac{k^2-\lambda_{m-1}(O^\circ)}{M^2(1+4\Lambda T)}.}           \tag{B}
\]
The earlier room test bounds the square root of capacity using the suprema of room eigenfunctions and their gradients. Here the price is linear in the spectral gap, and its constant requires only the ambient radius, dimension and frequency bound. [Room spectral compression and the earlier capacity price](../../Schiffer_Ansh/scratchpad/eroded-room-schur-capacity.md)

For (A), the equilibrium potential \(0\le p\le1\) equals one quasi-everywhere on \(S\), with \(\int_B|\nabla p|^2=\gamma\). Its equilibrium measure \(-\Delta p\) has mass \(\gamma\). Testing against the torsion function of \(B\), bounded by \(T\), shows \(\int_B p\le T\gamma\). For \(H=-\Delta_G^D\), heat kernel domination by the free Gaussian gives \(\|e^{-tH}\|_{2\to\infty}\le(8\pi t)^{-n/4}\). On the spectral subspace below or at \(\Lambda\), apply this to \(e^{tH}w\) with \(t=n/(4\Lambda)\). For each unit \(w\) there, \(\|w\|_\infty\le M\), \(\|Hw\|_\infty\le\Lambda M\). With \(\chi=1-p\), the energy identity in the next section now gives
\[
 \|\chi w\|_2^2\ge1-2M^2T\gamma,\qquad
 \|\nabla(\chi w)\|_2^2\le\langle Hw,w\rangle+M^2(1+2\Lambda T)\gamma.
\]
The zero extension of \(w\) is in \(H^1_0(B)\), and the bounded product \(\chi w\) vanishes quasi-everywhere on \(S\) and off \(G\), hence lies in \(H^1_0(G\setminus S)\). Min–max proves (A). For (B), the nonpositive shifted spectral subspace on \(C\) projects injectively onto the strictly lower eigenspace on \(O^\circ\) after zero extension. A kernel vector would have to attain zero shifted energy on the orthogonal complement there, be an eigenfunction throughout \(O^\circ\), and vanish on the open interior of \(K\). Unique continuation excludes this. There are at least two threshold modes, independent on each shell component, as well as a strictly lower ground state by its componentwise simplicity. Thus \(m\ge3\) and \(\lambda_{m-1}(C)\ge k^2\). Apply (A) with \(G=O^\circ\), \(S=K\). Rearrangement gives (B); when the denominator in (A) is nonpositive, (B) already follows from \(\gamma\ge(2M^2T)^{-1}\). [Spectral variation under small cuts](https://ems.press/journals/jst/articles/15798)

For \(n\ge3\), (A) and (B) also hold for absolute Newtonian capacity upon replacing \(T\) by \(R^2/[2(n-2)]\). Indeed the global equilibrium potential has this capacity as its total energy and charge. Integrating its Newtonian representation over \(B\) bounds its \(L^1(B)\) norm by the charge times \(\sup_y\int_B[(n-2)|S^{n-1}|\,|x-y|^{n-2}]^{-1}dx=R^2/[2(n-2)]\), attained at the ball center.

## Cutting a passage forces an exponentially close pair of cavity levels

Assume \(C\) lies in a fixed ball, and contains a straight cylindrical passage \((0,L)\times hY\), with lateral Dirichlet wall and fixed \(L>0\) and bounded Lipschitz cross-section \(Y\). The cylinder has an opening at each end. Other routes between its ends are allowed in the first assertion. Write \(\widehat C\) for the shell with the closed central cross-section removed and the Dirichlet condition imposed on both faces. There exist \(A,c,h_0>0\), independent of the shapes beyond the ends, such that for \(h<h_0\) and every ordered Dirichlet eigenvalue \(\lambda_i(C)\le k_+^2\), counting multiplicity,
\[
 0\le \lambda_i(\widehat C)-\lambda_i(C)\le A e^{-cL/h}. \tag{1}
\]
In particular, if the cut disconnects a cavity side \(P_h\) from an outer side \(H_h\), and \(\lambda_1(H_h)>k_+^2+Ae^{-cL/h}\), then a one-plane match requires **at least two eigenvalues of \(P_h\) in \([k^2,k^2+Ae^{-cL/h}]\)**. Vanishing volume of \(H_h\) suffices by Faber–Krahn. A lower bound by any fixed power of \(h\) on consecutive gaps of the capped cavity spectrum in a slightly enlarged frequency-squared band excludes every exact match there for all sufficiently small \(h\), even if the frequency and geometry beyond the ends are retuned. The relevant cavity retains its half of the passage.

To prove (1), let \(v\) be a unit Dirichlet eigenfunction with eigenvalue \(\lambda\le k_+^2\), and take a Lipschitz cutoff \(\eta\) supported within the tube, depending only on the axial coordinate. The exact energy identity and transverse Poincaré inequality give
\[
 (h^{-2}\lambda_1(Y)-k_+^2)\|\eta v\|_2^2
       \le \int |\eta'|^2|v|^2 .                                          \tag{2}
\]
Shrinking an axial interval by \(Mh\) at both ends and tapering linearly in the discarded strips reduces its squared mass by a factor at most \(1/4\), for fixed sufficiently large \(M\). Iteration from the full tube makes its middle-third mass at most \(A e^{-cL/h}\). The enclosing ball bounds the dimension of the spectral subspace below \(k_+^2\) by a fixed number, by domain monotonicity. Expanding in its orthonormal eigenbasis gives the same exponential squared-mass bound there for every unit vector \(w\) in that subspace and for \(-\Delta w\) as well.

Choose a smooth axial cutoff \(\chi\) equal to zero near the cut and one outside the middle third. Multiplication by \(\chi\) decreases the squared norm on each low spectral subspace by at most \(A e^{-cL/h}\). The identity
\[
 \int|\nabla(\chi w)|^2=\operatorname{Re}\langle-\Delta w,\chi^2w\rangle
                          +\int|\nabla\chi|^2|w|^2
\]
changes the uncut energy by at most \(A e^{-cL/h}\), using the middle-third estimates for both factors. The image of the first \(i\) modes under this cutoff is consequently an \(i\)-dimensional trial space in \(H^1_0(\widehat C)\). Min–max proves the upper bound. The zero extension of the cut form domain into the original one proves the lower bound. At an exact return two equal slots of the uncut spectrum force two slots into the stated one-sided window. This argument uses no symmetry or simplicity.

Estimate (2) is the usual decay below transverse cutoff. A related estimate for the *exterior* problem appears in the remote-shield example. Attachment at a cavity mouth can shift eigenvalues at polynomial order, so replacing the capped half-passage by an unmodified limiting cavity would change the test. [Remote shield](66-remote-shield.md) · [Abatangelo, Felli and Terracini, thin-handle spectral shifts](https://doi.org/10.1016/j.jfa.2013.11.019)

## Thin clearance under one outer patch forces exponential physical amplification

Assume that over a fixed-size outer patch one has normal coordinates \(\Phi(y,s)\), \(|y|<L\), \(0\le s<s_0\), directed into \(O\), with uniformly bounded metric, inverse metric and volume distortion. Suppose the strip \(h\le s<s_0\) in this patch lies entirely in \(K\). The fluid and its inner wall for \(s<h\) may otherwise be arbitrary. Use uniform \(C^2\) coordinate charts for the ambient cutoffs below. For a smaller patch \(P=\Phi(\{|y|<L/4\},0)\), every real Dirichlet shell eigenfunction \(v\) with eigenvalue \(k^2\) satisfies
\[
 \int_P|\partial_\nu v|\,dS\ \le\ A e^{-cL/h}\|v\|_{L^2(C)}.            \tag{3}
\]
The constants depend on the fixed charts and band and are independent of the inner boundary. To see this, extend \(v\) by zero into \(K\). A cutoff in the depth variable equal to one near \(s=0\) can be tapered to zero within the solid strip. For tangential cutoffs the one-dimensional Dirichlet Poincaré inequality in \(0<s<h\), metric comparability and the energy identity used in (2) then imply
\[
 (a h^{-2}-k_+^2)\|\eta v\|_2^2\le\int |\nabla\eta|^2|v|^2
\]
for some uniform \(a>0\). Shrinking the tangential radius by \(Mh\) at each step bounds the mass over \(|y|<L/2\) in the strip by \(A e^{-cL/h}\|v\|_2^2\).

For the flux step, extend \(|v|\) by zero outside \(C\). The distribution \((\Delta+k^2)|v|_0\) is a positive measure and dominates \(|\partial_\nu v|\,dS\) on the outer wall. For positivity apply the chain rule to \(f_\epsilon(v)=\sqrt{v^2+\epsilon^2}-\epsilon\) in \(C\). Its value and first derivative vanish on the zero wall, so extension contributes no surface term; the negative part of the resulting expression is bounded by \(k^2\epsilon\). For the domination, where the continuous conormal is nonzero, the sign is constant in a local inward collar, and integration by parts gives surface density \(|\partial_\nu v|\). The remaining wall points contribute zero to the desired lower bound. Test this measure against a nonnegative ambient smooth cutoff equal to one on \(P\), supported over \(|y|<L/2\) in this chart, and tapered to zero at depth less than \(s_0\). Moving \(\Delta+k^2\) to the cutoff and applying the preceding mass estimate proves (3), after renaming \(c\).

At an exact return set \(m_P=\min_\alpha\int_P|\Re(e^{i\alpha}q_O)|\,dS\). This is positive since vanishing Cauchy data on any open outer patch for one real phase would contradict its incident field at infinity. It is uniform for a fixed outer wall and compact parameters by continuous dependence. For varying outer walls use their own \(m_P\), or require a uniform positive lower bound. Applying (3) to both quadratures and all their unit real combinations gives
\[
 \min_\alpha\|\Re(e^{i\alpha}U)\|_{L^2(C)}\ \ge\ A^{-1}m_P e^{cL/h}.  \tag{4}
\]
In three dimensions use the normalization \(u^s=e^{ikr}F/r+O(r^{-2})\). Put \(H=\partial_k(F_K-F_O)\) at the matching wave, holding both obstacles and \(d\) fixed. The exact nested Green identities give
\[
 4\pi H(d)-2ik\!\int_{S^2}H\bar F_O-4\pi |H(-d)|
 =4k\min_\alpha\|\Re(e^{i\alpha}U)\|_{L^2(C)}^2
 \ \ge\ 4k A^{-2}m_P^2 e^{2cL/h}.                                      \tag{5}
\]
The left side is real at the match. Hence a uniformly bounded outer far field and a uniform positive patch moment force an exponentially large frequency slope of the full residual. The derivative is a consequence of the hypothesized collision; the original experiment measures the single-frequency column. [Both nested flux identities](../../Schiffer_Ansh/scratchpad/nested-soft-double-flux.md) · [Earlier qualitative planar amplification](../both-physical-phases-amplify-at-a-buried-pocket.md)

For the fixed analytic outer ball in the closing-passage example, the existing normal-clearance estimate already excludes exact matching uniformly throughout a compact band whenever a macroscopic patch of the inner wall tracks the outer wall. The capped spectral test does not require that patch or analytic bounds on the outer geometry. The flux estimate quantifies the amplification forced by one such patch. A sufficiently fine retuning of a cavity doublet can satisfy the spectral window, and neither inequality bounds the physical cavity energy from above. An arbitrary strictly nested pair need have neither a narrow throat nor a thin belt. [Closing-passage example](91-boundary-work.md) · [Outer-wall normal clearance](71-buried-continuation.md)
