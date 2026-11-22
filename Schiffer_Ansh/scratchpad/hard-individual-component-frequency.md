# A componentwise frequency theorem and an exact obstruction to localized radiation positivity

Let a fixed bounded planar hard obstacle be a finite union of disjoint \(C^2\) filled Jordan solids with connected exterior. Fix one traveling incident direction \(d\). There is a locally finite set of positive frequencies outside which the one-column normal shape differential is injective on **all components simultaneously**. It is injective on some whole interval \(0<k<k_0\) as well. The assertion allows arbitrary mutual positions and shapes. In a compact positive band it gives only finitely many candidate exceptions. This strengthens the single-frequency global flux argument, which alone rules out an invisible velocity affecting every component.

## Experiment 1. The static flow has a simple stagnation point on every component

Write \(X\) for the real harmonic Neumann potential in the physical exterior with incident linear part \(d\cdot x\) and a decaying disturbance. The conjugate \(\Psi\) exists globally because the flux across every solid is zero. The holomorphic function \(Z=X+i\Psi\) has a simple pole at infinity and maps each true wall to a horizontal line: \(\partial_\tau\Psi=\pm\partial_\nu X=0\). It is conformal and one-to-one on the open exterior. Indeed for \(q\) off the finitely many wall lines, on a sufficiently large enclosing circle the winding of \(Z-q\) is one, and on every wall it is zero. The argument principle gives exactly one simple preimage. Any critical exterior point or pair of distinct equal-valued exterior points would give multiple preimages of nearby off-line values by local holomorphic mapping, a contradiction. This proof does not presume that the obstacle is connected.

On each wall \(X\) is nonconstant, else its full harmonic Cauchy data would be constant there and the physical far asymptotics would fail. Take an extremum. In a local conformal half-disk chart \(\Phi(\xi+i\eta)\) of the exterior, \(Z\circ\Phi\) minus the constant imaginary wall value is real on the edge and hence reflects holomorphically. Its first nonconstant term at the extremum has real coefficient and order \(m\ge2\). The case \(m\ge3\) is inconsistent with exterior univalence: a small generic sector of target values has two inverse germs in the same upper half-disk, as follows by a local analytic \(m\)-th-root parameter regular at the origin. Hence \(m=2\). In particular \(X_\xi=c\xi+O(\xi^2)\) with \(c\ne0\). The conformal chart and inverse have nonzero \(C^{1,\alpha}\) differential at a \(C^2\) physical edge.

**Outcome.** Static Neumann flow has a nondegenerate boundary critical point on each individual component. This geometric fact does not require a large separation or any symmetry.

## Experiment 2. A fixed spatial witness yields discrete exceptional frequencies

Write \(F(k,\xi)\) for the actual wall trace in that chart and \(\lambda(\xi)=|\Phi'(\xi)|>0\). Even reflection of the pulled-back Neumann problem gives a full local equation with Hölder potential \(k^2|\Phi'|^2\) (evenly extended). Hence \(F\) is \(C^{2,\alpha}\) in the chart up to the real edge. Its dependence on real \(k>0\) is real analytic in this local norm, by the fixed forward resolvent (or fixed-boundary integral inverse locally in frequency) and interior Schauder estimates after reflection. Define

\[
  E(k,\xi)=\Im(\overline{F_\xi}F_{\xi\xi})
                 -k^2\lambda(\xi)^2\Im(\bar F F_\xi).
\]

On a component admitting a nonzero invisible deformation, the constant circulation identity makes \(h\) nowhere zero and \(W=\Im(\bar F F_\xi)\) nowhere zero. The transformed linearized equation is \(\partial_\xi[(h/\lambda)F_\xi]+k^2h\lambda F=0\). Its imaginary determinant with \(F_\xi\) gives \(E=0\) everywhere. This is valid even with only Hölder \(\lambda\): \(F_\xi\ne0\), and \((h/\lambda)F_\xi\) is continuously differentiable by the equation, so \(h/\lambda\) is continuously differentiable on the affected arc. Equivalently the formal derivative of \(\lambda\) drops out in the imaginary determinant. [Planar linearized kernel](hard-planar-shape-kernel.md)

The fixed-domain low-frequency Neumann expansion has \(k^{-1}\partial_\xi\Im F\to X_\xi\) and \(k^{-2}\partial_\xi\Re F\to Y_\xi\), where \(\Delta Y=-1,\ \partial_\nu Y=0\), and \(F\to1\). The differentiated convergence also holds through the second chart derivatives. To see this, continue the physical expansions to the conformal half-disk with constant terms of the real expansion subtracted, reflect evenly, and use interior elliptic estimates. The real scaled Laplacian is \(-|\Phi'|^2\Re F\), which converges in a fixed Hölder norm (or smaller exponent) to \(-|\Phi'|^2\); the imaginary scaled analogue converges to zero. The possible spatially constant \(k^2\log k\) term does not enter. The second static field in the chart is \(C^{2,\alpha}\) by this same even reflection. [Fixed-shape static coefficients](hard-low-frequency-ovals.md) · [Multicomponent compact collar expansion](low-k-limit.md)

It follows that \(k^{-3}E\) tends to

\[
                  Y_\xi X_{\xi\xi}-X_\xi Y_{\xi\xi}-\lambda^2 X_\xi .
\]

This cannot vanish identically near the simple stagnation point of Experiment 1. Otherwise on a one-sided interval

\[
                 (Y_\xi/X_\xi)'=-\lambda^2/X_\xi .
\]

Since \(X_\xi=c\xi+O(\xi^2)\) and \(\lambda=\lambda(0)+O(|\xi|^\alpha)\), this requires a genuine logarithmic divergence of \(Y_\xi/X_\xi\). If \(Y_\xi(0)\ne0\) that ratio instead has a simple-pole leading term, and if \(Y_\xi(0)=0\) it remains bounded by the \(C^2\) chart regularity of \(Y\). Thus one fixed nearby chart point \(\xi_j\) has nonzero limiting defect. The real-analytic scalar \(E(k,\xi_j)\) is nonzero for small \(k\); its zeros on \(k>0\) are locally finite. The union of these discrete sets for the finitely many components has the stated property. At each frequency outside it, every component has nonzero defect somewhere; the local graph theorem also implies local nonlinear injectivity for smooth generators. [Local graph proof](hard-planar-shape-kernel.md)

**Outcome.** The test uses the static extremum only to prove an analytic witness is nontrivial. At a positive zero of that selected spatial witness, measurements at other points can still exclude a kernel. The argument has not proved that every component is detectable at every prescribed \(k\).

## Experiment 3. Uniform decoupling of far-separated components on frequency bands

Fix finitely many smooth component templates and \(K_*>0\). Once their translates have sufficiently large pairwise separation \(L\), the actual array has trivial componentwise normal kernel for every \(0<k\le K_*\), uniformly in the incident direction. On a compact positive subband, one can use single-component combined-field solution operators or their regular boundary-resolvent equivalents. Between fixed-radius collars the outgoing Hankel kernel and each fixed derivative are \(O(L^{-1/2})\) with uniform band constants. Thus the finite multiple scattering system is a small block perturbation of the invertible diagonal system. The \(C^2\) boundary traces converge to the isolated traces, with the local incident phase removed. The isolated perpendicular flux gives a strictly positive maximum norm of \(E\) for each \(k,d\), uniformly on a compact band times the direction circle by continuity. Therefore each array component retains a nonzero point of its defect.

For a common near-zero band, use the ordinary hard single-layer Neumann equation. Its diagonal normal operator is uniformly invertible for each fixed template at small \(k\), by the static Neumann second-kind inverse. Cross normal kernels are \(O(L^{-1}+\sqrt{k/L})\): for \(kL\le1\) use the small-argument derivative bound on \(H_0^{(1)}\), and for \(kL\ge1\) the large-argument derivative bound. Fixed-variable tangential derivatives have the same smallness with bounded \(k\); use boundary Hölder norms or an \(L^2\) density followed by smoothing for the cross terms. Incident normal data are \(O(k)\), so diagonal and array densities are \(O(k)\), with differences \(O(k[L^{-1}+\sqrt{k_*/L}])\) on \(0<k\le k_*\). The diagonal tangential single-layer derivative is uniformly bounded on smooth Hölder densities. Cross pressure values are \(O(k(1+|\log k|))\) uniformly for \(L\ge L_0\ge2\), since \(|\log(kL)|\le |\log k|\) when \(kL\le1\). Thus the phase-removed physical pressure is uniformly \(1+o(1)\) at low frequency and its tangent derivative equals the isolated derivative plus \(O(k[L^{-1}+\sqrt{k_*/L}])\). On each isolated component \(X_\tau\) takes both signs with a positive direction-uniform margin (compactness and nonconstant harmonic boundary potential). Choose \(k_*\) small and then \(L\) large; the actual current still takes both signs on every component. This excludes any invisible component. The positive band argument handles \([k_*,K_*]\).

**Outcome.** Fixed-template separation can eliminate all the prospective finite-frequency exceptions in any prescribed bounded band, including its zero endpoint. These estimates do not make the required separation uniform as the upper frequency limit tends to infinity.

## Experiment 4. An actual three-disk array with zero component tensor

Fix \(k=1\), choose unit \(v\perp d\), and put three hard disks at \(0,\pm Lv\) with radii \(\epsilon a_1,\epsilon a_2,\epsilon a_2\). All three incident phases at the centers are one. In this section outward flux means \(\int\Im(\bar w\partial_\nu w)\) with normal pointing out of the disk or contour. On a fixed circle enclosing only the central disk this flux for \(w=\partial_v U\) equals the central component's \(vv\) tensor (up to the global normal convention). The actual scattered derivative is outgoing since \(\partial_v e^{ikd\cdot x}=0\). Reflection in the incident axis fixes the central component and the field. Its symmetric tensor therefore has zero off-diagonal entries in the \((v,d)\) basis, and the tensor has trace zero because \(\nu\perp\tau\). It suffices to vary its \(vv\) entry through zero.

Let \(\Phi(x)=i H_0^{(1)}(k|x|)/4\) and \(P=k^2\partial_v+2ik\partial_v\partial_d\). On any fixed compact annulus away from the centers, in \(C^1\),
\[
   w=-\pi\epsilon^2\sum_j a_j^2 P\Phi(x-c_j)+O(\epsilon^4|\log\epsilon|).
\]
For the single disk of radius \(\rho\), a regular incident expansion \(\sum b_m J_{|m|}(kr)e^{im\theta}\) produces each scattered coefficient \(-b_m J_{|m|}'(k\rho)/H_{|m|}^{(1)\prime}(k\rho)\). The constant and first modes at a general center give \(-\pi\rho^2(k^2 u_{\rm inc}(c)\Phi+2\nabla u_{\rm inc}(c)\cdot\nabla\Phi)\). The fixed-order Bessel remainders for these modes are \(O(\rho^4|\log\rho|)\), and the sum of \(|m|\ge2\) is \(O(\rho^4)\) on a fixed annulus. For example, choose a small fixed surrounding circle of radius \(R\) with \(kR\) below the first positive Bessel zero, so that regular data bounded by \(M\) on it give \(|b_m|\le M/|J_{|m|}(kR)|\). The large-order series for \(J_m,H_m\) then give a geometric majorant proportional to \((\rho^2/(Rr))^{|m|}\) on \(r\) bounded away from zero; any fixed number of spatial derivatives adds only polynomial mode factors. This also bounds the disk-to-disk scattering maps by \(O(\epsilon^2)\) between the fixed surrounding circles. Their finite multiple-scattering system has a convergent Neumann series, and the change in effective local incident data after its first term is \(O(\epsilon^2)\), producing \(O(\epsilon^4)\) in the displayed exterior expansion.

The self-flux of \(P\Phi\) is \(k^6/4\) by its outgoing amplitude \(ik^3(v\cdot\theta)(1-2d\cdot\theta)\Phi^\infty\) and \(|\Phi^\infty|^2=1/(8\pi k)\). A regular field from a host has zero enclosed flux of its own, including the sum of both host fields. For one host \(B=P\Phi(x-c)\), the cross term on the central circle equals
\[
 \Im\int(\bar B\partial_\nu P\Phi-P\Phi\,\partial_\nu\bar B)
 =-\Im[P(-\partial)\bar B](0)
 =\Im[(k^2\partial_v-2ik\partial_v\partial_d)^2\bar\Phi](-c).
\]
Here \((\Delta+k^2)\Phi=-\delta_0\). At \(c=\pm Lv\) the odd \(d\)-derivative vanishes. The remaining value \(C(kL)\) is the same for both hosts. Writing \(x=kL\), integral representation of \(J_0\) yields
\[
 \frac{C(x)}{k^6}=\frac14\int_{S^1}(v\cdot\theta)^2
       (1+4(d\cdot\theta)^2)\cos(x\,v\cdot\theta)\,\frac{d\theta}{2\pi}
 =\frac14\sum_{m=0}^\infty \frac{(-1)^m x^{2m}}{(2m)!}
       \frac{\binom{2m+2}{m+1}}{4^{m+1}}\frac{m+4}{m+2}.
\]
The limiting central flux divided by \(\pi^2\epsilon^4\) is therefore
\[
            a_1^4 k^6/4+2a_1^2 a_2^2 C(kL).
\]
The terms in the last alternating expansion decrease in magnitude from \(m=2\) on for \(x\le4\). Rational partial sums at indices 10 and 11 give \(0.176<C(1)/k^6<0.177\), \(-0.180<C(4)/k^6<-0.179\). [Exact rational checker](hard-component-partial-flux-check.js)

Take \(a_1=1/4,a_2=1\). For every sufficiently small fixed \(\epsilon>0\), the actual central flux is positive at \(L=1\) and negative at \(L=4\). Continuity of the three-body forward solution in the translated host positions gives an intermediate \(L\) with zero central tensor. At either spatial fixed point of the reflection on the central disk, its tangential derivative vanishes. Thus that central disk still has trivial physical shape kernel, even at this tensor zero.

**Outcome.** Total outgoing positivity cannot be assigned componentwise, even for disjoint circles, and the simultaneous vanishing of all entries of a component tensor fails to detect an actual active kernel. This is a physical counterexample to that proposed diagnostic, not an equal-data pair.

## Experiment 5. At each fixed frequency, only finitely many directions can be exceptional

Fix a smooth planar hard array and \(k>0\). For each component \(\Gamma\) denote by \(f_d\) its trace and \(W_d=\Im(\bar f_d\,\partial_s f_d)\). There is a nonempty open set of directions for which \(W_d\) takes both signs on \(\Gamma\). Indeed the Neumann outgoing Green function \(G\) satisfies
\[
   \int_{S^1} U(x,d)\overline{U(y,d)}\,dd=c(k)\Im G(x,y),\qquad c(k)>0 .
\]
For distinct fluid points this follows by applying Green's identity to \(G(\cdot,x),G(\cdot,y)\) on the exterior with small pole circles removed. The far sphere contributes the outgoing amplitude pairing, and plane-wave/point-source reciprocity identifies \(G^\infty(\theta,x)\) with a fixed nonzero dimensional constant times \(U(x,-\theta)\). In particular the integral kernel on the left is real. By continuity of the smooth physical traces and derivatives the boundary kernel is real too, including its tangential derivative on the diagonal. This proves \(\int W_d(s)\,dd=0\) at every \(s\). No individual \(W_d\) can vanish identically on any full component: on a nonzero arc a constant phase would give one real quadrature both zero Cauchy data, contradicting its traveling-wave far asymptotics. If each \(W_d\) had only one weak sign, continuity and this nonvanishing would partition the connected direction circle into relatively open sign alternatives. Only one sign could then occur, contrary to the zero integral wherever one direction has strict sign. Directions with both signs form an open set by continuity.

In fact only finitely many directions can have an invisible velocity on \(\Gamma\). Use the smooth arclength defect \(E(s,d)\) defined in Experiment 2 (or the chart-free version from the kernel classification). If some \(E(s_*,d_*)\ne0\), real analyticity of \(d\mapsto E(s_*,d)\) on the compact circle gives a finite list containing all bad directions. Otherwise \(E(\cdot,d)\equiv0\) for every \(d\). In this case no \(f_d\) can vanish, by the distinct-order Taylor test for physical Neumann traces. An active direction has \(W_d\) nowhere zero, so the active set is open in this second case. It is also closed. For a convergent sequence of active directions use their positive invisible measures \(ds/|W_d|\), each normalized to mass one. A weak limit is a probability measure \(\lambda\) solving \((f'_d\lambda)'+k^2 f_d\lambda=0\) at the limiting direction. If its \(W_d\) has any zero, every such measure is supported on \(\{f_d=f'_d=0\}\), empty here. Thus the limiting \(W_d\) is nowhere zero too. The active set is consequently either empty or the whole circle, and the current sign result excludes the latter. [Physical zero expansion and invariant measures](hard-planar-shape-kernel.md)

Taking the finite union over components proves full linearized injectivity and nonlinear local injectivity among nearby smooth normal graphs for all but finitely many single incident directions at every prescribed positive frequency. In a positive compact frequency band the number of true exceptional directions per frequency is bounded uniformly. The exceptional pairs are closed by the same normalized positive measure argument (at a limit one still has \(E\equiv0\)). Near an exceptional pair \((k_0,d_0)\) there must be a spatial witness \(s_*\) with \(E(s_*,k_0,\cdot)\) not identically zero in \(d\), by the second case above. The Weierstrass preparation theorem in a local angle variable bounds the number of nearby roots uniformly for nearby \(k\). Compactness of the exceptional set on the band gives finitely many such charts. At sufficiently small frequencies all directions already work: uniformly in \(d\), \(W_d/k\to\partial_s X_d\), which takes both signs on each circle by static nonconstancy and periodicity. Compactness of \(S^1\) makes the sign margins uniform.

Together with Experiment 2 there is a two-direction consequence: given any \(d_0\) one can fix a second \(d_1\) such that at every \(k>0\) at least one of the two individual one-wave maps is locally injective. Indeed only countably many \(k\)'s can fail for \(d_0\), and each excludes only finitely many choices of \(d_1\). On any fixed bounded frequency band the entire excluded list for \(d_1\) is finite.

**Outcome.** Every prescribed frequency admits a single locally identifying incidence for the full smooth array, with finitely many possible exceptional directions. At a prescribed simultaneous pair \((k,d)\) the argument still permits an exceptional component. A choice between two predetermined illuminations can be made for all frequencies of a fixed shape, with each successful experiment using one traveling wave.
