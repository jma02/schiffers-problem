# When two crossing candidates need four resonances in their common fluid

At a possible one-plane match each candidate has two independent real pressure fields in the fluid cut off from infinity by the other obstacle. The two pairs can be different continuations of the measured field. If closing a small set of openings leaves the same fluid pockets on both sides, the pocket spectrum must accommodate both pairs. We give a bound on the width of the required spectral interval that is linear in the capacities of the openings. There is also a version using the actual pressure at the openings, which may be small even at large capacity.

The earlier [two-germ pocket estimate](../../Schiffer_Ansh/scratchpad/planar-two-germ-pocket-quasimodes.md) established the four-mode principle in simply connected planar discrepancy regions using a boundary-layer thickness and a Hardy estimate. The argument here uses harmonic replacement. It applies in every dimension, to cuts anywhere in the fluid and to disconnected fluid regions. The [ordered eigenvalue estimate](96-cavity-limit.md) gives a one-sided interval for the two slots from one shell. Tracking the fields themselves relates the slots from different candidates.

## Cutting the fluid occupied by a mode

Let \(A\) be any bounded open set in a ball \(B=B_R\subset\mathbb R^n\), \(n\ge2\), let \(S\Subset B\) be compact, and write \(P=A\setminus S\). Extend all modes by zero to \(L^2(B)\). Put \(t=k^2>0\), \(T=R^2/(2n)\), \(M_b=(eb/(2\pi n))^{n/4}\), and \(\gamma=\operatorname{cap}_B(S)\) with the Dirichlet energy convention. For \(0<\delta\le t\), let \(\Pi\) project onto the Dirichlet modes of \(P\) in \([t-\delta,t+\delta]\). Every unit real Dirichlet mode \(v\) of \(A\) at \(t\), including any normalized combination at that eigenvalue, obeys
\[
 \|(I-\Pi)v\|_2
 \le 2M_t\sqrt{T\gamma}
           +\frac{2t}{\delta} M_{2t}M_t T\gamma .                      \tag{1}
\]
In dimensions two and three one may use the simpler bound
\[
       \|(I-\Pi)v\|_2
       \le (1+t/\delta) M_t C_{n,R}\gamma,\qquad
       C_{2,R}=R/\sqrt{2\pi},\quad C_{3,R}=\sqrt{R/(2\pi)} .          \tag{2}
\]
An empty \(P\) is allowed, in which case \(\Pi=0\).

To see this, let \(G_P=(-\Delta_P^D)^{-1}\), extended by zero outside \(P\), and put \(w=v-tG_Pv\). It is harmonic in \(P\), equals \(v\) on the removed set, and has zero trace on the original boundary. Let \(p\) be the equilibrium potential of \(S\) in \(B\). In particular \(0\le p\le1\), \(p=1\) quasi-everywhere on \(S\), and \(\int_B p\le T\gamma\), by integrating its positive equilibrium measure against the torsion function of the ball. The maximum principle gives
\[
              |w|\le M_t p\quad\text{almost everywhere in }B.
\]
Indeed \(|v|\le M_t\) by contraction of the killed heat kernel against the free Gaussian. The same \(L^\infty\) bound \(M_b\) holds for every unit vector in the whole spectral subspace of eigenvalues at most \(b\), by applying \(e^{-sH}\) to \(e^{sH}v\) with \(s=n/(4b)\). For the comparison on a rough \(P\), the positive parts of \(\pm w-M_tp\) vanish quasi-everywhere off \(P\) and are valid zero-trace tests; both comparison functions are harmonic there. [Heat semigroup bound](https://arxiv.org/abs/1410.1816) · [Equilibrium potential and torsion bound](96-cavity-limit.md)

On a \(P\)-mode of eigenvalue \(\lambda\), \(w\) has coefficient \(1-t/\lambda\) times that of \(v\). On \(L^2(B\setminus P)\) the multiplier is one. Thus \(\|w\|_2\le M_t\sqrt{T\gamma}\) controls the part above \(2t\) and the part outside \(P\) with factor two. For the part at or below \(2t\) outside the window use the lower multiplier bound \(\delta/(2t)\). Its projection of \(w\) has norm at most \(M_{2t}\|w\|_1\) by duality with the whole low spectral subspace. This proves (1). In dimensions two and three the Dirichlet Green kernel of the ball has an \(L^2\) norm in its first variable bounded uniformly by \(C_{n,R}\). Integrate respectively the square of \((2\pi)^{-1}\log(2R/|x-y|)\) or \((4\pi|x-y|)^{-1}\) on \(B_{2R}(y)\); these functions dominate the positive Green kernel. Integrating against the equilibrium measure gives \(\|p\|_2\le C_{n,R}\gamma\). Off the window the inverse multiplier is at most \(1+t/\delta\), giving (2).

The linear window scale for general Dirichlet modes cannot be reduced to \(o(\gamma)\). In three dimensions remove a concentric closed ball of radius \(a\) from an open ball of radius \(r<R\). Its ground eigenvalue rises from \(\pi^2/r^2\) to \(\pi^2/(r-a)^2\) by the radial interval equation. The cut has relative capacity \(4\pi aR/(R-a)\). The eigenvalue increase divided by that capacity tends to \(\pi/(2r^3)>0\). The harmonic replacement has the same linear scale. Take \(v(\rho)=\sin(\pi\rho/r)/(\rho\sqrt{2\pi r})\) in the larger fluid ball, with \(\rho=|x|\). Here \(w=v\) on the removed ball and \(w(\rho)=v(a)a(r-\rho)/[(r-a)\rho]\) on its outside up to \(r\). Direct integration gives
\[
       \|w\|_2^2=\int_{B_a}v^2+\tfrac{4\pi}{3}v(a)^2a^2(r-a).
\]
For \(r=1\), \(\|w\|_2/\gamma\to1/(2\sqrt6)\). These checks use a ground state and supply no physical collision. Capacity asymptotics for punctures, including the effect of vanishing of the mode at the puncture, have been studied independently. [Abatangelo, Felli, Hillairet and Léna](https://ems.press/journals/jst/articles/15798)

## Recording how much of the pressure reaches the cut

For the physical fields below, \(v\) has a continuous zero extension. Define the positive measure \(\omega_S\) on \(S\) as follows. Give \(S\) a continuous trace \(f\), set the trace to zero on \(\partial B\), and harmonically extend to \(B\setminus S\), retaining \(f\) on \(S\). Write the resulting extension as \(Hf\), so \(\int_S f\,d\omega_S=\int_B Hf\,dx\). For smooth ambient data use variational harmonic replacement with the Sobolev condition on \(S\). The maximum principle gives a positive contraction in the uniform norm on the trace. Uniform approximation then defines the displayed positive functional on \(C(S)\), hence the measure. For a continuous ambient Sobolev function this agrees with variational replacement, by direct comparison with the smooth approximations using their uniform trace errors. Its mass is \(\int_B p\le T\gamma\).

For unit vectors in a given real phase space with orthonormal basis \(v_1,v_2\), set
\[
  D^2=\lambda_{\max}\left(\int_S v_i v_j\,d\omega_S\right)_{i,j=1,2},
       \qquad b=\omega_S(S).
\]
Equation (1) remains true with right side
\[
                         2D+\frac{2t}{\delta} M_{2t}\sqrt b\,D .        \tag{3}
\]
Indeed \(|w|\le H|v|\), and \((H|v|)^2\le H(|v|^2)\) by positivity and the subunit total mass of the extension at each point. The latter inequality also follows by expanding \(H[(|v|-c)^2]\ge0\) at rational \(c\) and using \(H1=p\le1\). Consequently \(\|w\|_2\le D\) and \(\|w\|_1\le\sqrt b\,D\). No a priori bound on the total capacity is needed for this version. In particular a cut along a common zero of both native fields transfers their modes exactly.

## The count for the original incident plane

Let \(D_1,D_2\) be incomparable admissible sound-soft candidates at the same prescribed \(k,d\). Let \(H\) be their union filled in with all bounded complementary fluid pockets. Set \(A_i=H^\circ\setminus D_i\). If the two far fields agree, the native total for each vanishes on \(\partial A_i\) by equality on the unbounded common exterior and the native wall condition. The two real quadratures on \(A_i\) are independent Dirichlet modes at \(t\), even when \(A_i\) has several components. Zero-trace truncation proves this for irregular regions. Independence on each open component follows by continuation out to the incoming plane. Write \(V_i:\mathbb R^2\to L^2(B)\) for an isometric choice of basis of that phase space.

One natural choice of cuts is \(S_i=\overline{D_{3-i}\setminus D_i}\), giving the same \(P=A_1\cap A_2\) on both sides. More generally suppose one can cut each \(A_i\) to leave a common open region \(P\) and, on that side, a disjoint open remainder with no Dirichlet spectrum in the specified window. The decomposition here is into whole open components. It is the small cut separating the regions, whose capacity is charged. In either construction let \(\epsilon_i\) be any valid bound from (1)–(3) for side \(i\). The relevant spectral projection then has the same range on the two sides.

Let \(s_1\ge s_2\) be the two singular values of \(V_1^*V_2\). They are independent of the choice of orthonormal phases. The number of eigenvalues in the window on \(P\), counted with multiplicity, is at least the number of entries of
\[
                     1+s_1,\quad 1+s_2,\quad 1-s_2,\quad 1-s_1
\]
strictly exceeding \(\epsilon_1^2+\epsilon_2^2\). It is also at least two if either \(\epsilon_i<1\). To prove the count, use the four-column map \(J(a,b)=V_1a+V_2b\). The displayed numbers are the eigenvalues of \(J^*J\). The complementary projection of \(J\) has norm at most \((\epsilon_1^2+\epsilon_2^2)^{1/2}\). If the projected range had insufficient rank, it would kill a unit vector in the span of strictly larger Gram eigenvalues, a contradiction.

For example, if the largest correlation \(s_1\le1-\eta\) for some fixed \(\eta>0\), both continuations require **four** pocket modes in a window of half-width \(C\max_i\operatorname{cap}_B(S_i)\) whenever those capacities are sufficiently small. Choose \(C\) large in (1), then take the capacities small, keeping \(B,k,\eta\) fixed. If only two pocket modes are available, both real phase planes must align to the stated tolerance; if three are available, at least one real direction must align. Full Gram independence holds for any individual incomparable pair: each candidate has private open material where its own two extensions vanish and no nonzero combination of the other's can vanish identically. This gives no uniform angle as geometries vary. For an entire finite list with a common cut region one can likewise use the Gram matrix of all normalized phases, with threshold \(\sum_i\epsilon_i^2\).

## Opening both pieces of private material gives a separate test

In the same filled union take the open set \(H^\circ\setminus(D_1\cap D_2)\). Choose a connected component \(X\), an index \(i\), and put \(S=\overline{X\cap(D_i\setminus D_{3-i})}\). Within \(X\), removing \(S\) gives exactly \(X\setminus D_i\). Assume both the part of the fluid left there and the interior of the material removed there are nonempty. At a match let \(m=N_X^<(t)\). Then
\[
             m\ge3,\qquad
  \operatorname{cap}_B(S)\ge
        \frac{t-\lambda_{m-1}(X)}{M_t^2(1+4tT)}.                       \tag{4}
\]
This charges just one candidate's private material in the chosen component, including when it reaches the frontier of the filled union.

Indeed the restriction of the native field to \(X\setminus D_i\) has zero trace. It is the restriction to whole components of \(A_i\), because \(A_i\subset H^\circ\setminus(D_1\cap D_2)\). Each such fluid component supports the two real modes and has a strictly lower ground level. Since \(X\) is connected and the deletion removes an open set, extension by zero and unique continuation show that the count at or below \(t\) on \(X\setminus S\) is at most \(m\). The two equal slots therefore give \(\lambda_{m-1}(X\setminus S)\ge t\). Apply the [capacitary eigenvalue estimate (A)](96-cavity-limit.md) at that index on \(X\); rearranging yields (4).

For example, fix the open connected geometry \(X\) obtained when both alternative plugs are removed, and prescribe any \(t_0>0\), including a multiple eigenvalue of that geometry. There are \(c,\eta>0\) depending on \(X,B,t_0\) such that no exact match in \(t_0-\eta\le k^2\le t_0\) can have even one qualifying private plug of capacity below \(c\). Choose \(\eta\) so the eigenvalue count strictly below \(t_0\) remains constant on the interval and all strictly lower eigenvalues stay a positive distance below it. If that count is below three the exclusion is already automatic. This test needs neither a lower bound on the angle between the pressure planes nor a thin, long passage. When \(X\) varies, the two largest eigenvalues strictly below \(t\) can approach \(t\); the displayed gap records precisely where uniformity can be lost.

The argument uses the two possible continuations of one incident plane and a deterministic cut on each side. To rule out an arbitrary minimal crossing pair one would still have to force sufficient separation of the phase planes and insufficient shared pocket spectrum, or exclude alignment by a different argument. Neither property follows from the finite-list theorem. [Exact agreement test on one pocket](../exact-wall-flux-test-on-one-trapped-pocket.md) · [Minimal two-candidate enclosure](../../finite-list/finite_list.tex)
