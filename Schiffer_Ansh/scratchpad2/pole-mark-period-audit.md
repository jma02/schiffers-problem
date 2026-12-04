# Independent audit of the period and inverse-sheet path at a buried mark

The measured-period argument in [the pole-mark theorem, §§1 and 5](pole-marks-support.md) is valid for **every prescribed mark of a connected analytic Jordan wall** when an equal-data rival is strictly buried. Supporting planes and a connected rival boundary are unnecessary for the local material conclusion. Connectedness of the rival's exterior, exterior access to the initial true-wall germ, and the complete native far-field column enter at distinct points of the proof.

## 1. The logarithmic jump has the measured density

Use \(z=x_1+i x_2,\ w=x_1-i x_2\) and \(s_y=(z-y)(w-\bar y)\). With the free Green kernel \(\Phi_k=iH_0^{(1)}(k\sqrt{s_y})/4\), the physical Dirichlet total has the representation \(U=I-\int_{\partial L}q(y)\Phi_k\,d\ell\), \(q=\partial_\nu U\) for the solid-to-fluid normal. The incident field is entire in the two characteristic variables. The convergent power and logarithm series give
\[
 H_0^{(1)}(k\sqrt{s})=A_k(s)+(i/\pi)J_0(k\sqrt{s})\log s
\]
with \(A_k,J_0(k\sqrt{\cdot})\) entire. [Bessel logarithm expansion](https://dlmf.nist.gov/10.8.E2)

Start at a real physical fluid point \(x_0\) with \(\log s_y=\log|x_0-y|^2\). On a piecewise smooth compact path in \((\mathbb C\setminus L)\times(\mathbb C\setminus\bar L)\) add
\[
 \int\left(\frac{dz}{z-y}+\frac{dw}{w-\bar y}\right)
\]
to this initial logarithm. The denominators stay uniformly away from zero over the compact path and \(\partial L\). Local Taylor expansions in the two evaluation variables therefore give holomorphic germs after integration against \(q\). They are compatible on successive overlapping neighborhoods. The same clearance holds on a small real neighborhood of each boundary source point, so an existing source-normal derivative of the kernel may also be taken before or after continuation. This requires constancy of the winding number on the source neighborhoods; logarithmic winding is locally constant there.

For a based loop whose first coordinate winds once positively about all sources and whose second coordinate has zero winding about their conjugates, the Hankel factor changes by \(-2J_0(k\sqrt{s_y})\). The physical germ changes by \(+(i/2)\int_{\partial L}qJ_0\,d\ell\). With \(c_k=e^{i\pi/4}/\sqrt{8\pi k}\), the native normalization is \(F=-c_k\int_{\partial L}q(y)e^{-ik\omega\cdot y}\,d\ell\). Writing \(P_F(x)=\int_{S^1}e^{ik\omega\cdot x}F(\omega,d)d\omega\) with ordinary angular arclength, the circle average for \(J_0\) gives
\[
                             \Delta U=-\frac{i}{4\pi c_k}P_F .
\]
This is an equality of holomorphic germs, by the entire kernel after the jump. In particular it may be restricted to the marked analytic curve. A loop with the opposite orientation changes its sign. If the sources include normal derivatives, the jump of their logarithmic layers includes the corresponding source-normal derivatives of \(J_0\); the remaining single-valued rational terms have zero jump.

## 2. Independent sign test on the reporting circle

For an analytic reporting curve \(X=\gamma(t),Y=\gamma^*(t)\), the foot on \(z\) is \(v\), and the foot on \(w\) is \(u\). The closed one-form in the published proof pulls back along \(u\) to \(v\) to \(i(gR-fR_h)dt\). On the two returning characteristic segments the integrals are \(V-f(v)\) and \(V-f(u)\). This gives the two endpoint halves and the stated factor \(1/(2i)\) in (3). On a counterclockwise circle the conformal derivative points **inward**, giving \(g=-|\gamma'|\partial_\nu U\); the same sign applies to the differentiated source kernel. The resulting one-period term is \(-\int[(\partial_\nu U)R-U\partial_\nu R]\,d\ell\).

For an independent check take \(U=T_m(kr)e^{im\theta}\) on a reporting circle of radius \(R_0\), and evaluate the period at \((\rho,\alpha)\). The circle expansion of \(J_0(k|x-y|)\) gives
\[
 -2\pi kR_0
   [T_m'(kR_0)J_m(kR_0)-T_m(kR_0)J_m'(kR_0)]J_m(k\rho)e^{im\alpha}.
\]
It vanishes for \(T_m=J_m\). For \(T_m=H_m^{(1)}\), the Wronskian makes it \(-4iJ_m(k\rho)e^{im\alpha}\). Division by \(2i\) gives the outgoing mode jump \(-2J_m(k\rho)e^{im\alpha}\), agreeing with the direct layer calculation. For a reporting circle the two characteristic coordinates have the forms \(c+R_0e^{iv}\), \(\bar c+R_0e^{-iu}\), so positive winds in \(z,w\) add \(+2\pi,-2\pi\) respectively to their feet. A physical closed real path winds the two coordinates oppositely and has no net logarithmic jump.

## 3. Enter the inverse sheet inside the material-free ball

Fix one mark \(p\) and use the notation of the pole construction. In \(\tau=\zeta-(1-h)\zeta_i\), the marked coordinate is \(Z=P(\zeta)+\epsilon v/\tau\), \(\epsilon=e^{-1/h^2},\ |v|=1\). Fixed analytic bounds on the unperturbed parametrization and separation from the other finitely many poles give \(|P-p|\le Bh\) on \(|\tau|\le2h\). The reflected pole in \(W=Z_h^\#(1/\zeta)\) is at \(\zeta_i/(1-h)\); its distance from the unreflected pole is \((2h-h^2)/(1-h)>2h\). On the initial radial segment and \(|\tau|\le h/2\), \(W\) therefore remains within \(Bh\) of \(\bar p\), after increasing the fixed \(B\).

On the circle \(|\tau|=r=\epsilon/h\), \(|(P-p)\tau+\epsilon v|\le(B+1)\epsilon\). For every \(|z-p|>(B+1)h\), Rouché applied to \((z-P)\tau-\epsilon v\) gives exactly one root inside, counted with multiplicity. It is simple and nonzero. The implicit function theorem and uniqueness glue these local inverses into a single holomorphic inverse on the entire exterior of that disk. No global univalence of \(Z_h\) is assumed.

Take \(C=10(B+1)\) and suppose the rival misses \(B(p,Ch)\). Along the initial radial segment stop at \(|\tau|=r/[3(B+1)]\). Up to this point \(|Z-p|\le(4B+3)h<Ch\) and \(|W-\bar p|\le Bh\). At the stop \(|Z-p|\ge(2B+3)h>(B+1)h\) and \(|\tau|<r\), so this point lies on the just-constructed inverse. This verifies entry into the inverse's actual image while both characteristic coordinates are free.

Choose an intermediate circle centered at \(p\) of radius between \((B+1)h\) and \(|Z-p|\) at the stop. The connected open rival exterior supplies a piecewise smooth path out to a circle enclosing the whole rival. If the path enters the smaller disk, take its last crossing of the intermediate circle and replace the prefix by a path in the available free annulus; both its endpoints lie in \(B(p,Ch)\). The escaping tail then stays outside the disk. Thus the entire escape path lies in the domain of the single inverse. Its lift keeps \(W\) in \(B(\bar p,Bh)\). Traverse one positive circle enclosing the rival and the forbidden disk, then reverse the lifted path and the initial segment. The first projection has index one about every source, and the opposite projection stays in the conjugate free ball and has index zero. For smooth compact rivals the layer continuation now applies. The clearance on this final path and the radius of its large circle may depend on the rival, but \(B,C,h_0\) depend only on the finite marked geometry and never on \(k,d\) or that rival.

## 4. What vanishes and where the proof needs access

By equality of the far columns, Rellich and continuation give equality of physical fields in the unbounded common exterior. For a strictly buried rival this is the whole exterior of the true Jordan domain. The rival is smooth in an open neighborhood of every true-wall arc; its total there agrees from the exterior with the true Dirichlet trace zero. Restricting its analytic two-variable germ to \(\zeta\mapsto(Z_h(\zeta),W_h(\zeta))\) gives an identically zero **one-variable** germ. The pullback stays holomorphic along the lifted path, even at a critical point of one projection. Its analytic continuation around the loop is still identically zero. The difference formula in §1 forces \(P_F\) to vanish on the starting true-wall arc. Since the true analytic wall is connected, \(P_F\) vanishes on its entire boundary. But the exact true-wall layer gives \(\|F\|_2^2=-c_k\int_{\partial K_h}q_{K_h}\overline{P_F}\,d\ell\), and a nonempty sound-soft obstacle has a nonzero traveling-plane far column. This contradiction proves the local material conclusion for arbitrary marked boundary points, including nonsupporting concave points.

**What worked.** The two calculations give the same nonzero measured jump; the small inverse sheet lets the first projected path follow any available connected fluid escape route. **Scope limit.** If the rival protrudes and a mark is visible only from a bounded component of the joint fluid exterior, equal far fields need not identify the starting real germ. The argument transfers to that mark only with separate exterior-access information. A zero pullback also need not imply that the underlying two-variable field vanishes in an open set.
