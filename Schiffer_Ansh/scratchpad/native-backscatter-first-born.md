# A sharp distorted first-Born receiver computed from one native column

Let a smooth compact sound-soft obstacle \(K\) be strictly inside a known smooth closed test surface \(\Gamma=\partial D\) in three dimensions. Fix \(k>0\) and one actual plane wave \(e^{ikd\cdot x}\). Normalize \(F(\hat x,d)\) by \(e^{ikr}/r\) and let \(U=U_K(\cdot,d)\) be the native total field. Add a local surface interaction of strength \(tq\) on \(\Gamma\), with real positive \(q\), using the convention \(\partial_\nu U_t|_+-\partial_\nu U_t|_-=tqU_t\). Then its **backscatter** first coefficient is the bilinear expression
\[
 b_1(-d;q)=\left.\partial_tF_t(-d,d)\right|_0
     =-\frac1{4\pi}\int_\Gamma q(y)U(y)^2\,dS_y.                     \tag{1}
\]
In particular this exact modified-configuration derivative is computable from the **one original uncoated** complex far-field column and the known enclosing surface, with no physical coating experiment and no recovered obstacle required.

Indeed the uncoated full column determines \(U\) by the outgoing spherical wave expansion outside a large sphere and unique continuation in the known exterior of \(D\), up to \(\Gamma\). Because \(K\Subset D\), its native solution extends analytically across that sheet. At zero strength the linearized field is the negative outgoing Dirichlet Green layer in the physical exterior of \(K\), with source \(q U\) on \(\Gamma\). By Green reciprocity its outgoing far field at \(\hat x\) has kernel \(U_K(y,-\hat x)/(4\pi)\): equivalently, interchange source and receiver using the symmetric outgoing Green function and take its distant source limit after demodulating \(e^{ikr}/r\). At \(\hat x=-d\) this is exactly the already known native solution. This proof uses a square, with no complex conjugation. Other directions usually require another native background wave. The reconstruction from exact exterior data includes analytic continuation and does not provide a noise bound for that continuation.

## Angular optimization over small, positive real coating perturbations

For \(0<\epsilon<1\), allow the adjustable positive profile \(1-\epsilon\le q\le1+\epsilon\). Write \(G=\int_\Gamma U^2\,dS\). The exact achievable supremum obeys
\[
\begin{aligned}
 4\pi\sup_q |b_1(-d;q)|
 &=\max_{\vartheta\in\mathbb R}
 \left[\Re(e^{-i\vartheta}G)+
       \epsilon\int_\Gamma|\Re(e^{-i\vartheta}U^2)|\,dS\right] \\
 &\ge \frac{2\epsilon}{\pi}\int_\Gamma |U|^2\,dS .                 \tag{2}
\end{aligned}
\]
The support function of the complex modulus permits interchanging the two suprema. For each chosen \(\vartheta\), the pointwise extremizer is \(q=1+\epsilon\,\operatorname{sgn}\Re(e^{-i\vartheta}U^2)\). Take the sign of the direction so the first term is nonnegative; averaging the second over the direction uses the elementary angular mean \(2/\pi\) of \(|\cos|\). Bounded measurable profiles attain the supremum. Replacing the sign by a smooth \(\tanh(M\,\cdot)\) gives arbitrarily close positive smooth profiles, with the same box constraints, when the sheet is smooth. The phase here is an arithmetic projection of the single measured complex field and involves no additional incidence. For a simple implementation one can limit the arithmetic phase to the two unoriented coordinate axes, choose its sign afterward, and obtain the slightly weaker constant \(\epsilon/2\) in (2).

The factor \(2/\pi\) is best possible within the class of genuine sound-soft configurations. Take \(\Gamma\) to be a radius \(a\) sphere with \(2ka=\pi m\), \(m\) any positive integer. Shrink a concentric soft inner ball to zero radius. Its total field on the fixed outer surface converges uniformly to the incident plane; this follows directly from the spherical partial waves at a vanishing radius, or from the established small-capacity limit. For the limiting plane field the surface variable \((d\cdot y)/a\) is uniform with respect to normalized spherical area on \([-1,1]\). Thus \(G=0\), and every rotated real projection of \(U^2\) has mean absolute value \(2/\pi\). Formula (2) is exactly sharp in the limit. The positive profiles and any fixed \(\epsilon\) are common admissible controls as the inner ball shrinks. The supremum changes continuously under this uniform trace convergence since \(\|q\|_\infty\le1+\epsilon\). [Small-capacity estimates](soft-yukawa-comparison.md)

**What the test decides.** Vanishing of the optimized scalar is equivalent to \(U|_\Gamma=0\), which is equivalent to \(F_K(\cdot,d)=F_D(\cdot,d)\): restrict the physical field to the exterior of \(D\) and use uniqueness in one direction, and use Rellich and the measured exterior solution in the other. A fixed unoptimized coating can cancel exactly, even with a nonzero trace. The test detects whether the prescribed outer Dirichlet wall supports the measured column; at exact equality it supplies no inference that the enclosed physical obstacle equals that wall.
