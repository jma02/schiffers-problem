# Independent audit of fixed-obstacle exterior wall frequencies

For a fixed bounded \(C^2\) sound-soft obstacle with connected exterior \(E\) in every dimension \(n\ge2\), the common real/imaginary exterior nodal hypersurface frequencies of one prescribed traveling incidence direction are locally finite. At all other individual frequencies every compatible soft obstacle is contained in the true solid. The proof in [the fixed-obstacle result](fixed-obstacle-discrete-wall-frequencies.md) survives the following tests.

## 1. Spatial sign changes for the entire common divisor

Write \(u=\Re U,v=\Im U\). Every real nontrivial linear combination is nonzero as a spatial germ for each fixed real \(k>0\), by continuation to its traveling incidence and outgoing tail. Local gcds in spatial variables or in spatial-frequency variables have real invertible transition functions after shrinking charts: complexify locally and remove the common holomorphic hypersurface factors with multiplicities; the two residual germs have joint complex zero set of codimension at least two in a smaller chart. Conjugation gives real equations, equivalently by the monic spatial Weierstrass polynomial gcd as in the author's proof. No global principal equation is needed.

Given a real gcd equation \(g\) at a joint divisor zero \((k_0,p)\), its fixed spatial restriction cannot vanish identically since it divides \(u(k_0,\cdot)\). Its first nonzero homogeneous spatial term \(P\) divides the nonzero leading harmonic homogeneous term \(H\) of \(u(k_0,\cdot)\). If \(H=P Q\), then \(\int_{S^{n-1}} P Q^2=0\) by orthogonality to lower polynomial degrees. The **entire product** \(P\) takes both signs. Its degree itself may be even: \(P=x_1x_2\) changes sign just as required. A repeated spatial factor, or the product of a conjugate pair, would have a nonconstant semidefinite homogeneous leading divisor \(J\) of \(H\), ruled out by applying the same orthogonality to \(H/J\). The sign conclusion also applies directly to the complete gcd without any factor-by-factor treatment, including at points where the joint restriction has unusually high spatial order. Every such real support point therefore persists somewhere on each nearby frequency slice by two opposite fixed spatial test points and the intermediate value theorem. The joint support projection is open.

## 2. Nonorientability cannot hide the whole support in a physical collar

On a fixed compact positive band, choose a tubular collar of thickness \(\delta\) small enough for the normal retraction and for its volume to be below the Faber–Krahn cost at the upper endpoint. The complement of the collar in \(E\) is a connected deformation retract of \(E\), regardless of the number or topology of true wall components. If all the zeros of a slice divisor section lie in the collar, the section trivializes the line on this retract, forcing triviality throughout the slice. No common orientation in \(k\) is needed. Choose the sign positive throughout the retract, then select a negative component adjacent to a sign change. This component lies in the collar; all its boundary points in \(E\) are section zeros and all its physical boundary points carry zero Dirichlet trace. Any real physical phase is a nonzero Dirichlet eigenfunction there: the difference of the positive and negative superlevel truncations has compact support in that component, converges in \(H^1\), and the interior weak equation holds. The real fields' finite local wall energy suffices. This uses no finiteness or rectifiability of zero strata approaching a merely \(C^2\) wall. Faber–Krahn contradicts the collar volume. The uniform large-radius field bound on a compact positive band then yields a support point in a single compact subset of the genuine free region on every nonempty slice. This proves closedness of the joint support projection as well as compactness for independently formed spatial gcds.

For a nonprincipal sanity check, put two small disjoint disks about real points \(p_-,p_+\) and use local arguments \(\theta_\pm=\arg(z-p_\pm)\). On their exterior the single-valued real-analytic function

\[
       F=(e^{i\theta_+}+e^{i\theta_-})/2
        = e^{i(\theta_++\theta_-)/2}\cos((\theta_+-\theta_-)/2)
\]

has common zero set exactly the segment joining the facing disk boundaries. Its local real gcd changes sign around either disk. The residual factor on the displayed charts has unit modulus, and the two real spatial components are globally defined. The gcd line is nonorientable even though the total is nonzero on the far exterior. Its divisor necessarily leaves every sufficiently small admissible collar of the two disks. This is a topology test, not an acoustic counterexample. It shows exactly why a nonzero section merely on a *far* circle would not suffice in place of the deformation retract.

## 3. The fixed planar low-frequency seed, including arbitrarily far points

For \(n\ge3\) ordinary static Dirichlet layer invertibility gives local \(C^1\) convergence of the total to \(1-P_D\), positive in the exterior with positive Hopf derivative. The outgoing kernel against bounded total charge has a uniformly small large-radius bound for all small \(k\), using its standard small- and large-argument powers. Thus the field has no zeros throughout \(E\) for all sufficiently small \(k\), uniformly in incident direction.

In dimension two let \(\mu\) be the positive equilibrium probability with \(S_0\mu=c_D\) on every wall and write \(c(k)=(2\pi)^{-1}\log(1/k)+O(1)+i/4\) for the constant part of the outgoing single layer. With \(U=e^{ikd\cdot x}-S_k\sigma_k\), on the compact fixed wall one has

\[
 S_k=S_0+c(k)\!\int+O_D(k^2|\log k|),\qquad
 \sigma_k=\frac{\mu}{c(k)+c_D}+O_D(k)
\]

in a density norm controlling total variation. For details decompose a density as \(t\mu+\tau\), \(\int\tau=0\). The static map \((\tau,b)\mapsto S_0\tau+b\) from mean-zero densities plus constants to boundary values is invertible. Its homogeneous solution is bounded at infinity with constant boundary value and zero limit for the zero-charge potential; planar exterior harmonic uniqueness and the potential jump give \(b=0,\tau=0\), and Fredholm index is zero. Choose for example the classical \(C^\alpha\) density and \(C^{1,\alpha}\) boundary spaces with fixed \(0<\alpha<1\). For \(S_0+c(k)\int\), use \(b=t(c_D+c(k))\), with inverse norm uniformly bounded at small \(k\). The kernel error is small on the fixed wall. The approximate density \(\mu/(c(k)+c_D)\) produces the constant datum one up to \(O_D(k^2)\); the actual incoming wall datum differs from one by \(O_D(k)\) uniformly in direction. This proves the estimate. On physical compact sets, \((c(k)+c_D)U\) tends to the positive exterior logarithmic Green function \(c_D-S_0\mu\). The errors after rescaling tend to zero even for the constant part of the layer, since \(k\log^2 k\to0\). Convergence is \(C^1\) up to the fixed wall by potential estimates or local elliptic boundary estimates using its zero trace, giving uniform nonvanishing there by Hopf.

For the far tail, the real Hankel function bound on all positive arguments has the precise leading coefficient

\[
   |\Phi_k(x-y)|\le (2\pi)^{-1}\log^+\!\frac1{k|x-y|}+C .
\]

It follows from the small-argument logarithmic expansion and boundedness beyond unit argument. For \(|x|\ge R>R_D\), \(|y|\le R_D\), use this bound and \(\|\sigma_k\|_{\rm TV}\le |c(k)+c_D|^{-1}+O_D(k)\). The numerator for the first term is at most \((2\pi)^{-1}\log(1/k)-(2\pi)^{-1}\log(R-R_D)+C\) for all sufficiently small \(k\); the denominator is \((2\pi)^{-1}\log(1/k)+O_D(1)\). Choose the fixed \(R\) so the displacement of the numerator is strictly below the worst denominator constant. The \(O_D(k|\log k|)\) absolute layer error is then smaller than the strict margin of order \(1/|\log k|\). Thus \(|U^s|<1\) for every \(|x|\ge R\), uniformly at small \(k\) and all directions. This rules out joint divisor support on a whole interval and, by the preceding open/closed argument, throughout positive frequency.

## 4. Isolated spatial frequencies and sharpness of the analytic mechanism

At distinct exceptional \(k_j\to k_0>0\), take spatial divisor points converging in the compact free region. Without a joint divisor the complex common-zero variety near the limit has dimension at most \(n-1\). A complex spatial hypersurface in one vertical slice has exactly dimension \(n-1\) and fills a local component of this variety. In a sufficiently small representative neighborhood there are only finitely many components. More explicitly the two monic spatial Weierstrass polynomials have resultant \(R(k,y)\), with \(y\) the other spatial variables. A vertical spatial divisor at \(k_j\) forces the resultant to vanish identically in \(y\) on a fixed smaller polydisk. Infinitely many distinct \(k_j\) then imply \(R\equiv0\), contradicting absence of a joint factor. The proof is local in the free region, with no analyticity of the true wall required.

There is no uniform small count from this local analytic reasoning alone. Let \(0<a,b<1\), \(a^2+b^2=1\), with irrational \(a\), and set

\[
 u=\sin(kx_1),\qquad v=2\sin(kax_1)\cos(kbx_2)+\eta(k)\cos(kx_2)
\]

with any nonzero real-analytic \(\eta\) on \((0,\infty)\). These are independent real Helmholtz solutions at every \(k>0\). A common hypersurface must occur on some \(x_1=j\pi/k\); the two tangential cosine frequencies \(kb,k\) are distinct, so a hypersurface occurs precisely when \(\eta(k)=0\), then on \(x_1=0\). The finite exceptional list can be prescribed arbitrarily, or infinitely many isolated frequencies can escape to infinity. This is an exact independent-phase PDE model, without the single traveling-wave scattering normalization. It confirms that a local factor argument alone cannot strengthen discreteness to emptiness.

**Audit outcome.** The physical interpretation at nonexceptional \(k\) is one-sided containment for every rival, and full uniqueness also requires exclusion of smaller rivals. Compact-band joint subanalyticity of the exceptional pairs \((k,d)\) follows by testing spatial fiber dimension in finitely many boxes bounded strictly in the free analytic region; it does not require a definable obstacle boundary. The same compactness constants are uniform over directions, so the number of exceptional \(k\) on any compact positive band is bounded uniformly over all \(d\).
