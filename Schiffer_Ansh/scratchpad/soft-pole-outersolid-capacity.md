# The entire enclosing solid pays the subsonic amplitude cost

Use the three-dimensional conventions \(N(x)=1/(4\pi|x|)\), \(\Phi_k(x)=e^{ik|x|}N(x)\), and \(I(x)=e^{ikd\cdot x}\). A sound-soft solid has physical total \(U_j\) and conormal \(q_j\) taken into the fluid. Green representation extending the total by zero inside its solid gives
\[
               \Phi_k*(q_j\,dS)=I-\widetilde U_j
\]
throughout real space; the surface potential is continuous even on the walls. We use only its modulus. In the open physical fluid define
\[
       g_j=[k^2-|\nabla\arg U_j|^2]_+|U_j|
\]
away from zeros and put \(g_j=0\) there. It is bounded by \(k^2|U_j|\), regardless of zeros of the complex field. The incident direction and the frequency are fixed.

## 1. Two units at every point of a strictly enclosing solid

Suppose \(D_1\Subset D_2\), both candidates give the same far field, and \(\Omega=D_2\setminus\bar D_1\). Let \(U=U_1\) there. Its trace vanishes at both walls and its exterior gradient agrees with that of \(U_2\) at the outer wall. Set \(b=1_\Omega |U|\) on all of space. The modulus inequality as a distribution is
\[
           \Delta b+1_\Omega g_1 \ \ge\
                 |q_1|\,dS_{\partial D_1}+|q_2|\,dS_{\partial D_2}.
\]
Indeed inside the nonzero fluid \(\Delta|U|=(|\nabla\arg U|^2-k^2)|U|\). Convex modulus approximation leaves a nonnegative measure at interior zeros, and across each zero boundary the inward derivative of the modulus is \(|q_j|\). This last assertion can be tested on every open patch of nonzero conormal by integrating over its thin internal parallels, then exhausting those patches; points with \(q_j=0\) have zero claimed contribution. Equivalently start with the nonnegative endpoint measure \((\Delta+k^2)b\), separate its absolutely continuous phase part, and retain its conormal densities. [Endpoint measure proof](soft-acoustic-amplitude-combs.md)

Convolving with \(N\) gives \(N*(1_\Omega g_1)\ge b+\sum_jN*(|q_j|\,dS)\), since \(N*\Delta b=-b\). The volume convolution and involved single-layer potentials are continuous, so this pointwise lower bound holds through the walls, by regularizing the Newton kernel or first arguing distributionally. Taking the moduli of the two native representations gives
\[
 N*(1_\Omega g_1)(z)\ \ge\
 \begin{cases}
       2,&z\in\bar D_1,\\
       |U(z)|+1+|I(z)-U(z)|,&z\in\Omega,\\
       2|I(z)-U(z)|,&z\in E_{D_2}.
 \end{cases}
\]
The middle expression is at least \(2\max(1,|U(z)|)\), since its three summands are the sides of a (possibly degenerate) triangle with one side of length one. The expression is \(2\) on the outer wall also. In particular, integrate over the equilibrium measure of \(\overline D_2\), whose Newton potential equals one throughout that regular solid. Then
\[
                2\,\mathrm{cap}(\overline D_2)\le\int_\Omega g_1 .
\]
The inner equilibrium-measure estimate \(2\mathrm{cap}(\bar D_1)\le\int_\Omega P_{D_1}g_1\) follows by the same calculation with the inner measure, as originally proposed. The unweighted outer-capacity test and the weighted inner-capacity test are both valid. One need not move a point-source through a wall singularity in deriving either one.

**What worked.** A source point moved into the shell contributes the value of the zero-extended amplitude itself through the Newton pole. The missing unit in the smaller-wall term is then recovered by the ordinary triangle inequality. At any point of the exterior where \(|U^s|\) is large, the same Newton potential must pay twice the physical scattered amplitude there.

**Limit.** If the competitors share an accessible wall of positive area, its two native conormals have no paired endpoint masses in the shell. Equality for strict geometric containment cannot be invoked without accounting for those common sources.

## 2. An interlocking pair pays for its complete filled hull

Write \(G\) for the unbounded joint exterior of any pair of equal-data soft candidates, \(H=\mathbb R^3\setminus G\), \(\Omega_j=E_{D_j}\setminus\overline G\), and \(b_j=1_{\Omega_j}|U_j|\) extended by zero. Suppose first the wall intersection has zero surface measure. Each unshared \(j\)-wall point contributes \(|q_j|dS\) to one of the two discrepancy amplitudes: its own when buried, and the other candidate's inward continuation when exposed. Thus
\[
        \sum_i(\Delta b_i+1_{\Omega_i}g_i)\ge
                       \sum_j |q_j|\,dS_{\partial D_j}.
\]
This allocation and the weak treatment of the irregular discrepancies are established in [the amplitude comb calculation](soft-acoustic-amplitude-combs.md). In particular one must count each field on its own side in overlapping hidden fluid pockets. Let \(V=\sum_i N*(1_{\Omega_i}g_i)\). Then
\[
      V(z)\ge \sum_i\big[b_i(z)+|I(z)-\widetilde U_i(z)|\big].
\]
For \(z\in H\), each \(b_i(z)=|\widetilde U_i(z)|\). In the interior this follows directly by the region definitions. On \(\partial G\) at least one true wall is present, with zero trace, and the other extended total equals zero as well by continuity from \(G\). Therefore \(V\ge2\) throughout \(H\), and \(V\ge2|U^s|\) in \(G\). If \(H\) has an irregular boundary its equilibrium potential still satisfies \(P_H\le1\) everywhere and equals one quasi-everywhere on \(H\); the former suffices by Fubini. We obtain
\[
            2\,\mathrm{cap}(H)\le\sum_i\int_{\Omega_i}g_i .
\]
When there is a shared accessible wall of positive surface measure, subtract its common layer from each native representation and put its effective illumination \(I_{\mathrm{eff}}=I-\Phi_k*(q_{\mathrm{shared}}\,dS)\) in the triangle inequality. Then \(V\ge2|I_{\mathrm{eff}}|\) on \(H\), and \(2\int|I_{\mathrm{eff}}|d\mu_H\le\sum_i\int_{\Omega_i}g_i\). On shared hidden walls both native conormals count, provided the endpoint allocation holds there as in the cited proof.

**What worked.** Each discrepancy contributes its own truncated amplitude plus the boundary layer from its corresponding full physical generator. Real-space poles give the stronger capacity of the filled joint hull, without any assumption that either generator contains the other.

**Where it stops.** The two volume fields in a finite disagreement are generally different physical continuations. Replacing both by the outer accessible germ with no specified interior continuation need not give their actual subsonic cost.

## 3. Repeated pruning for an unknown outer wall

For the strictly nested problem suppose the measured true generator is the smaller \(D\). Its physical exterior field \(U\) is then available by continuation throughout the proposed shell. Let \(A_0\subset E_D\) be any bounded known measurable enclosure of the discrepancy for **all** prospective strictly containing alternatives. For instance one can use the exterior part of a uniform soft support ball, or refine to the complement of the unbounded nonzero chamber of the true field. Put
\[
 A_{m+1}=A_m\cap\{z:N*(1_{A_m}g)(z)\ge1+|U(z)|+|I(z)-U(z)|\}.
\]
Every actual strict shell stays in every \(A_m\), by positivity of the Newton kernel and the pointwise requirement in Experiment 1. Monotone convergence (or continuity from above after domination by \(1_{A_0}k^2|U|\)) gives the same inequality for each survivor in \(A_\infty=\bigcap_m A_m\). Tests still apply on \(\bar D\) even though the support being pruned lies only in the exterior. For example \(N*(1_{A_\infty}g)<2\) at any point of \(\bar D\) excludes all strictly enclosing candidates. Likewise \(A_\infty\) of empty interior excludes every such candidate. At a possible shell maximum of \(|U|\), the necessary bound of \(2|U|\) can reject a trial region which passes the bare lower bound two.

**What worked.** Every iteration uses only the field of the specified smaller true shape and an initial outer support bound. The same proof works with any number of true components when the whole smaller solid is strictly buried. **Limit.** A positive surviving region does not certify any actual outer nodal wall. These Newton bounds alone do not establish a new unrestricted shape family.

The [all-dimensional acoustic Hankel extension](soft-hankel-pole-all-dimensions.md) treats the exact radius-dependent phase speed, including dimensions four and five.

## 4. An incident derivative gives a strict quantitative two-unit margin

Suppose \(B_a(z)\subset D\subset B_b(z)\), with \(a>0\) and finite \(b\), and \(z\) inside a soft generator. Its native charge satisfies
\[
     \int_{\partial D} N(x-z)|q|\,dS\ \ge\
       \left[1-\frac{(a/b)^2}{(1+k^2a^2)(4+(ka)^{-2})}\right]^{-1/2}>1 .
\]
To see this apply \(1+\epsilon(1+ika)(\partial_{d,z}/(ik)-1)\) to the native interior single-layer representation. It preserves \(I(z)\). The new kernel divided by \(\Phi_k(z-x)\) is \(1+\epsilon(1+ika)(u(1+i/(kr))-1)\), where \(r=|z-x|\) and \(u=d\cdot(z-x)/r\). The added factor's real part before multiplication by \(\epsilon\) is \(u(1-a/r)-1\le-a/b\). Its squared modulus is at most \((1+k^2a^2)(4+(ka)^{-2})=L^2\). Choosing \(\epsilon=(a/b)/L^2\) gives the bound by the triangle inequality. Equivalently a hypothetical equality with one at an interior point would turn \(\Phi_k q/I(z)\) into a probability measure, and the real part of the first derivative formula would put the whole measure on the one backward ray. Its imaginary part would then be strictly positive, contrary to the derivative of the incident plane wave.

Both enclosing layers enjoy this quantitative margin at a pole in the smaller solid, using their respective distance bounds or a common enclosure. The method only uses analytic derivatives of the given traveling wave, so it requires no second illumination.

**What worked.** The outward radial phase of the monopole and its decreasing Newton modulus prevent perfect alignment with all the native Cauchy densities of a bounded closed surface. **Limit.** The explicit margin degenerates on approaches to the wall and cannot directly be integrated over its equilibrium measure to give a uniform trace margin there.
