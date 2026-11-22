# Exact occupancy tests for the one-wave Newton potential, including a certified radius-six example

In three dimensions put \(I=e^{ikd\cdot x}\), \(N(x)=(4\pi|x|)^{-1}\), and \(s=|U|[k^2-|\nabla\arg U|^2]_+\), with zero value at \(U=0\). This is continuous for \(C^1\) fields since \(0\le s\le k^2|U|\). Suppose the two soft obstacles are nested, that \(S\) is their open fluid discrepancy, and that the smaller obstacle's physical field there is the specified continuation \(U\). A compact trial mask \(M\) contains \(S\); a nonempty compact \(Q\) is known to lie in the filled larger solid. Often \(Q\) is the entire outer solid when testing a buried candidate, or the known inner solid when testing an enclosing one.

Write \(C\) for the common accessible wall portion with physical soft density \(q\), \(I_C=I-\Phi_k*(q1_C dS)\), and \(I_\varnothing=I\). The positive zero-extension measure of \(|U|1_S\) counts both unshared wall conormals and the nonnegative interior phase term. Its Newton representation and the two individual Helmholtz layer inequalities give the necessary conditions

\[
 V_S=N*(s1_S)\ \ge h_C=|I_C|+|U|+|I_C-U|\quad\text{on }S,
 \qquad V_S\ge g_C=2|I_C|\quad\text{on }Q.
\]

Indeed the Newtonian source dominates \(|U|1_S\) plus the Newton potentials of the two unshared absolute wall densities. Each dominates the modulus of the corresponding outgoing Helmholtz layer. Inside the filled outer solid that layer accounts for \(I_C\); inside the smaller solid both layers do. These are pointwise inequalities on a smooth continued trial region. Compact masks usable in a particular inverse problem must actually contain the physical shell and carry its correct field. [Allocation of common soft boundary flux](soft-acoustic-amplitude-combs.md)

## Experiment 1. The maximum feasible relaxed shell and a variational test

For fixed \(C\) and real required margin \(m\), set \(M_0=M\), \(M_{j+1}=M_j\cap\{V_{M_j}\ge h_C+m\}\), and \(M_\infty=\bigcap_j M_j\). The potentials descend to \(V_{M_\infty}\) pointwise by dominated convergence. All are continuous; on compact test sets the convergence is uniform, by Dini's theorem. The limit is a fixed point. Every measurable mask satisfying the two inequalities with margin \(m\) is contained in \(M_\infty\) up to null sets, by induction. Consequently the two inequalities have a measurable solution with \(\int_S s>0\) **if and only if**

\[
 \int_{M_\infty}s>0,\qquad V_{M_\infty}\ge g_C+m\ \text{on }Q.
\]

One may stop immediately when a compulsory query fails. This decides exactly the information present in the two potential inequalities. It leaves geometric conditions on an actual wall and the Helmholtz Cauchy problem as additional requirements. Equivalently, the maximum possible additive margin is the supremum over positive-source-mass subsets \(S\subset M\) of

\[
 \min\big\{\operatorname*{ess\,inf}_{S}(V_S-h_C),\;\inf_Q(V_S-g_C)\big\}.
\]

Replacing an indicator by any density \(0\le f\le1\) does not increase that supremum when the first constraint is imposed on \(\{f>0\}\): the indicator of this set keeps the same tested points and increases the potential. The pruning applies for each candidate margin, including negative margins. Positive mass avoids an empty shell in the zero-background case.

There is an independent one-step spectral certificate. Put \(a=s/h_C\) where \(h_C>0\) and zero otherwise, so \(a\le k^2/2\) by the triangle inequality. The integral operator \(K_M=\sqrt a\,N_M\sqrt a\) on \(L^2(M)\) is positive, compact and self-adjoint. The kernel is square-integrable on the bounded three-dimensional mask. For a feasible shell test its Rayleigh quotient with \(w=\sqrt a h_C1_S\); then \(\langle w,K_Mw\rangle=\int_S ah_C V_S\ge\int_S ah_C^2=\|w\|_2^2\). Thus \(\|K_M\|\ge1\). Equivalently the best constant in \(\int_M a|f|^2\le L\int_{\mathbb R^3}|\nabla f|^2\), \(f\in\dot H^1\), is at least one. This follows by factoring the Newton kernel through the inverse square root of the Laplacian. It allows a weighted operator norm computation even when the capacity of the frozen inner region is very large. The spectral relaxation alone need not realize the amplitude thresholds.

## Experiment 2. Partial common wall and finite tests

If the true conormal \(q\) is known on a proposed compact sharing wall \(\Gamma\), allow a fractional common weight \(0\le\eta\le1\) there and put \(I_\eta=I-\Phi_k*(q\eta dS)\). On any finite set of query points the vectors \((I_\eta(x_l))_l\) obtained this way coincide exactly with those obtained using indicators of measurable subsets \(C\subset\Gamma\). Indeed the real and imaginary parts of the finitely many kernel evaluations define a finite nonatomic vector measure on \(\Gamma\). Its range is compact convex by Lyapunov's vector-measure theorem. The layer-cake representation of \(\eta\) expresses its vector as an average in that range. The proof also permits a fixed compulsory sharing subset and an upper sharing subset by applying it on their difference. [Dai and Feinberg, vector-measure ranges](https://arxiv.org/abs/1102.2534)

On compact sets of spatial queries the indicator potentials are uniformly dense among fractional ones. Choose indicators to reproduce successively dense sets of integrable continuous test moments, giving weak-star convergence to \(\eta\). On every smooth compact wall the cap of radius \(\epsilon\) contributes \(O(\epsilon\|q\|_\infty)\) uniformly to the single layer. Away from that cap the truncated kernels depend continuously in the uniform norm on the query, giving uniform convergence of the potentials on compact sets. Both \(h\) and \(g\) change uniformly by at most \(2\|I_{C_j}-I_\eta\|_\infty\). Hence the supremal **additive** margin in Experiment 1, additionally optimized over unknown common wall source, is unchanged on replacing measurable subsets by fractional weights. This holds even where a threshold is zero.

Exact continuum realization of the effective common layer can fail. Choose a smooth soft solid at a non-Dirichlet-resonant interior frequency with \(q\) nonzero on a positive-area subset and take \(\eta=1/2\). If an indicator produced the identical layer potential on an exterior open set, continuation would give equality on the entire exterior. Continuity of the single layer and interior Dirichlet uniqueness then give equality inside. The normal derivative jump would force \(q(1_C-1/2)=0\) almost everywhere, impossible. Thus finite-test equivalence and supremal-margin equality concern the relaxation. They do not imply that an exact smooth common patch exists for a continuum optimizer.

## Experiment 3. A buried-rival exclusion beyond the basic spectral and capacity budgets

Take the true sound-soft sphere \(B_6\), \(k=1\), and any one traveling incident direction. Every putative distinct strictly buried soft obstacle containing \(\bar B_2\) places its full shell in \(M=\{2\le|x|\le6\}\). Its physical field agrees there wherever needed with the known sphere continuation; the exterior of the rival is wholly outside the central singularity. Newton's shell theorem applied to the probability surface measure on \(\partial B_6\) gives the necessary inequality

\[
 \frac1{8\pi\,6}\int_M s(x)\,dx\ \ge1.
\]

The [outward-rounded certificate](slow-phase-sphere-certificate.py) proves instead a ratio below \(0.587\) using \(256\times512\) radial and polar cells, and below \(0.557\) using \(320\times640\) cells. Therefore **no such buried rival exists**. The same data plus partial sharing require

\[
 \frac{\|q1_C\|_{L^1(dS)}}{4\pi\,6}\ \ge 1-0.557=0.443.
\]

The stronger signed version is \(\operatorname{avg}_{\partial B_6}\Re(\overline I\,\Phi_k*(q1_CdS))>0.443\), by \(|I-L|\ge1-\Re(\bar I L)\). With the actual refined bound the common conormal mass exceeds 33.4. Thus the same computation detects a genuinely finite amount of wall sharing.

The outer size \(kR=6\) is above the standard three-dimensional capacity cutoff \(2^{1/3}\pi\). The annulus has at least four strictly subfrequency Dirichlet modes. Test the radial factor \(r^{-1}\sin(\pi(r-2)/4)\) times each of the degree-zero and degree-one real spherical harmonics. Angular orthogonality diagonalizes their forms. The radial energy quotient is \(\pi^2/16\). For degree one the additional quotient is at most \(2(1/4+1/16)/2=5/16\), by splitting the equal radial sine mass at \(r=4\). Thus all four are below one. A far-exterior enclosure does not control a strictly buried wall; this observation uses the actual continued column inside the true solid. The separate all-frequency identification theorem for a sphere is stronger in geometric scope. The present example quantifies information in the slow-phase inequality alone.

The strict margins persist for all sufficiently small wide-strip analytic radial perturbations of \(B_6\), including any fixed spherical polynomial deformation at sufficiently small amplitude. The continued fields converge in \(C^1\) on a common closed subannulus containing \(2\le r\le6+\epsilon\), so the slow-phase densities converge uniformly even through zeros. Test with the sphere of radius \(6-\epsilon\) wholly in the true larger solid. Its potential at any source point is at most \(1/(4\pi(6-\epsilon))\); the added outer collar contributes vanishing mass when \(\epsilon\to0\). For all sufficiently small such perturbations the same criterion excludes any strict buried soft rival containing \(\bar B_2\), without geometric priors on that rival. [Wide-strip continuation, Experiment 1](analytic-near-sphere.md)

### Certificate details

With \(r=|x|\) and \(\theta\) the polar angle, the normalized mass is \(\frac1{24}\int_2^6\int_0^\pi r^2\sin\theta\,s(r,\theta)\,d\theta\,dr\). Use the physical total expansion \(U=\sum A_l(r)P_l(\cos\theta)\), where

\[
 A_l=(2l+1)i^{l+1}\frac{j_l(r)y_l(6)-j_l(6)y_l(r)}{h_l^{(1)}(6)}.
\]

The script encloses the terms for \(0\le l\le58\). For \(l\ge59\), the ascending spherical Bessel series gives \(|j_l(r)|\le2r^l/(2l+1)!!\). The exact spherical Hankel polynomial gives \(|h_l(r)|\le e^{12}(2l-1)!!/r^{l+1}\): reverse its finite polynomial from the highest degree, bounding its coefficient ratios by \(2r/(l-j)\). Its differentiated bound costs at most \(1+(l+1)/2\), and tangential differentiation costs at most \(l/2\), since the Legendre cosine coefficients are nonnegative and sum to one. The irregular recurrence at six gives \(-y_{l+1}(6)\ge (2l+1)(-y_l(6))/12\) after the checked order 59. Thus the successive scattered majorants, before derivative weights, have ratios bounded by \(36/(2l+1)\). The script checks with exact rational arithmetic that the discarded tails for \(U,U_r,U_\theta/r\) are each below \(10^{-13}\).

On each radial-polar rectangle the finite sums are expanded through second order in both variables of total degree, with all third-order Taylor errors bounded on the full box. For gradients the needed highest derivatives have total order four. The radial derivatives use the spherical Bessel ODE. Angular derivatives use the exact finite cosine series of \(P_l(\cos\theta)\), derived by multiplying the two half-powers of its generating function. Matrix products of at most 59 binary64 terms use midpoint-radius enclosures with error allowances exceeding the elementary dot-product bound. Remaining interval operations round outward, and a final positive-sum error factor exceeds the sequential rounding bound. For each box the computed upper bound of \(|U|^2\) and lower bound of \(\Im(\bar U U_r)^2+\Im(\bar U U_\theta/r)^2\) bound \(s\) from above without division by a lower bound for the amplitude. The code and its normalization were independently checked, including the spherical tails and fourth derivative recurrence.

## Experiment 4. More than one pruning step on actual physical data

For a known soft inner sphere \(B_2\), put \(k=1\) and test all enclosing rivals in \(B_7\). The [axially symmetric calculation](slow-phase-occupancy-sphere.py) uses four off-center source nodes in each radial-polar cell and integrates out the azimuth using the elliptic integral in arithmetic-geometric-mean form. At each iteration retain cells with \(V\ge h\) and check the smallest sampled potential on \(\partial B_2\), divided by two. The \(34\times48\) grid gives

| Pruning steps | 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| Compulsory ratio | 1.4274 | 1.3366 | 1.2536 | 1.1639 | 1.0627 | 0.9419 |

The \(26\times36\) grid gives 1.4263 at step zero and 0.9403 at step five. These are ordinary quadrature results and do not certify the continuum five-step result. They show why tracking the field threshold on the proposed fluid can improve the compulsory query. The independently certified inner-shell result above uses continuous interval bounds.

## Experiment 5. Pruning is strictly stronger for physical data at every frequency

For **every** nonempty soft inner generator and each prescribed \(k,d\), there are bounded connected trial masks of arbitrarily large capacity and arbitrarily large subfrequency Dirichlet index with the following property. On the full mask the compulsory inequality \(V_M>2\) holds throughout the known solid \(Q=\overline D\). One pruning step leaves a mask for which \(V_{M_1}<2\) throughout \(Q\). All sources in this example come from the same actual exterior total field. The mask is a proposed region for the exterior fluid of an enclosing candidate, and may include fixed tubes of arbitrarily small width.

Put the source origin in a fixed ball containing the true obstacle. The familiar differentiated outgoing expansion gives uniformly at large radius

\[
 s(r\theta)=\frac{2k^2}{r}(1-d\cdot\theta)\,[\Re(F(\theta)e^{ikr(1-d\cdot\theta)})]_+ + O(r^{-2}).
\]

This follows by writing \(U=I(1+F(\theta)e^{ikr(1-d\cdot\theta)}/r+O(r^{-2}))\) and differentiating its phase. The positive part is Lipschitz. In particular the physical slow source is positive in some exterior ball, since \(F\) is analytic and nonzero. Choose a bounded near mask \(H\) consisting of a sufficiently thin full exterior collar, a sufficiently small such source ball, and thin connecting tubes. Arrange \(\|V_H\|_\infty<1/2\). For bounded \(s\), the upper bound \(\|N*(s1_E)\|_\infty\le c\|s\|_\infty |E|^{2/3}\) follows by filling a ball of the same volume about the receiver. The conormal is bounded on a compact smooth-wall collar. We then have \(m=\min_Q V_H>0\) since the Newton kernel is strictly positive. Use \(A=2-m/3\).

Choose finitely many compact angular patches \(G\) with interior, lying away from \(d\) and the zeros of \(F\), so \(A|G|/(4\pi)>2-2m/3\). This is possible because the excluded analytic zero set is null. For large \(L\) and \(\theta\in G\), select a radial layer \(L<r<L+t_L(\theta)\) whose exact source mass in that direction satisfies

\[
 \int_L^{L+t_L(\theta)}s(r\theta)r^2\,dr=A L.
\]

There is a uniform upper bound for \(t_L\): the oscillation frequency \(k(1-d\cdot\theta)\) and coefficient \((1-d\cdot\theta)|F(\theta)|\) have positive lower bounds on \(G\), so the integral over a sufficiently long fixed interval exceeds \(AL\) uniformly for large \(L\). The cumulative integral is continuous and nondecreasing. Take its first crossing to define a measurable layer \(P_L\); its open version on the interiors of the angular patches is given by requiring the cumulative integral to be less than \(AL\), and has the same source mass. Closure only adds angular patch edges or possible plateau points that carry zero source.

At bounded \(x\in Q\), \(V_{P_L}(x)\to A|G|/(4\pi)\) uniformly as \(L\to\infty\). At every point \(x=r\omega\) with \(r\ge L\), the opposite uniform bound \(V_{P_L}(x)\le A\) holds: \(|r\omega-r'\theta|^2=(r-r')^2+rr'|\omega-\theta|^2\ge L^2|\omega-\theta|^2\) on the source layer, and \(\int_{S^2}|\omega-\theta|^{-1}d\theta=4\pi\). Also \(V_H=O(1/L)\) there. Thus the full source passes the compulsory query with positive slack, although the entire remote layer has potential strictly below two and is discarded by the local shell threshold \(h\ge2\). After its removal only the near source remains.

Connect all specified pieces by tubes with potential \(<m/24\); for each finite geometry these can be taken sufficiently thin. To impose any desired capacity and Dirichlet index, append a fixed ball of sufficiently large radius \(R\), then place its center sufficiently far beyond the layer, at distance \(\gg R^2\). The far source bound \(s=O(1/r)\) and the ball potential estimate \(O(R^2)\) make its contribution \(<m/24\) everywhere. Its connecting tube can be included in the above tube budget. The same strict margins give the claimed one-step change. The appended ball ensures the comparison region has the stipulated geometric budgets by monotonicity.

This construction distinguishes the nonlinear test from its first compulsory-potential query and from size or spectrum alone. A separate outgoing-field envelope can also eliminate the remote parts in this construction. The independent buried comparison in Experiment 3 uses an interior shell beyond such an exterior envelope.

**What worked.** The maximum fixed point decides the positivity relaxation exactly. Finite probes eliminate fractional common-wall ambiguity at the level of their values. On the radius-six physical field an independently verified upper bound on the source mass excludes a supercritical comparison shell and quantifies unavoidable shared conormal charge.

**What failed.** The relaxed maximum need not come from a genuine obstacle, and finite common-wall queries cannot distinguish rapidly oscillating subsets from fractional shared sources. The occupied-potential bounds for the radius-six example leave room for an unshared rival whose exterior penetrates the radius-two core; this experiment does not resolve that remaining geometry.
