# Exact range conditions when the disagreement has four modes

Fix $k>0$ in dimension $n\ge2$. Suppose two different bounded sound-soft solids $D_1,D_2$ with $C^2$ boundaries and connected exteriors have identical full complex patterns for the two distinct prescribed directions $d_1,d_2$. Use closed solids. Write $S=S^{n-1}$, $F_j$ for the common far field at $d_j$, and
$$
    A(\theta,d)=u_1^\infty(\theta,d)-u_2^\infty(\theta,d).
$$
We use surface area measure and the outgoing convention $r^{-(n-1)/2}e^{ikr}F(\theta)$. The far-field constant of the outgoing fundamental solution of $-(\Delta+k^2)$ is
$$
     \gamma=\frac{e^{i\pi(3-n)/4}}{4\pi}
                     \left(\frac{k}{2\pi}\right)^{(n-3)/2}.
$$
Thus a point source at $y$ has far field $\gamma e^{-ik\theta\cdot y}$.

Let $G$ be the unbounded common exterior. On some nonempty connected component of $(\mathbb R^n\setminus D_i)\setminus\overline G$, for either $i$, assume the Dirichlet eigenvalue $k^2$ has multiplicity **four** in $H^1_0$. This is the smallest multiplicity possible for two matches. Take any nonempty open set of incident directions $V\subset S$, however short. Let $\mathcal R$ consist of the **finite complex linear combinations** of $A(\cdot,d)$ for $d\in V$. In the plane one can even use any infinite subset of the circle as $V$.

**Theorem 1.** The closure of $\mathcal R$ in the uniform norm on $C(S)$ consists exactly of the functions $f$ satisfying four independent complex linear conditions, two for each $j=1,2$:
$$
 \begin{aligned}
       B_j(f)&=-\gamma^{-1}f(-d_j)=0,\\
       L_j(f)&=-\gamma^{-1}f(d_j)+2ik\int_S\overline{F_j}f\,dS=0 .
 \end{aligned}                                                       \tag{1}
$$
The same description holds in every $C^q(S)$ with finite integer $q\ge0$ and in $C^\infty(S)$ with convergence of all derivatives. All four functionals are known from the two original measurements. Here are consequences.

* For any proper closed observation set $E\subsetneq S$, uniform closure on $C(E)$ imposes **only** the zeros at those $-d_j$ belonging to $E$. On any finite set one can achieve the prescribed values exactly. One can prescribe any finite orders of tangential derivatives there too, subject only to the same value conditions. Derivatives at a point are specified as ordinary jets in a local coordinate system.
* For $1\le p<\infty$, the $L^p(S)$ closure is **all** of $L^p(S)$ if the directions are nonopposite. For opposite directions it is exactly the subspace of codimension two given by
$$
                       \int_S\overline{F_j} f\,dS=0,\quad j=1,2.   \tag{2}
$$
* In the Sobolev norm of $H^s(S)$ the four equations (1) give the closure for $s>(n-1)/2$. For $s\le(n-1)/2$ use the same alternatives as for $L^p$, interpreting (2) by duality. In particular equality at the threshold belongs to the latter case.

The assertion is conditional on the two exact matches. The emitted field of one extra incident wave is one column of $A$ after subtraction. The linear combinations in the theorem can use arbitrarily many additional incidences and arbitrarily large coefficients. We do not assume that the two original columns determine the other columns.

## 1. Proof of the four conditions and completeness

For an incident plane wave let $U_{i,j}$ be its total field at obstacle $i$ for direction $d_j$. Write $U_j$ for its common exterior determination on $G$. For an outgoing field $w$ outside a large ball, with pattern $f$, one has
$$
 \begin{aligned}
    \int_{S_R}(U_j\partial_r w-w\partial_r U_j)\,dS&= B_j(f),\\
    \int_{S_R}(\bar U_j\partial_r w-w\partial_r\bar U_j)\,dS&= L_j(f).
 \end{aligned}                                                       \tag{3}
$$
Here $S_R$ is an enclosing sphere, sufficiently large for both fields. For the plane part use exterior Green representation, which gives
$$
      f(\theta)=\gamma\int_{S_R}
        \big(w\partial_r e^{-ik\theta\cdot x}
                 - e^{-ik\theta\cdot x}\partial_r w\big)\,dS .
$$
For the scattered part take the outer sphere to infinity. Two outgoing fields give zero in this bilinear flux, and the conjugated outgoing field contributes $2ik\int_S\bar F_j f\,dS$ by the radiation asymptotics.

If $w$ is a difference for the same input at the two obstacles, subtract the Green identities on their respective truncated exteriors. Test with $U_{i,j}$ or its conjugate; the Dirichlet data give no inner term. On $S_R$ the matched tests and their derivatives are common by Rellich's lemma, and the new incident terms cancel. This proves (1) on $\mathcal R$. In fact it proves (1) for the difference from **any entire Helmholtz input**.

The two $F_j$ are linearly independent. Otherwise a nonzero combination of the two incident plane waves would have zero scattering at $D_1$ and hence vanish on its entire boundary. On a line perpendicular to $d_1-d_2$ the combination changes only by a common phase. A line in this direction through any interior point reaches the boundary, so the combination would vanish throughout the interior, impossible. Thus the two smooth density terms in the $L_j$ are independent. Since the $B_j$ are distinct atoms, all four conditions are independent, even at opposition.

We show that there are at most four continuous annihilators even in the space of distributions. Let $T$ be a complex linear distribution on $S$ annihilating $\mathcal R$. Then
$$
                           T_\theta A(\theta,d)=0
$$
for all $d$. Indeed the left side is real analytic in $d$ and zero on $V$. Analyticity follows by applying the continuous solution operator on a fixed bounded exterior truncation to the incident exponentials, then the far-field formula with all observation derivatives. In the plane use compactness of the circle and the identity theorem if $V$ is only infinite.

By reciprocity $A(\theta,d)=A(-d,-\theta)$. For example, the bilinear Green identity for the two total fields on each truncated exterior gives this identity using the plane part of (3), since the incident-incident and outgoing-outgoing fluxes vanish. Consequently the entire incident field
$$
                         p_T(x)=T_\theta e^{-ik\theta\cdot x}
$$
gives the same two obstacle patterns, in the sense of equality between obstacles at this input. The direct solution operator commutes with this distributional evaluation by smooth parameter dependence in the boundary trace space and linearity. Equivalently use smooth approximations of $T$, converging on all smooth angular tests with a common finite-order bound.

Restrict the total field for $p_T$ on the chosen side to the component of multiplicity four. It belongs to the complexified Dirichlet eigenspace: on its boundary it vanishes either by its native data or by approach through $G$ on the other wall. Truncating each signed real part away from zero gives $H^1_0$ membership even for this possibly irregular component. More explicitly each positive or negative part above height $\epsilon>0$ of a real or imaginary row has compact support in the component and converges in $H^1$ as the height decreases. The map from $T$ to the restriction is injective. A zero restriction gives zero total field on the entire connected native exterior. Then $p_T$ is outgoing and entire, hence zero. Injectivity of the Fourier transform on compactly supported distributions gives $T=0$. This is the [matching-input argument](opposite-waves-and-decaying-inputs.md) applied to all angular distributions.

The annihilator therefore has dimension at most four, and (1) is its full basis. Separation of closed subspaces by continuous linear functionals gives the asserted closures. Here are the details for the different norms.

* Continuous linear functionals in the indicated smooth norms restrict to distributions, and all four in (1) are continuous for those norms. For $C(E)$ the functional lifts to a measure supported on $E$. Any linear combination of the two smooth densities supported on a proper closed subset up to finitely many atoms vanishes on an open set. By analyticity and independence both density coefficients are zero. The remaining atoms must lie in $E$. For finite jets the same proof applies to distributions supported on finitely many points, and the image is already closed by finite dimension.
* The $L^p$ dual for $p<\infty$ contains no atoms. If $d_2\ne-d_1$ the four atoms occur at different points, so all four coefficients must vanish to remove them. At opposition their cancellation leaves exactly the two independent densities. For $H^s$ the relevant dual space is $H^{-s}$. In local coordinates a point mass lies there precisely when $\int_{\mathbb R^{n-1}}(1+|\xi|^2)^{-s}\,d\xi$ is finite. Separate distinct points by cutoffs and repeat the same cancellation. $\square$

## 2. Changing the frequency and perturbing the incident field

Suppose now $D_1\subsetneq D_2$ and write $\Omega=\operatorname{int}D_2\setminus D_1$. For
$$
        P=\sum_{j=1}^2 c_j e^{ikd_j\cdot x},\qquad
        W=\sum_{j=1}^2 c_j U_{1,j},\qquad
        F_P=\sum_{j=1}^2 c_j F_j
$$
write $\dot A(P)$ for the frequency derivative of the pattern difference, holding the coefficients and directions fixed. Denote the pattern difference for any extra entire Helmholtz input $p$ at $k$ by $A(p)$. Thus $f=\dot A(P)+A(p)$ is the first variation when the scaled incident field is perturbed at first order by $p$.

**Theorem 2.** Without any multiplicity assumption,
$$
 \begin{aligned}
   B_j(f)&=-2k\int_\Omega U_{1,j} W\,dx,\\
   L_j(f)&=-2k\int_\Omega \bar U_{1,j} W\,dx .                      \tag{4}
 \end{aligned}
$$
In particular every perturbation obeys
$$
  \left(|\gamma|^{-1}\sum_j|c_j|+2k\|F_P\|_{L^1(S)}\right)\|f\|_\infty
                       \ \ge\ 2k\|W\|_{L^2(\Omega)}^2 .            \tag{5}
$$
For a nonzero **real** standing wave $P$ from opposite incidences one has also
$$
           \|F_P\|_{L^2(S)}\,\|f\|_{L^2(S)}
                         \ \ge\ 2\|\Im W\|_{L^2(\Omega)}^2>0 .     \tag{6}
$$
With multiplicity four on one component the alternatives have the following precise meaning.

1. For nonopposite directions the infimum of $\|f\|_{L^p(S)}$ over extra finite plane-wave sums from $V$ is zero for every finite $p\ge1$, even though (5) excludes uniform cancellation for $P\ne0$. For opposite incidences the $L^2$ infimum for any complex $P$ is the norm of the orthogonal projection of $\dot A(P)$ onto $\operatorname{span}\{F_1,F_2\}$. This norm is bounded below by (6) for real $P\ne0$.
2. On any proper closed observation set omitting $-d_1,-d_2$, every $\dot A(P)$ can be canceled arbitrarily well in the uniform norm. At finitely many such receivers cancellation can be exact, including any prescribed finite derivative orders. If a backscatter direction is included, the corresponding bilinear integral in (4) is the only additional condition for zero residual there, one condition per included direction.
3. For $P\ne0$, any sequence of corrections with residual tending to zero in $L^p(S)$ or uniformly on a set containing an open patch must have incident norms tending to infinity in $L^2$ of **every** ball containing both solids strictly inside. This conclusion holds for arbitrary entire corrections, regardless of the multiplicity.

**Proof.** The differentiated difference outside a large sphere is outgoing with pattern $\dot A(P)$; in the exterior representation the differentiated kernel multiplies the zero differences of the unperturbed Cauchy data there. Differentiability and this representation are detailed in [the frequency argument](simultaneous-frequency-and-wave-changes.md), Section 1. The derivative on each individual exterior satisfies the inhomogeneous Helmholtz equation with right side $-2k$ times the original total field and still has zero native trace. Apply Green's formula on the two truncated exteriors and subtract, using the same tests as for (3). The volume integrals outside $D_2$ cancel, leaving exactly (4). The added input contributes zero by (1), which was proved on the range without the multiplicity assumption.

Sum the $L_j$ identities with weights $\bar c_j$ to get (5). For a real standing wave $c_2=\bar c_1$ at $d_2=-d_1$. Subtract the sum of the $B_j$ identities with weights $c_j$. The point terms cancel and
$$
                 2ik\int_S \bar F_P f\,dS
                       =-2k\int_\Omega (|W|^2-W^2)\,dx .          \tag{7}
$$
Taking the real part on the right gives (6). If $\Im W=0$ on the gap, continuation gives the same on the entire smaller exterior. The scattered field for this real input is then real and outgoing, hence zero. This is impossible by independence of $F_1,F_2$. For complex $P\ne0$ the right side of (5) is strictly positive by continuation and radiation.

The infima and interpolation statements follow from Theorem 1. For the last claim, boundedness of a subsequence of corrections on the stated ball would give smooth subsequential convergence near both obstacles by interior estimates. By continuity of the exterior Dirichlet solution maps on the fixed walls the correction patterns converge uniformly on the sphere. For clarity one only needs the limiting incident solution on the ball to solve these scattered problems. The limiting residual is analytic, hence zero everywhere by the error assumption. But (5) passes to the uniform limit and forbids zero. $\square$

**Quantitative planar consequence.** Let $D_1\subset B_R$ have a cover as in [Theorem 2 on positive area sets](field-bounds-on-positive-area-sets.md), with $K=\varnothing$. Let $a_1,a_2$ denote the coefficients of $P$ in the basis of that theorem, using a divided difference as second input. In dimension two, uniformly in the directions and $D_2$, (4) implies
$$
          \|\dot A(P)+A(p)\|_{C^1(S^1)}
                   \ \ge\ e^{-C\sqrt{1+M}}
                              (|a_1|^2+|a_2|^2)^{1/2}.           \tag{8}
$$
There is no restriction on $p$, and no multiplicity assumption for (8). Indeed $\sum\bar c_j f(d_j)$ is bounded by a constant times the displayed coefficient norm times $\|f\|_{C^1}$ by the arc-to-chord ratio. The same coefficient norm bounds $\|F_P\|_{L^1}$ up to a constant by [exterior compactness](field-bounds-on-positive-area-sets.md), Section 1 and representation from an enclosing circle. The lower bound for the gap Gram matrix in that theorem and the weighted sum of $L_j$ in (4) give (8). If the angle stays bounded away from zero, the uniform norm suffices, with a constant also depending on that separation. All constants in (8) may depend on $k,R$.

**What worked.** The two unbarred and two conjugated tests give four independent functionals. The four-dimensional eigenspace proves that these exhaust even distributional obstructions. A perturbation can be arbitrarily small in an averaged observation norm while violating a pointwise bound at a prescribed direction.

**Limits.** These are constraints on a hypothetical exact match and on its first variation. The approximation allows unbounded extra inputs and is not an exact match at another frequency. The results do not decide if the two original prescribed directions can match. The [checks](check_four_range_conditions.py) cover atom cancellation, the standing-wave identity and finite-dimensional versions of the derivative bounds.
