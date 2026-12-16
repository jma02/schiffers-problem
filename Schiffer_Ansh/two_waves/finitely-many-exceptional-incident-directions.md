# Finitely many exceptional incident directions for each fixed planar obstacle

Let $D\subset\mathbb R^2$ be a bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior. Use closed solids. Fix $k>0$. For the incident wave $e^{ikx\cdot d}$ write $u_D^\infty(\hat x,d)$ for the complex far-field pattern.

**Theorem.** The set
$$
 \mathcal E(D,k)=\{d\in S^1:\ \exists K\ne D\ \text{admissible},\
          u_K^\infty(\hat x,d)=u_D^\infty(\hat x,d)
                                  \ \text{for all }\hat x\in S^1\}
                                                                    \tag{1}
$$
is finite. Both obstacles can have disconnected material. The competitors are subject to the same regularity and connected exterior conditions, with no uniform bounds on size, geometry or component count.

Consequently for every $d_0\in S^1$ there is an $\epsilon(D,k,d_0)>0$ such that **every** incident direction $d$ with $0<|d-d_0|<\epsilon(D,k,d_0)$ identifies $D$ from that single measurement. By the [finite list for a given pattern](../scratchpad/finitely-many.md) there are also only finitely many different $K\ne D$ matching at even one direction for this fixed $D,k$. For any two distinct prescribed directions, failure requires both directions in (1), with a common competitor. The theorem supplies neither a universal choice of angles independent of $D$ nor an exclusion of this last possibility.

This strengthens the [finite limit point theorem](finitely-many-limiting-directions.md) and the [finite pair theorem](finite-pairs-for-arbitrary-planar-obstacles.md). We give the new argument in full and specify where the earlier proofs are used. The new case is when the two real components of a single wave already give independent derivatives in the free coordinate. The extra information comes from the signs of the nearby angles on the actual competing walls.

## 1. Reduction and notation

Argue by contradiction. Take the reduction and the strip of paths of Sections 1–3 of the [finite limit point theorem](finitely-many-limiting-directions.md). We have a sequence of distinct angles tending to a limit, with rivals $K_j$ contained in $D$ and changing the same real analytic rim, restored on the other components. Parametrize the angles on one side of the limit, by passing to a subsequence and reversing the parameter if necessary, so their parameters are $t_j>0$, $t_j\to0$ and the limit is $t=0$. The material inside the rim converges in Hausdorff distance to $L$. Use the limiting fluid $\Omega$ inside the rim accessible from it, and the positive length set of good finite stops of the strip. At such a stop the arriving physical path has finite length and ends on $L$ while the free coordinate ends inside the conjugated true exterior.

Here are references for the local facts used below.

* Write I for [the common null vector proof](terminal-null-vector.md), II for [the all derivatives proof](all-derivatives-at-limiting-pairs.md), III for [the dependent columns proof](dependent-derivatives-at-limiting-pairs.md), IV for [the common arc proof](common-harmonic-arc-at-limiting-pairs.md) and V for [the finite pair proof](finite-pairs-for-arbitrary-planar-obstacles.md).
* I, Sections 1–3 up to the first-contact argument, applies to the **first wave alone**. In the physical coordinate $z=x_1+ix_2$ follow the inverse graph $w=W(z)$, where $w$ is the independent second complex characteristic. For the two real rows at angle parameter $t$ use histories $P$ with trial variables $x,y$. Suppress $t$ in the formulas. Put $p=k^2/4$ and
$$
 \begin{aligned}
 J_{z,w}(x,y)&=\sum_{m\ge0}\frac{(-p(x-z)(y-w))^m}{(m!)^2},\\
 \mu&=A'(w)-P_y(z_0,w),\quad C=(P_x+\overline{P_y})(z,\bar z),\\
 U(t)&=2\Re P(z,\bar z),\qquad dP=\mu J_{z,w}\,dw,\\
 \partial_z U(t)&=C+\mu W'(z).
 \end{aligned}                                                       \tag{2}
$$
Here $A$ is the true field on the edge with first coordinate anchored at $z_0$ on the rim. $U(t)$ is the **negative** of the two real components of the continued total field. This common sign is used throughout. Write $U=U(0)$ and evaluate $C,\mu$ at $t=0$ unless indicated otherwise. At fixed $z$ the frozen flow from $w_0$ is written $P=\Phi(z,w,Q)$, so $dQ=G\,dz$ with $G=-(\Phi_Q)^{-1}\Phi_z$ bounded analytic. All trials can be taken on a fixed large bidisk with room for interior evaluations. We can keep the angle derivatives as additional histories.
* On compact fluid accesses the physical fields are single valued. Indeed any two such accesses agree at all sufficiently late $t_j$ by comparison with actual rivals, hence at all angles by analyticity. The same holds for the derivatives in the angle. It need not hold for individual lifts. A contact means an endpoint on $L$ reached by a rectifiable path with a margin in the chart. **Every rival meets the closed access** from the rim to any such contact, and all sufficiently late rivals first hit strictly before the end. These statements use a sufficiently small chart where some angular value stays nonzero and the first real characteristic fiber stays nonconstant. As in I, Section 3, a rival missing the closed path gives a finite complex parametrization at its end. The angular trace argument there rules this out by the other rivals. Infinitely many first hits only at the end contradict angular analyticity. In particular $U$ tends to zero at least on a sequence approaching the contact. The actual first-hit points are in $\Omega$ and tend to the contact. The same comparison on compact accesses also works with a fixed rival $K_j$ up to its first hit, at its own angle $t_j$.
* An analytic extension of $U$ along an access through a contact with limiting state is impossible by IV, Section 2. That argument uses the first cosine row alone. If $\mu$ has a nonzero entry one can also solve for $W'$ by (2) as in II, Section 1.

A **controlled neighborhood** below is one obtained as in IV, Section 1. From one late fluid point $z_*$ on an access, all fluid paths of length $<r$ in $\Omega$ admit lifts staying in a small chart. The original remaining length is $<r/4$. With any fixed positive slack in length the lifted state is uniformly continuous on short additions, and $U\to0$ uniformly on approach to $L$. Thus every such contact has a limiting state. We may start closer to any contact with slack and decrease $r$ to keep the state as close as desired to the reference one. The path to $z_*$ from the rim is fixed and compact, avoiding all sufficiently late rivals.

Sections 2–5 prove the following local assertion.

**Claim.** No controlled neighborhood can contain a contact with the two real columns $\Re\mu,\Im\mu$ linearly independent.

Section 6 explains how the claim completes the passage from four real rows to two. In particular we do not assume a priori that the limiting material has any regular boundary.

## 2. An invertible flux at a contact

Suppose such a contact exists. Reduce the neighborhood so the columns stay independent. Determine a real linear map $T$ by
$$
       \Re(C\xi+\mu T\xi)=0\quad(\xi\in\mathbb C),\qquad
                      T\xi=a\xi+c\bar\xi .                         \tag{3}
$$
The two equations solve uniquely for $T\xi$ and give
$$
                        C=-\mu a-\bar\mu\bar c .
$$
Define the real linear map $N:\mathbb C\to\mathbb R^2$ by
$$
             N\xi=2\Im(C\xi+\mu T\xi)=4\Im(\mu c\bar\xi).           \tag{4}
$$
At a contact either $c=0$ or $N$ is invertible.

There must be a contact with $c\ne0$. Otherwise III, Sections 3–4 applies directly to the two rows. Indeed (3) then gives the complex equality $C+\mu a=0$ at every contact. The pivot fields there are just $U$. The flux bound on small squares gives the weak equation and the derivative iteration gives the forbidden analytic continuation. Restrict to a neighborhood with $c$ bounded away from zero.

There must also be a contact in this neighborhood with
$$
                         b=\partial_t U(0)\ne0 .                   \tag{5}
$$
Otherwise append the two angular derivative rows. All four entries vanish at every contact in the reduced neighborhood and the first two are still the pivots. By II, Sections 3–4, every ordered derivative of these zero identities along
$$
               H_\xi=(\xi,T\xi,\mu J_{z,w}T\xi)
$$
vanishes at contacts, with all the histories included in the last slot. This step uses the controlled neighborhood, the equations at all contacts, the pivot coordinates and the continuation obstruction, all available here. Now III, Section 2 gives $c=0$. Its independence hypothesis in this case follows from the incident cosine and sine and their angle derivatives, which have the additional transverse linear factor. The proof uses only those ordered identities and independence. This contradicts our choice of neighborhood. Reduce again about a contact with (5).

We need $N$ to be well defined on the boundary for the fluid path distance. We give details because the lifts can depend on the path. For any two determinations continued over a common final tail to a contact, write subscripts $1,2$ for their limits. The complex columns $\mu_1,\mu_2$ are proportional over $\mathbb C$. Otherwise the identity of the two physical derivatives in (2) solves for both $W'_1,W'_2$ by the invertible matrix with columns $\mu_1,-\mu_2$. This gives uniform analytic continuation through the contact. More explicitly, at a late interior mark complexify the derivative equality, keeping the second physical coordinate fixed at the conjugate of that mark. In $C_i$ the first term is then evaluation of the moving history and the conjugate term is evaluation of the fixed conjugated history at the mark, with the free trial argument varying. The two equations for $W'_i$, together with (2) for $P_i$, are a holomorphic ordinary differential equation with uniformly bounded coefficients and derivatives near the limiting data. The determinant has a fixed positive lower bound in modulus. Picard iteration on a disk of uniform positive radius extends both germs at every sufficiently late mark. A final such disk contains the tail, giving the forbidden continuation.

Also $C_1-C_2$ is in this complex line. To see this, take first hits of the actual late rivals on the common tail, possible since both earlier access pieces are compact. At such a hit a nonzero tangent $\xi$ to the actual wall satisfies
$$
                    \Re((C_i(t_j)+\mu_i(t_j)W'_i)\xi)=0 .
$$
Each preterminal first hit lies in $\Omega$, so a small wall arc about it does too. The continued field agrees on the arriving side and has zero trace on the wall. Taking $|\xi|=1$, independence of the two real columns bounds both $|W'_i|$ uniformly by (3) at angle $t_j$. Pass to a subsequence of these derivatives and use the physical derivative equality at angle zero at the hits. This proves the assertion about $C_1-C_2$. By (3) and complex independence of $\mu_1,\bar\mu_1$, it follows that $\mu_1 c_1=\mu_2 c_2$. Hence $N_1=N_2$.

Between two contacts with a common lift on a connector of length $l$, the endpoint difference of the state is $O(l)$. Indeed $Q$ has bounded derivative in path length, and at fixed $z,Q$ the change from $w$ to $U$ has a bounded inverse derivative by (2). At both ends $U=0$. This gives the same bound for $N$. For two accesses close in the fluid path metric, join late points by a short fluid curve and follow the end of the second access from the first. The new lift on that last tail gives exactly the second value of $N$ by the preceding argument. Letting the remaining lengths go to zero proves that $N$ is well defined and Lipschitz on these contacts in the completion for the path distance. Here and below we keep fixed slack for these comparisons, shrinking the length bound first. For points farther apart use boundedness. This also proves the assertion when two such accesses define the same point of the completion.

## 3. A sign from the actual competitors

Let $d(z)$ be fluid path distance from $z_*$, infinite off the fluid or when unreachable. Use cutoffs $\eta$ as in III, Section 3, bounded, locally Lipschitz in the fluid with bounded gradient there and supported in $d\le s<r$ relative to the fluid. All length cutoffs used below have spare room for a larger one. For a scalar function $v$ write
$$
   F_v(\eta)=\int_\Omega(\nabla v\cdot\nabla\eta-k^2v\eta).
$$
Only values in the reached fluid are used. Both entries of $U$ have finite energy on $d<s$ for each $s<r$, by testing with the signed truncations away from zero as in III, (10). The zero limits near $L$ ensure compact support of those tests in the fluid.

Choose any fixed real row $\ell$ with $\ell b>0$ at the reference contact. We can reduce the neighborhood so that for a constant $\delta>0$ and every sufficiently late $j$,
$$
       u=\ell U,\qquad u_j=\ell U(t_j),\qquad
                        u_j-u\ge \delta t_j                        \tag{6}
$$
throughout the reached fluid. This follows by uniform angular differentiation of the histories. The reduction can be made simultaneously for finitely many such rows. We assert
$$
                F_u(\eta)\ge0\qquad\text{for every }\eta\ge0 .      \tag{7}
$$

For clarity, $u_j$ on the reached fluid is the analytic family for $D$. It is only on accesses avoiding $K_j$ that we use its identification with the actual field for that competitor. Define $d_j$ using paths in $\Omega$ from $z_*$ avoiding $K_j$, infinite when no such path exists. On every fixed point with $d<r$, $d_j\to d$ since each fixed compact fluid path avoids all sufficiently late $K_j$. This convergence is locally uniform there by local segment comparison. Choose a nonnegative Lipschitz function $\chi\le1$ equal to one up to $s$ and zero above $s_1$, where $s<s_1<r$. Put $\eta_j=\eta\chi(d_j)$, zero on $K_j$. The gradients taken off $K_j$ are uniformly bounded. On compact subsets of $d<r$ they converge weakly against integrable tests to the gradient of $\eta$ since eventually the compact subsets miss $K_j$, and $\eta_j\to\eta$. When integrating the gradients, set them zero inside $K_j$.

For a fixed sufficiently late $j$, the part where $u\ge0$ and $d_j\le s_1$ stays a positive distance from $L$ and $K_j$. Indeed by (6) the continued $u_j$ is at least $\delta t_j$ there. If distances to $L$ tend to zero, add a short straight segment to the nearest point of $L$ to a path nearly realizing $d_j$. By uniform continuity with slack, $u_j$ remains positive with a fixed margin on this addition. A first hit on $K_j$ is impossible by its actual zero trace, including a hit just at the end. Missing $K_j$ on the closed access contradicts Section 1. The same argument for a short segment to $K_j$, stopping also at $L$ if necessary, proves both distance assertions. The required distance can depend on $j$.

Write $u_+=\max(u,0)$, $u_-=\max(-u,0)$. In the reached open fluid,
$$
       (\Delta+k^2)u_+=(\Delta+k^2)u_-=:\nu\ \ge0
$$
as measures. The equality is the equation for $u$. The inequality follows by smooth convex approximation of the positive part, since the error from the zeroth order term tends uniformly to zero. There may be a further boundary contribution for tests reaching $L$. We need the bound
$$
                      -F_{u_-}(\eta)\ge\int_\Omega\eta\,d\nu .       \tag{8}
$$
Indeed replace $u_-$ by $(-u-\epsilon)_+$. Its distribution under $\Delta+k^2$ is bounded below by $-k^2\epsilon$ by the same convex approximation. Its support on the cutoff region stays away from $L$. Test first there and let $\epsilon\downarrow0$. On compact subsets the measures after adding $k^2\epsilon$ times area converge weakly to $\nu$ by distributional convergence and positivity. Keeping any compactly supported continuous minorant between zero and $\eta$, then exhausting, gives (8). The left side converges by convergence of the truncated gradients in $L^2$ and boundedness of the cutoff gradient. In particular $\eta$ is integrable against $\nu$.

For the positive part the distance assertion allows the exact interior formula
$$
        \int_{\Omega\setminus K_j}
          (\nabla u_+\cdot\nabla\eta_j-k^2u_+\eta_j)
                          =-\int_\Omega\eta_j\,d\nu .               \tag{9}
$$
One may insert a compact interior cutoff away from $L$ and $K_j$ equal to one near the part of $\{u\ge0\}$ involved. The measure is supported on the zero set in the fluid. The support and length margins allow ordinary Lipschitz tests there. In (9) the right side converges by $0\le\eta_j\le\eta$ and (8). The left side converges to $F_{u_+}(\eta)$ by the compact convergence of the tests and weak convergence of the gradients, then exhaustion using integrability of $|u_+|+|\nabla u_+|$ on a slightly larger length bound. Thus $-F_{u_+}(\eta)=\int\eta\,d\nu$. In combination with (8) this gives $F_{u_+}(\eta)-F_{u_-}(\eta)\ge0$, proving (7).

## 4. Turning the sign into a direction in the plane

Identify a real vector in the plane with its complex coordinate. For a unit direction $e$ let $\ell_e$ be the real row on contacts defined by
$$
                      \ell_e N\xi=\Im(\bar e\xi)
                              \qquad(\xi\in\mathbb C).             \tag{10}
$$
The row is Lipschitz in path distance by Section 2. Extend its entries with the same Lipschitz bounds to the reached fluid, using the infimum of boundary values plus the bound times distance, clipped to their ranges. We may restrict the boundary values to a length bound strictly larger than all the cutoffs considered and still with slack. These extensions have bounded ordinary gradients in the fluid. For constant or variable rows $q=(q_1,q_2)$ put $F(q\eta)=\sum_i F_{U_i}(q_i\eta)$.

We claim the exact identity
$$
                      F(\ell_e\eta)=\int_\Omega D_e\eta             \tag{11}
$$
for every cutoff as above. Here $D_e$ is the ordinary directional derivative. We include the flux calculation. On an oriented open arc of a small square perimeter in the fluid with both ends on $L$, use a single lift accessed from a point on the arc with length slack. Write $l$ for its length, $I_0=\int_{\rm arc}(1+|\nabla U|)\,dl$, and use integrable arcs. By (2)–(3) and regular coordinates $(z,U,Q)$ the state oscillates by $O(I_0)$ and has endpoint change $O(l)$ since $U$ vanishes at both ends. For a whole closed fluid perimeter the same holds by single valuedness of $U$. With coefficients at the starting point, (12)–(13) of III, **before** setting the leading term to zero, give
$$
           \Delta w=T\Delta z+O(lI_0),\qquad
           \int_{\rm arc} U_z\,dz=C\Delta z+\mu\Delta w+O(lI_0).
$$
Indeed $\Delta Q=G_{\rm start}\Delta z+O(lI_0)$, hence $\Delta P=\mu J_{z,w}\Delta w+O(lI_0)$ by the frozen change of variables. Use the equal endpoint values of $U$ for the first assertion. For the second integrate $U_z\,dz=d(P(z,\bar z))-P_y\,d\bar z+\overline{P_y}\,dz$.

Twice the imaginary part gives the outward flux for a positively oriented perimeter. On an open arc its main term is $N\Delta z$. On closed perimeters it is zero. Since $\eta,\ell_e$ oscillate by $O(l)$ along the arc, the flux of $\eta\ell_e$ against the normal derivatives differs from the integral of $\eta e\cdot n$ by $O(lI_0)$, using (10) and $e\cdot n\,dl=\Im(\bar e\,dz)$. For a closed perimeter the latter integral is itself $O(l^2)$.

Now tile by squares of side $h$ as in III, Section 3. Apply Green's formula to the squares wholly in the fluid meeting the cutoff support and apply the divergence theorem there to $\eta e$. The omitted volume terms on squares meeting $L$ tend to zero by finite energy and bounded gradients of the weights, integrating only on fluid portions. Interior edges cancel. The remaining error is bounded by a constant times
$$
      h\sum_{\rm grid\ lines}
           \int_{\{d<s_2,\ {\rm dist}(z,L)\le2h\}}
                                    (1+|\nabla U|)\,dl ,
$$
with a slightly larger bound $s_2<r$. Indeed sum the arc errors over perimeters meeting $L$, with shared edges between these squares canceling as well. Every arc needed has short access from the support. A translate with bound at most twice its mean exists by Fubini, and the mean tends to zero by integrability on the fluid. This proves (11).

At the reference contact take any closed subarc of directions satisfying
$$
                       \Im(\bar e\,N^{-1}b)>0 .                    \tag{12}
$$
After shrinking the neighborhood, all rows $\ell_e$ in (10), including their extensions, are in the interior of the cone of nonnegative combinations of two **fixed** independent rows $\ell_1,\ell_2$ with $\ell_i b>0$ at the reference contact. Indeed on the chosen compact arc (12) holds with uniform margin. Enlarge its image cone slightly inside that open half-plane and keep the variations uniformly small, extending entries by clipping as above. Both coefficients in these combinations can be taken uniformly positive and are locally Lipschitz with bounded gradients. By (7) for the two rows, (11) now gives
$$
                       \int_\Omega D_e\eta\ge0
                           \qquad(\eta\ge0).                       \tag{13}
$$
If equality holds for one of these directions for $\eta\ge0$, $F_{U_i}(\eta)=0$ for both entries. Indeed the two positive functionals $F_{\ell_i U}$ applied to the respective coefficient times $\eta$ must both be zero. Each dominates a positive constant times $F_{\ell_i U}(\eta)$ by (7) and the coefficient lower bound. Independence finishes the assertion.

## 5. The boundary is a graph with a prescribed tangent

First we show what (13) implies for short movements in direction $-e$. Use a length cutoff $f=\chi_0(d)$, one on a smaller reached set, zero beyond a slightly larger length and with $\chi_0$ Lipschitz of constant $M$. Extend $f$ by zero outside the fluid. For a smooth nonnegative test $\psi$ in the plane, (13) with $\eta=f\psi$ gives
$$
                          D_e f\le M
$$
in distributions on the plane, since the ordinary derivative of $f$ in the fluid is bounded by $M$ in modulus. Thus if a small open ball has $f=1$, on its translate by $-\lambda e$ we have $f\ge1-M\lambda$ almost everywhere for $\lambda>0$. This follows by convolution with a nonnegative smooth approximate identity, integration along the straight segments and passage to the limit on the translated ball.

For $\lambda<1/(2M)$ the translated ball in fact misses $L$ and is entirely in the reached fluid, provided we work inside the rim as we do here. To see this, the ball is almost entirely in the reached set up to the larger length bound. A second cutoff equal to one through that bound, with support still inside the allowance for (13), is therefore one almost everywhere in the ball, and everywhere in its fluid by local continuity. Use this second cutoff times any smooth nonnegative test supported in the ball. The integral in (13) is zero since it is the integral of an ordinary derivative on the whole ball. By the equality assertion both fluxes vanish. The zero extensions of the two entries, multiplied by the larger cutoff, belong to $H^1$ with the expected gradients by III, (10). Hence the weak Helmholtz equation holds in the ball, first using nonnegative tests and then all tests by linearity. The analytic solutions there agree with the fields throughout its fluid. If the ball met $L$, take a very close fluid point and the segment to a nearest point of $L$ inside the ball. This gives analytic extension along an access with slack, impossible by Section 1. This proves the asserted exclusion.

In particular, from any fluid point strictly inside the smaller length bound all sufficiently short segments in the cone of directions $-e$ miss the material, with a uniform length allowance. They give ordinary short accesses from the same point. Translate the reference contact to zero and rotate so that $N^{-1}b$ there is positive horizontal. Take the closed cone about the upward vertical consisting of increments $(v,h)$ with $h\ge |v|$. Its unit directions are among the allowed $-e$ by (12). We can keep the reference access well inside the first length bound by starting sufficiently late.

In a sufficiently small square centered at zero the upper boundary of the material seen from above is a Lipschitz graph on an interval. Here are details. Take a small $a>0$ and columns $|x|<a$. The points $(x,2a)$ have short access up the cone from a sufficiently late point of the original access. Going down from them, each column must hit by height $-2a$ since otherwise a short upward cone segment from its bottom would contain zero. All path bounds have slack by taking $a$ small. The first heights $g(x)$ obey $|g(x)-g(x')|\le |x-x'|$, since otherwise an upward cone segment from just above the lower hit reaches the higher one. In particular $g(0)=0$, since the original access to zero excludes a hit strictly above it. Use a smaller interval to leave room above the graph.

Choose lifts by vertical access from the top. These are consistent in the fluid above the graph by local continuation and variation of the vertical paths. The state extends continuously to the graph by uniform continuity and short connectors there. Its values on the graph are Lipschitz by the endpoint estimate of Section 2, since adjacent points admit connectors just above the graph of length $O(|x-x'|)$, allowing endpoints by limits.

At every differentiability point of $g$ the tangent is parallel to $N^{-1}b$ evaluated at that contact. Indeed restart the argument of Sections 3–5 at that contact. Every direction $v$ with $\Im(\bar v N^{-1}b)<0$ permits short fluid segments in direction $v$ from points just above it, by using $e=-v$ in (12). The starting points here can be taken on the final vertical access. A direction strictly below the tangent would meet the graph by differentiability and continuity, starting sufficiently close to the graph relative to the segment length. Thus the entire open half-plane of allowed directions is in the closed upper tangent half-plane, forcing equality of their bounding lines.

Finally the endpoint comparison of Section 4 with errors $o(|x-x'|)$, by uniform continuity on the short connectors, gives for the graph state $X=(z,w,P)$ including the angular derivative histories
$$
 \frac{dX}{dx}=H_\xi(X),\qquad
          \xi=1+i g'(x),\qquad
          g'(x)=\frac{\Im(N^{-1}b)}{\Re(N^{-1}b)}
                                                                    \tag{14}
$$
almost everywhere. The denominator stays positive after shrinking. Here $b$ in (14) means the derivative at that graph point. To interpret the differential identity for the histories one can use the integral form: on consecutive subintervals the increments are $H_{\Delta z}$ at the left state plus a uniform $o(|\Delta x|)$ in the bidisk norm. Sum over partitions and use the integral representation of the scalar Lipschitz graph. The right side of (14) depends real analytically on the state by (2)–(5). The integral solution is real analytic by local analytic ordinary differential equation uniqueness, or Picard iteration after complexification. In particular $z(x)$ has nonzero derivative and $w(x)$ gives a holomorphic function of $z$ through the graph. It agrees with the fluid $W$ since the difference has zero continuous boundary values and extends by zero across the straightened analytic arc by Morera's theorem. Equation (2) then extends the histories, contradicting Section 1. This proves the local claim.

## 6. Completing the one-wave argument

We detail the dependence on the number of rows in the earlier arguments. Keep just the two real rows at the limiting incidence. A nonzero real combination of the two cannot vanish in an open fluid set on the original continuation, since in the true exterior its incident part is a nonzero sinusoid and its scattered part decays. The frozen holomorphic derivatives have no nontrivial constant real relation as functions of $w$, by the backward history argument of [the straight segment proof](straight-zero-segment-at-limiting-pairs.md), Section 3. Indeed an annihilating combination has constant frozen history, giving the edge identity with that fixed history, hence constant history back to the rim and a vanishing physical row. The same independence persists sufficiently close to the mark by finitely many evaluations. Extra coordinates supplied by the angular family in I use no new incident data.

1. **Isolated frozen zeros.** In IV, Section 1 the two harmonic functions at fixed $z,Q$ suffice. If their common zero is isolated, work in a disk containing no other common zero and no boundary zero. Finiteness there for nearby parameters follows from the scalar harmonic branches and maximum principle as in IV. The rectangle argument uses the two extra coordinate rows, the subsequence of contacts with $U\to0$ and avoidance of the common zeros. The two-sign argument there uses the first cosine row, I, Section 6 uses its actual approximants with zero traces, and the second rectangle argument gives the controlled neighborhood. Thus isolated zeros on a positive length set of good stops would give such a neighborhood. The same control holds locally if one already has confinement in a small disk around an isolated zero as in V, Section 1.
2. **Contradiction with that control near an isolated zero.** The claim just proved replaces the use of III, Section 2 for independent columns in IV, Section 3. For dependent columns the remaining proof of IV, Sections 3–4 is unchanged. At rank one use a regular scalar graph and the first derivative order at which the other row fails to vanish on it, minimizing this order over nearby contacts. The preceding derivative and the scalar entry are two independent contact equations. At rank zero throughout, use the two parts of the preceding edge derivative as there. The differentiation argument of II uses two such equations, the extra coordinates and the impossibility of extension. At rank one the fixed-line contradiction in IV needs just one nonzero row killing a real line in $\mathbb R^2$, available by the independence above. The flux and derivative iteration use the extra coordinates and the two limiting entries. Thus the controlled neighborhood at an isolated zero is impossible. These steps also give the isolated-zero implication at any reached contact used in V, Section 1. In particular almost every good stop has a common harmonic arc.
3. **Excluding motion along the common arcs.** Apply V, Sections 2–4. To justify the row count, the lowest order $m$ terms on a common zero ray are real multiples of one another. With two rows one can cancel that order by a nonzero combination, and by independence the result has finite order $h>m$. Its leading term has both signs in every complementary sector as used in V. The countable rational combinations all have genuine rivals at $t_j$ with zero trace. In a regular arc patch there is one other row to evaluate on the first scalar zero graph. A nonzero $z$ derivative of some such evaluation follows by the same two-order calculation in the straight segment proof: the two values along the arc span $\mathbb R^2$ by independence, so two entries of different first orders after a real row change suffice. This supplies both forbidden segment directions for [the energy estimate](energy-at-a-free-zero-edge.md). The stream calculation uses one entry and extra coordinates. Consequently V gives a controlled neighborhood with common arcs at all contacts.
4. **The final graph.** In that neighborhood the case $\mu=0$ at every contact is excluded by the edge derivative argument just described. Near any regular contact use the one remaining row on the scalar zero graph as in step 3. This gives the cone estimate of V, (8). V, Section 5 excludes a graph with dense gaps by the closed-loop flux calculation. On an interval of contacts the two-order calculation forces straight segments. The [reflection proof](finite-reflection-lines-at-limiting-pairs.md) uses only the two rows of the first wave after the straight segment identity, so the physical graph contains a straight interval. Odd reflection gives the forbidden extension.

This excludes the accumulating sequence and proves (1).

**What worked.** An actual competitor separates the limiting material from the access. Its slightly different incidence determines the sign in (6) and hence the sign of the boundary flux. The real and imaginary parts of the limiting field with independent free derivatives turn that flux into ordinary directional derivatives by (11), even when the limiting material has no known perimeter bound. The resulting graph has its tangent prescribed by the angular derivative.

**What remains.** The argument needs a sequence of distinct directions for a fixed obstacle. It cannot rule out a single isolated competitor matching two prescribed directions. The proof is planar. [Finite calculations](check_exceptional_incidence.py) check the signs, change of determination, and tangent formula. They do not test the compactness or continuation arguments.
