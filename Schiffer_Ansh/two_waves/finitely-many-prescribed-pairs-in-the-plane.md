# Finitely many exceptional prescribed pairs in the plane

Let $D$ be a fixed nonempty bounded planar sound-soft obstacle of class $C^2$ with connected exterior. It may have several components. Fix $k>0$.

**Theorem.** There are only finitely many ordered pairs $(d_1,d_2)$ of distinct directions in $S^1$ for which there exists another admissible obstacle $K\ne D$ satisfying
$$
             u^\infty_K(\hat x,d_j)=u^\infty_D(\hat x,d_j)
                  \qquad(\hat x\in S^1,\ j=1,2).
$$
Here $K$ is also bounded, sound-soft and of class $C^2$ with connected exterior. It can change with the pair. There is no uniform size, boundary regularity norm, or component bound on these competitors.

**Corollary.** There exists $\delta(D,k)>0$ such that **every** pair with $0<|d_1-d_2|<\delta(D,k)$ identifies $D$. Also, except for finitely many rotations $T$ of the plane, $(d,Td)$ identifies $D$ for **every** $d$. Include the identity among the excluded rotations.

Indeed take the minimum separation over the finite set if nonempty, and exclude the rotations taking the first member of a bad pair to the second. The separation need not be known from the a priori information. Neither conclusion rules out an isolated bad pair.

Here is the proof. We use the following earlier notes in this directory.

* [Finitely many limiting directions](finitely-many-limiting-directions.md), Sections 1–2, gives the strip of paths.
* [The common null vector proof](terminal-null-vector.md), Sections 1–3 and 6, gives continuation, two auxiliary coordinates, and the planar separation argument.
* [All derivatives](all-derivatives-at-limiting-pairs.md), Sections 1, 3 and 4, gives the rectangle estimate and the geometry after a cone bound.
* [The common harmonic arc](common-harmonic-arc-at-limiting-pairs.md), Sections 1–4, gives the propagation in a value disk, the impossibility of physical continuation at a contact, and the exclusion of isolated joint zeros under local control of the lifts. This last exclusion also uses [dependent derivatives](dependent-derivatives-at-limiting-pairs.md).

We give the details of how the hypotheses are met below. In particular one cannot simply assume continuity of stopping times or bounded derivatives of the inverse graph.

## 1. What a sequence of pairs would give

Suppose there are infinitely many pairs. Pass to distinct pairs converging in the compact product of circles. Each projection can be taken individually distinct, by the [finite list for one incidence](../scratchpad/finitely-many.md) and [finiteness of the matching directions for two fixed different obstacles](two-prescribed-eigenspaces.md). For each pair use one common competitor. Apply the reduction to a single changed component of $D$. Its outer rim is analytic. The competitors inside converge in Hausdorff distance to closed material $L$ separated from that rim. Write $\Omega$ for the limiting fluid accessible from the rim inside this component.

Use four real rows, the real and imaginary parts at the two limiting angles. When the angles coincide take the second two rows from the angular derivative, using divided differences for the approaching pairs. Opposite directions are allowed. The rows are linearly independent over the reals in the original exterior, including in these two cases, by Section 2 of [dependent derivatives](dependent-derivatives-at-limiting-pairs.md).

There is a positive length set of good finite stops in the strip of the first reference. Length here refers to a real parameter labeling continuation paths, with no exceptional set permitted in the statement of the theorem. Choose stops where the [common arc theorem](common-harmonic-arc-at-limiting-pairs.md) holds. We will discard one further set of labels of length zero. Write $b$ for a stop, $z_b\in L$ for its physical endpoint and $w_b$ for the endpoint of the free complex variable. The arriving path has finite physical length. The local state is $(z,w,P)$, where $z=x_1+i x_2$, $w=W(z)$ on each continued chart, and $P$ is a vector of holomorphic functions of two trial variables $x,y$. With anchor $z_0$, edge $A$, $p=k^2/4$, and $J(x,y)=\sum_{n\ge0}(-p x y)^n/(n!)^2$, the formulas are
$$
 \begin{aligned}
       dP(x,y)&=\mu J(x-z,y-w)\,dw,\qquad
       \mu=A'(w)-P_y(z_0,w),\\
       P_{xy}&=-pP,\quad P(z_0,w)=A(w),\\
       R&=\Re P(z,\bar z),\qquad C=(P_x+\overline{P_y})(z,\bar z),\\
       dR&=\Re(C\,dz+\mu\,dw).
 \end{aligned}                                                       \tag{1}
$$
The physical rows are $-2R$. They solve the Helmholtz equation. The history starts at zero. The equation $P_{xy}=-pP$ follows also from the kernel. Norms can be taken on a large closed trial bidisk with evaluations in its interior.

Hold $z$ constant and solve the first equation from history $Q$ at $w_b$, writing the resulting history as $\Phi(z,w,Q)$. On actual paths use
$$
     P=\Phi(z,w,Q),\qquad dQ=G(z,w,Q)\,dz,\qquad
     G=-(\Phi_Q)^{-1}\Phi_z=O(|w-w_b|).
                                                                    \tag{2}
$$
The first equation in (1) is linear with bounded analytic coefficients locally. The inverse in (2) exists by the reverse flow. We may reanchor (2) at any nearby free coordinate. In particular $Q$ changes by at most a constant times physical length even for rapid motion of $w$. Define
$$
       F(z,Q,t)=\Phi(z,t,Q)(z,\bar z).
                                                                    \tag{3}
$$
For fixed $z,Q$ this is holomorphic in $t$. The common arc theorem gives $R_b=0$ and an analytic arc of zeros of $\Re F(z_b,P_b,t)$ through $w_b$.

We need four other facts from the cited arguments.

1. Add two real rows from the whole angular family chosen as in Section 2 of the common null vector proof. A fixed real linear normalization of their physical values, translated to vanish at $b$, gives a complex function $Y$. At fixed $z,Q$ the map $w\mapsto Y$ has derivative the identity at $b$. Use the real analytic coordinates $(z,Y,Q)$. Work in small nested disks of $Y$ about zero. Histories in (2) include the extra rows. Parameter sequences have compact subsequences on a slightly smaller trial bidisk by boundedness on a larger one.
2. From late arriving marks we can continue in $\Omega$ as long as length is small and $Y$ stays in the chart. Interior points cause no obstruction. The physical functions $R,Y$ are single valued on this reached set even if the lift changes around loops. On a finite length access ending on $L$ in the chart at least a subsequence has $R\to0$. These are the conclusions of Section 3 of the common null vector proof **before** the quadratic test. They use angular analyticity and agreement at the approaching angles on each compact access. The nonzero value at some angle needed there persists in a sufficiently small chart. If the state converges at such a contact, analytic continuation of the first cosine physical row through it along the access is impossible by Section 2 of the common arc proof.
3. We use the propagation statement of Section 1 of the common arc proof. For starts with convergent parameters, consider the set of limiting $Y$ values reached along added paths of length tending to zero, allowing subsequences. One may restrict the paths to the value disk and impose a strict open condition on the physical values. At the limiting $z,Q$ regard $R$ as a function of $Y$ using (3). On each connected open region satisfying the strict condition, avoiding $R=0$ and the limiting starting value, the set of limits is either empty or the entire region. The proof uses a rectangle avoiding the joint zero set at a point of first tangency to a missing disk. It does not require that the whole joint zero set be discrete. Removing the one starting value does not disconnect an open connected planar region. We always leave room to append paths of length tending to zero.
4. Every nonzero real linear combination of the four entries of (3) at $b$ is nonconstant in $t$. Otherwise its derivative, the corresponding frozen $\mu$, vanishes identically by $J(0,y)=1$. The frozen history in that row is constant, so its edge derivative agrees with the trial derivative of that constant history. Continue this edge identity back on the arriving path. The fixed trial history is defined on the whole required bidisk. By uniqueness in (1) the actual history in the row is constant back to the starting rim, hence zero. The same identity on a regular open patch would make the real total field vanish there, contradicting independence. This nonconstancy for all real combinations persists in a neighborhood, since finitely many real and imaginary Taylor coefficients of positive order already have full real span.

## 2. Small physical values, including near material

We first prove that for almost every remaining $b$, on paths of length tending to zero from marks tending to $b$, confined to a fixed sufficiently small value disk, **$R$ tends uniformly to zero**. We do not yet claim this for $Y$.

Use the limiting free variable in (3). Let $m$ be the least order of a nonconstant term among the four entries at $w_b$. By taking a local holomorphic coordinate $\zeta$ centered there, the real part of one row is $\Re\zeta^m$. Its zeros are $2m$ rays. In a small disk the common zeros consist of the center and some of these rays, by analyticity on each ray. Choose a nonzero constant real row $\ell$ annihilating the complex coefficient of order $m$ in (3). This imposes at most two real constraints on four coefficients. The first varying term of $\ell F$ then has order $n>m$ by fact 4. In each open sector between consecutive rays its real part takes both signs along fixed interior radii near the center, since $\pi/m>\pi/n$.

Suppose the assertion fails. Work in a $Y$ disk so small that the corresponding closed set in the $\zeta$ coordinate is contained in a strictly smaller disk than the one used for the rays. Leave room in the original value chart for the entire ray disk. Some paths as above reach a fixed positive $|R|$. For each sufficiently small $H>0$ we claim that arbitrarily short extensions from late marks reach $\ell R>2H$ while keeping $\ell R>-H/8$, and likewise for $-\ell R$. Choose fixed rays in every sector on which the desired signed value increases from zero to more than $2H$. Stop the original paths at first reaching $|R|=\epsilon$, with $\epsilon$ small after $H$, and pass to a limiting value. The path so far has $|\ell R|<H/8$. The limiting value is off the joint zeros. Its inward radial segment down to any positive radius stays off those zeros and satisfies $|\ell R|<H/8$ for sufficiently small $\epsilon$. Indeed otherwise a limit as $\epsilon\to0$ would be a common zero whose radial contraction was not a common zero. If needed, move slightly off a noncommon ray first. A small circular arc inside the chosen sector now connects to the desired radius and then to the target. Apply fact 3 to the resulting open sign region. This proves the claim, for either sign separately.

The set of labels with these two extensions has length zero. Here are details concerning the choice of row. All the strict estimates can be weakened to reaching $H$ while avoiding the opposite level $H/4$, for one rational row close to $\ell$ and rational $H>0$, by boundedness on the chart. Use countably many choices and restrict to one with positive outer length if possible. Apply Section 6 of the common null vector proof. Start the final tracks on a common small disk where the row is small, take many disjoint tails with distinct endpoints, and append the two signs alternately in cyclic order in disjoint tiny endpoint neighborhoods. For a single sufficiently late competitor the inequalities transfer to its corresponding real combination by compact avoidance. This uses the actual divided differences in case of coalescence. The row satisfies the real Helmholtz equation with zero boundary values both at the rim and on the competitor. Thus the uniform bound there on the number of superlevel components above $H/2$ reaching $H$ applies for each sign, independently of the size of the coefficients in the divided difference. Two positive and two negative tracks with alternating starts can then be joined by disjoint same-sign connections, contrary to planar separation. This proves the assertion.

Fix one such $b$. We record a useful strengthening on a **fixed** small neighborhood. Choose an outer $Y$ disk in the preceding assertion. Within it choose a small free coordinate circle about $w_b$ on which each of the four scalar real parts has only simple zeros. Such circles exist by the leading harmonic terms. Fix an inner $Y$ disk whose closure maps strictly inside the circle. For all parameters sufficiently close to $z_b,P_b$, each positive or negative component of a scalar real part meeting the inner disk connects within the outer disk to a value of that sign of magnitude greater than a fixed $c>0$. Indeed the maximum principle forces a nonempty arc of the indicated sign on the circle in the closure of the component, by taking its part inside the circle. The connected sign arc belongs to the same open sign region when one allows points of the circle. Simplicity and compactness give a uniform lower bound on the maxima of the absolute values on these finitely many arcs under small perturbations.

Take a late starting mark and a small upper bound on path length from it, with the remaining original length less than a quarter of the bound. On all these paths confined to the outer disk we have $|R|<c/2$, by the assertion just proved. The necessary uniform parameter closeness follows from (2). We call the difference between the length bound and the length used the slack. Decrease the chart or use smaller concentric inner disks freely, keeping positive margins. We have the following two conclusions.

* On added paths of length tending to zero inside the inner disk, from any starts with fixed positive slack, the oscillation of $R$ tends uniformly to zero. Otherwise pass to convergent parameters and endpoints and use fact 3 with no sign constraint. A varying limiting $R$ supplies a nonzero scalar value away from the limiting starting point in the value plane. Propagation in that sign region reaches magnitude greater than $c$, a contradiction. In particular any nonconstant limiting trace in the inner disk lies in the joint zeros. For this last assertion, even if $R$ has constant nonzero limit, use two distinct limiting $Y$ values and the same propagation.
* Uniformly with these margins, $R\to0$ on approach to $L$. Append a segment to a nearest point of $L$. If the segment leaves a slightly larger inner disk, a subsequence with nonzero initial limiting $R$ contradicts the preceding nonconstant-trace assertion up to first exit. Otherwise use the subsequence at contact in fact 2 and the oscillation estimate.

Here and below paths to the starts can have arbitrary shapes. All smaller charts have space to take the slightly longer paths used in fact 3. The inverse coordinates and all the estimates are local, so no global determination of $W$ is implicit.

## 3. No fast motion along a zero arc on a straight segment

We prove that, with positive slack and inside a smaller inner disk, the oscillation of $Y$ on **straight fluid segments** tends uniformly to zero with their lengths. The issue is that a nonconstant limiting trace could stay on a common zero curve, where the rectangle estimate alone gives no contradiction.

If this fails, take a sequence of such segments, convergent starting parameters and two separated limiting $Y$ values. By Section 2 the limit of $R$ on the segments is zero. By passing to subsegments we may arrange a transition inside a small chart at a regular point of the limiting zeros. For detail, the compact connected images have a connected Hausdorff limit containing more than one point. In the free variable a nonconstant harmonic scalar row has only isolated critical points, and the value coordinate change is regular. Take a regular point of that limit and pass from near it to a fixed small distance from it on the segment. At fixed limiting parameters the scalar zero is one smooth arc there.

Let $u$ be the chosen actual scalar entry of $R$. Choose $v$ to be a real linear functional of $Y$ plus a constant such that in the frozen free plane at the chosen point its differential equals that of the harmonic conjugate of $u$, and its value is zero. This is possible by fact 1. In a small rectangle $|u|<a,\ |v|<a$ the change of value coordinates is regular for all parameters in use. In physical coordinates we have, for $J_0$ rotation by $+\pi/2$,
$$
     |\nabla v-J_0\nabla u|\le \tfrac14|\nabla u|+C_0,\qquad
     |\nabla u|^2+|\nabla v|^2\le C_1\det D(u,v)+C_2.               \tag{4}
$$
Indeed the derivatives from $z,Q$ are bounded by (2). The terms from $w$ are pulled back by the conformal differential of $W$, possibly zero. The first inequality follows by shrinking and the second by absorption. Both functions are single valued. On a subsegment of length $s\to0$ we may now take $|v|<a/4$ with separated limiting endpoint values of $v$, by regularity on the limiting arc. The limiting difference of the imaginary parts of (3) in the row $u$ at these ends is nonzero too, since the harmonic conjugate is strictly monotone there.

From this subsegment allow paths of length $<100s$ staying in the open rectangle. Denote their reached open physical set by $G_s$ and the infimum such length by $d$. All parameters $z,Q$ remain close to the limiting ones, so leaving the coordinate chart before reaching a side is impossible. We have
$$
                 M_s=\sup_{G_s}|u|\longrightarrow0               \tag{5}
$$
by Section 2. Thus the $u$ sides never intervene for small $s$. The function $d$ is locally 1-Lipschitz by appending straight segments. Integrals count physical points only once.

**Energy.** For a Lipschitz cutoff $\chi(d)$ equal to one for $d<50s$ and zero for $d>75s$, with $|\nabla\chi|\le C/s$, and a smooth $\eta_1(v)$ equal to one for $|v|\le 3a/4$ and supported in $(-a,a)$, integrate
$$
      d\big[(u-\epsilon)_+\,\chi^2\eta_1(v)^2\,dv\big].
$$
Here $d$ on a differential form is exterior differentiation. The integration is of the resulting two-form over $G_s$ and gives zero by Stokes' formula. This form has compact support in the reached fluid. At a material limit use uniform vanishing from Section 2. At an interior fluid limit, append segments from the approaching points to that limit. Exiting the rectangle in this vanishing length would give a nonconstant limiting $Y$ trace starting at $u\ge\epsilon$, impossible by Section 2. Thus the limit is reached in the fluid with slack. This argument also works for signed truncations and smaller cutoffs below.

Since $d\eta_1(v)\wedge dv=0$, the only cutoff derivative remaining is that of $\chi$. Use (4), bound the right hand side by $2M_s\int\chi\eta_1^2|\nabla\chi||\nabla v|$ on $u>\epsilon$, and absorb. Apply the same calculation with $\min(u+\epsilon,0)$ and let $\epsilon\downarrow0$. The nontrivial real analytic solution $u$ has a zero set of area zero. The whole region lies in a disk of radius $101s$, so $\int |\nabla\chi|^2\le C$. We obtain
$$
  E_s=\int_{\{d<50s,\ |v|<3a/4\}} (|\nabla u|^2+|\nabla v|^2)
                   \le C(M_s^2+s^2)=o(1).                         \tag{6}
$$

**Flux across the segment.** Take $H=\chi_0(d)\eta(v)$ with the length cutoff one up to $10s$ and zero from $20s$ on, derivative bounded by $C/s$, and $\eta$ one up to $a/4$ in absolute value and supported in $(-a/2,a/2)$. Both cutoffs take values in $[0,1]$. Extend $H\nabla u$ by zero to the plane. Its distributional divergence is a measure of total variation $o(1)$. To see this, start with the positive part truncated at a positive regular value $\epsilon$. The interior terms on $u>\epsilon$ cost at most
$$
              C(s^2 M_s+\sqrt{E_s}+E_s)
$$
in $L^1$, by $\Delta u=-k^2u$ and (6). The level term has one sign, being $H|\nabla u|$ times arclength. Its mass is bounded by the same quantity since the integral of the full divergence of the compactly supported vector field vanishes. Use the negative truncation as well, then pass to the limit against smooth tests by (6). This proves the measure assertion.

Write $a_1,a_2$ for the segment ends. Use the angle
$$
                   \theta=\arg\frac{z-a_1}{z-a_2}
$$
bounded by $\pi$, with jump of magnitude $2\pi$ across the open segment. Integration by parts gives, up to orientation,
$$
      2\pi\int_{[a_1,a_2]}\partial_\nu u\,dl
         =\ \pm\left(\int\theta\,\operatorname{div}(H\nabla u)
                    +\int H\nabla u\cdot\nabla\theta\,dA\right).    \tag{7}
$$
Here $\nu$ is a fixed unit normal and the gradient on the right is taken off the cut. Indeed $H=1$ on a neighborhood of the compact segment for each fixed $s$. Integrate there with small endpoint disks omitted, using smoothness near the ends, and use the distributional identity away from the cut. The omitted boundary terms tend to zero at fixed $s$.

For clarity we bound the second integral even if the fluid has many gaps. For either endpoint $a_j$, in polar coordinates $r,\phi$ centered there the integral for $\arg(z-a_j)$ is
$$
                 \int \frac{dr}{r}\int H u_\phi\,d\phi .
$$
For almost every circle decompose $G_s$ on it into intervals of angles, or take the full circle. On each interval $I$ meeting the support of $H$ use the oscillation of $H$. Where it varies its derivative is bounded by
$$
                        C(r/s+|v_\phi|).
$$
Only the part in the region of (6) enters this bound. If an end has limiting $H=0$, bound $\sup_I H$ by the integral of this derivative bound on the active part. Otherwise, at both ends $u$ tends to zero, and one can subtract a constant from $H$ in $\int_I H u_\phi$. The same subtraction works on a full circle.

Here are details for the subtraction when an interval goes outside the energy region. The function $H$ has finite variation along the interval by (6) and the displayed bound. If its infimum is zero use the supremum estimate directly, integrating $|u_\phi|$ only on the support. If the infimum is positive the entire interval is in the region of (6). At an end in the fluid, the circle itself gives continuation with slack from a nearby point since the values are bounded away from the cutoff sides, so a genuine end must lie on $L$. There $u\to0$ by Section 2. The full circle has equal endpoint values. This proves the alternatives.

Summing and using Cauchy–Schwarz in the angular variable gives
$$
 \left|\int H u_\phi\,d\phi\right|
 \le C\left(\frac{r}{s} e(r)^{1/2}+e(r)\right),\qquad
 e(r)=\int_{\text{region of (6) on the circle}}
                         (|u_\phi|^2+|v_\phi|^2)\,d\phi .
$$
In detail the products of the two interval integrals are bounded by the product of the corresponding sums, and the total angular length is at most $2\pi$. We have $\int e(r)\,dr/r\le E_s$. Since $H$ vanishes for $r>22s$, the result after radial integration is $O(\sqrt{E_s}+E_s)$. This handles the endpoint singularities without a logarithmic loss. Equation (7) now gives flux $o(1)$.

On the actual segment let $S=P(z,\bar z)$ in the chosen scalar row. By (1),
$$
             d\Im S=\Im(C\,dz+\mu\,dw)+O(|dz|).
$$
The first term evaluated along the segment is the normal derivative of $u$ times arclength for one of the two orientations, by holomorphicity of $W$ and (1). Therefore $\Delta\Im S=o(1)$ between the ends. This contradicts the strictly separated conjugate values from (3), since $z,Q$ have the same limits at the two ends. The segment estimate follows.

Consequently any fixed finite number of straight pieces of total length tending to zero has vanishing state oscillation, with the stated slack. If starting well inside the smaller chart, apply the estimate up to first exit to see that sufficiently short such paths cannot exit. On each final straight access there is a limiting state, and $R=0$ there. We do not infer the same oscillation estimate for arbitrary paths with an unbounded number of turns.

## 4. Moving a common zero curve

Call a contact any convergent state at an end on $L$ reached with positive slack and with the values in the smaller chart. Include $b$. Use strict margins, so that sufficiently small extensions from late access points are permitted.

**Every such contact has a common arc.** If the joint zero were isolated, take a closed value disk around it with no other joint zero. Paths from marks tending to the contact with added lengths tending to zero cannot reach any fixed small radius in that disk. Otherwise Section 2 gives a nonconstant limiting trace in a discrete set. This conclusion concerns **all** paths. Take a sufficiently late mark and small length allowance there as in the last part of Section 1 of the common arc proof. Throughout the new neighborhood all paths are controlled. For all nearby parameters the joint zeros in the closed disk are finite, since the boundary misses them and a harmonic nodal arc cannot remain compact inside, as proved there. Thus the same short-path argument gives uniform state continuity with slack, by subsequential compactness. All hypotheses for the local contradiction in Sections 2–4 of that proof now hold. In particular the first cosine fiber is nonconstant, extension across a contact is impossible, the four rows are independent, and the single-valued extra coordinates are available. Those sections use no positive length assumption on this new contact. This excludes an isolated zero.

Choose a contact where the order $m$ of the first nonconstant term in the first cosine row in (3) is **minimal among these contacts**. In a small neighborhood this order stays $m$ at contacts. The zero branches of this scalar real part through the mark can be labeled continuously there. Indeed subtract the value at the mark, factor the power of the centered free variable, and take a local $m$-th root of the nonvanishing factor. The lower terms vanish at contacts. The branches are the images of fixed lines under the inverse coordinate, on uniform smaller disks. Among these contacts choose one with the smallest number of branches common to all four rows. After shrinking, each branch common at this last contact stays common at all nearby contacts. A noncommon branch stays noncommon by testing one point, and the minimum then forces the assertion. Write $e$ for this last reference contact. Choose one of its common branches.

At any regular point of a short subarc away from its center, intersect the scalar zero curve with a fixed transverse line in the free variable. For nearby parameters the intersection $t=t(z,Q)$ is real analytic by the implicit function theorem, since the derivative of the scalar real part along the line is nonzero. For each other row the functions
$$
                   B(z,Q)=\Re F_l(z,Q,t(z,Q))                    \tag{8}
$$
vanish at every nearby contact. We may use a compact regular subarc and parallel transverse lines, shrinking the neighborhood once. The benefit of (8) is that the actual terminal free coordinate does not occur as a separate argument.

We compute the first variation of these tests at a contact $(z,w,P)$, reanchoring (2) there, so the initial history at $w$ is $P$. Use $F(t)$ for (3) with this anchor. Vary $z$ by $\xi\in\mathbb C$ holding the initial history fixed. Then
$$
 D_z\Re F(t)[\xi]=
 \Re\left(C\xi-p\xi\int_w^t [F(v)-F(w)]\,dv\right).                \tag{9}
$$
To verify this, let $N_{xy}=-pN$ with $N(z_0,y)=A(y)$ and $N(x,w)=P(x,w)$. The corner agrees by (1). Integrating on rectangles and iterating gives existence and uniqueness, with factorial denominators in both variables. In particular $N$ is independent of the varying $z$. Write $P^t$ for the history frozen at the varying $z$. We have $P^t(x,t)=N(x,t)$. Indeed the difference $D(x)$ on this slice satisfies $dD(x)/dt=-p\int_{z_0}^x D(r)\,dr$ by (1) and the mixed equation, with zero initial value. At $x=z$ the change of the frozen history is independent of the trial second variable since $J(0,y)=1$. Thus
$$
           F(t)=P(z,\bar z)+(N-P)(z,t).
$$
Since $N-P$ vanishes on the initial horizontal edge, integrating its mixed equation gives (9).

Suppose the displacement $\xi$ gives zero derivative for **all** the tests (8) in this reanchored variation. Parametrize the common arc by $t=t(s)$ real analytically with $t(0)=w$, $t'(s)\ne0$, and write $F(t(s))=i f(s)$ with $f$ real. Along its regular subarc the motion of the intersection point adds $\Re(F'(t)\dot t)$ to (9). This belongs to the real line spanned by $f'(s)$ since $F'(t)t'(s)=i f'(s)$. The scalar creating the intersection also retains real part zero. Consequently for a real analytic scalar $\lambda$,
$$
  \Re(C\xi)+p\int_0^s \Im(\xi t'(r))(f(r)-f(0))\,dr
                        =\lambda(s) f'(s).
$$
Differentiate on that subarc to obtain
$$
           p\Im(\xi t'(s))(f(s)-f(0))
                  =\lambda'(s)f'(s)+\lambda(s)f''(s).             \tag{10}
$$
The three vectors $f-f(0),f',f''$ are independent on a dense open subset. Indeed the four scalar entries of $f-f(0)$ are independent by fact 4 and the holomorphic identity theorem. For any three, constant row operations on their analytic germs give distinct increasing leading powers. Their determinant with the first two derivatives has nonzero leading term by the Vandermonde determinant in those powers. Thus (10) forces $\lambda=0$ and $\Im(\xi t')=0$, initially on the regular subarc and the second identity on the full branch by analyticity. Returning to (9) gives
$$
        \Re(C\xi)=0,\qquad \Im(\xi t'(s))=0,\qquad
                D_z\Re F(t(s))[\xi]=0.                           \tag{11}
$$
In particular at least one test (8) has nonzero real derivative in $z$ at $e$ with the history anchored at $w_e$. Otherwise (11) would hold for both $\xi=1$ and $\xi=i$. If a nonzero displacement does preserve all the tests to first order, the entire common branch must be straight. Moreover the transverse intersections themselves then have **zero** first variation, by the last identity in (11) and transversality.

## 5. The physical contacts cannot have this geometry

Use (2) anchored at $w_e$ and one test (8) with nonzero derivative. Rotate physical axes so its derivative in $z$ at fixed initial history is a positive multiple of the vertical coordinate. For any two nearby contacts connected through the fluid by a path of length $l$ with the continued states sufficiently close to $e$ we have
$$
                         |\Delta z_{\rm vertical}|\le\epsilon l . \tag{12}
$$
In fact $G(e)=0$, so $|\Delta z|\le l$ and $\|\Delta Q\|\le o(1)l$ as the state neighborhood shrinks. Subtract the two zero values of (8) and use continuity of its first derivative. The constant $\epsilon$ can be arbitrarily small. Endpoints may be approached by two paths from a common start, reversing the first for comparison.

We spell out why the use of straight segments in Section 3 suffices here. Take a small square $[-h,h]^2$ centered at $e$ in the rotated physical coordinates. Choose a point of its original access with remaining length $<h/100$, with the entire remaining lift close to $e$. By Section 3, for sufficiently small $h$ all extensions from that point by at most twenty straight pieces of total length at most $100h$ stay in the desired state neighborhood until first hitting material. Apply the estimate up to a possible first exit, with strict margins as above. Ends of final straight pieces on $L$ have limits and are contacts in the neighborhood used in (8). Use $\epsilon<10^{-3}$. Every comparison below is between such paths or uses the known remaining original access.

At least one vertical direction from the point reaches a horizontal edge, since two first contacts would violate (12). Call this edge the top. It is entirely free by (12) compared with the original contact. Every first contact on a vertical column from the top has height of magnitude $<h/10$, by the same comparison. The set of columns meeting the closed material is closed, and the first heights on this set form a Lipschitz graph of constant at most one. Indeed if two heights differ by more than their horizontal separation, go just above the lower contact and move by a segment toward the higher one until first contact. The vertical displacement exceeds half the length for a sufficiently close start, contrary to (12) including the short initial access to the lower contact.

**Case of an interval of columns.** Over a smaller interval the region above the Lipschitz graph has consistent lifts by paths along the top and then down the columns. Neighboring paths give consistent analytic germs by continuation on their compact fluid parts. State values are continuous up to the graph, by the segment estimate on vertical tails and connectors just above the graph. Such connectors between nearby columns have at most three pieces and length bounded by a constant times horizontal separation in the limit. Denote the boundary parametrization by $z(x)$, where $x$ is horizontal distance. The trace $Q(x)$ in (2) is Lipschitz and satisfies
$$
           Q'(x)=G(z(x),w(x),Q(x))\,z'(x)
$$
wherever $z$ is differentiable. Indeed integrate (2) on those connectors and subtract the coefficient at the starting boundary point, obtaining an error of smaller order than their horizontal separation. This reasoning applies to any fixed nearby reanchoring. It needs no derivative of $w(x)$.

Fix parallel transverse sections through a compact regular part of the common branch at $e$. At a differentiability point of the graph, reanchor at its own $w(x)$, keeping that anchor fixed in the differentiation. The new $Q$ derivative is zero there. The frozen function is independent of where its flow was started provided the initial history is transported by the same flow. So all the tests (8) have zero derivative under the reanchored displacement $\xi=z'(x)\ne0$. By (11) every transverse intersection has derivative zero there. In a single fixed anchoring each intersection depends real analytically on $z,Q$, so is Lipschitz on the graph. It is therefore constant throughout the interval. Use two different sections. The difference of their two distinct constant intersections gives a fixed nonzero vector $\gamma$ parallel to the straight free branch at almost every graph point. By (11), $\Im(z'(x)\gamma)=0$ almost everywhere. The horizontal derivative is one in the rotated axes, so the graph has constant slope almost everywhere and is a straight line by absolute continuity.

The first cosine row vanishes continuously on this physical segment and solves the Helmholtz equation above it. Odd reflection gives analytic extension across a smaller segment. For example multiply the row by $e^{kx_3}$, reflect the resulting harmonic function across the plane, and restrict back to $x_3=0$. This contradicts fact 2.

**Case of dense gaps.** All the material in a smaller square lies on the Lipschitz graph. If there were two material points on one column at different heights, approach that column by empty columns. At each of the two heights move horizontally from an empty column toward the given point until first contact. Compare along the two short segments and the intervening vertical piece in the empty column. This violates (12) in the limit. Thus the columns have at most one point of material each. Short polygonal paths from the top reach all nearby fluid, using an empty column and the bottom edge when necessary.

We include the removability argument to track the path requirement. Continue around a small rectangular loop of perimeter $l$ in this fluid from any such access. Its state oscillation is uniformly $o(1)$ as $l\to0$ by Section 3 on four sides. Equation (2) gives $\Delta Q=\oint (G-G_{\rm start})\,dz=o(l)$. The extra $Y$ returns to its starting value, so the regular coordinates give $\Delta w,\Delta P=o(l)$ as well. For any actual row $U=2R_j$ and $S=P_j(z,\bar z)$, (1) gives
$$
                   U_z\,dz=dS-P_{j,y}\,d\bar z+\overline{P_{j,y}}\,dz.
$$
For a smooth test $\psi$ this implies $\oint\psi U_z\,dz=o(l)$. Integrate the first term by parts after subtracting the starting $S$, and in the other terms subtract the starting coefficients of the differentials. The net change and oscillation estimates give the assertion. Thus $\oint\psi\partial_\nu U\,dl=o(l)$, and $\oint U\partial_\nu\psi\,dl=o(l)$ by oscillation and the area estimate after subtracting a constant.

Partition the horizontal range around the test support by empty columns of mesh tending to zero. In each subinterval of width $a$ containing material take a rectangle of height $4a$ centered vertically at one of its graph heights. Its vertical sides miss the material and its horizontal sides do so by the Lipschitz bound. Work inside the square with room for these boxes. They have disjoint interiors, total perimeter bounded and total area tending to zero. All accesses and circuits use fewer than the allowed number of pieces. Green's identity off the boxes now gives $\int U(\Delta+k^2)\psi=0$ throughout the smaller square. The graph has area zero and $U$ is bounded. Elliptic regularity gives analytic continuation through the contact, again contradicting fact 2.

Both cases are impossible. This contradicts the existence of a sequence of distinct bad pairs and proves the theorem.

**What worked.** Small physical values alone allow motion along a common zero arc. The determinant estimate and the angular integrals in Section 3 control this motion on straight segments. Keeping the full curve in the variation, instead of just its value at one point, then forces any interval of physical contacts to be straight as well.

**What remains.** The proof depends on infinitely many matching directions at one fixed obstacle, including in the choice of the auxiliary rows. It gives no test that removes a single exceptional pair. In particular it does not establish a universal positive separation bound independent of $D$.

[Finite checks](check_planar_pair_finiteness.py) test the characteristic variation, the angular flux including a slit, the determinant bound and a critical zero example. These checks do not substitute for the compactness or continuation arguments.
