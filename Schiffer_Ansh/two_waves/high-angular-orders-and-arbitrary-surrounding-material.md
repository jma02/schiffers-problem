# Two waves near a four-dimensional annulus with arbitrary surrounding material

In the plane scale to $k=1$ and use sound-soft obstacles. We exhibit $a<b$ approximately
$$
          a=348.92654068,\qquad b=365.40328201,\qquad
                         c=b^2/a=382.65807538 .
$$
The gap has exactly **four** real Dirichlet modes at eigenvalue one, of angular orders 330 and 351. They include two even and two odd modes under central inversion. Thus neither multiplicity nor the parity count for opposite waves suffices to rule out a match. Section 5 certifies the radii and the zero count used below.

**Theorem 1.** For every $\delta>0$ there exists $\eta>0$ with the following property. Take central solids $K,W$ with radial graphs within $\eta$ of the constants $a,b$ in $C^2$, respectively. Take any common material $A$ satisfying
$$
             A\subset\{b+\delta\le |x|\le c+\eta\}.              \tag{1}
$$
Assume $K\cup A,W\cup A$ have $C^2$ boundaries and connected exteriors. Then **any two distinct incident directions** distinguish these obstacles by their full complex far fields. This includes opposite directions. There is no symmetry assumption, no uniform bound on the number of components or their curvatures, and no assumption on the sizes or locations of openings in $A$.

We use closed solids, with $K\Subset\operatorname{int} W$ by decreasing $\eta$. For any other prescribed $k>0$ apply the result in the coordinates $kx$. The positive tolerance is obtained by compactness. Only the radii, radial checks and angular zero bound use interval arithmetic.

The proof has two parts. First we use one real combination of the first wave at a potential contact while continuing **all four** fields. This prevents early contact on more than countably many rays, even if the scattered fields at opposite incidence tend to zero. Second we transfer at least 660 alternating signs to an exterior disk field whose trace derivative has exactly 632 zeros. A fixed inner curve, allowed to bend between selected rays, avoids any uniform thin-layer assumption.

## 1. The part of the annulus before the radius $b^2/a$

Here and in Sections 2–4 the radii may be general. Assume the only Dirichlet modes of eigenvalue one on $a<r<b$ have two distinct positive orders $p<q$. Take nonzero real radial factors $Z_j$ for $j=p,q$, so
$$
     Z_j''+r^{-1}Z_j'+(1-j^2/r^2)Z_j=0,\qquad Z_j(a)=Z_j(b)=0 .
$$
Write $c=b^2/a$. Assume
$$
       (Z_p(r),Z_q(r))\ne(0,0) \qquad (b<r<c).                    \tag{2}
$$
Let $K_n,W_n$ tend to the central disks as in Theorem 1. For this part take arbitrary $A_n$ in a fixed ball with $|x|\ge b+\delta$, allowing radii beyond $c$. Suppose both full patterns agree for two distinct directions for each $n$. The directions may vary. Pass to a Hausdorff limit $A$ of the common material, allowing the empty set if $A_n$ is empty along the subsequence.

**Lemma 2.** Every ray from the origin meets $A$. For all but countably many angles its first meeting radius is at least $c$.

For example this gives eventual distinction for any fixed upper radius **strictly below** $b^2/a$, also at the [orders 1 and 20](two-prescribed-annulus.md) where (2) follows from the [radial check](weak-obstacles-at-every-exterior-radius.md). The assertion about early hits has no hypothesis on the size of either far field.

**Proof.** We refer to the [forced circle argument](a-forced-circle-at-the-crossing.md) by its equation numbers, and give the changes in the ranks, the controlled rows, and the use of the differential inequalities.

Let $U_n$ be a four-entry column of real total fields of the smaller configuration, orthonormalized in $\operatorname{int} W_n\setminus K_n$, starting with the two real entries of the **first** wave. They vanish on both walls by equality of the two patterns and exterior continuation. All four are independent by [the independence proof](two-prescribed-eigenspaces.md). Up to subsequences their limits in the gap are an invertible real recombination of
$$
  Z_p(r)\cos(p\theta),\quad Z_p(r)\sin(p\theta),\quad
  Z_q(r)\cos(q\theta),\quad Z_q(r)\sin(q\theta).                    \tag{3}
$$
Indeed the $H^1$ bound on the zero extensions follows by testing the Dirichlet equations, compactness preserves orthonormality, and the four-dimensional eigenspace gives (3). As in [the two-row proof](two-bounded-rows-near-the-crossing.md), Section 1, convergence is smooth on compact interior sets and in $C^1$ up to the walls from inside the gap. Denote the continued reference column by $U^*$, the first two entries by $G_n,G^*$ and the two-by-four matrix giving $G^*$ from (3) by $T$.

Only $G_n$ is used for estimates that require a nonzero limit in the far exterior after normalizing the plane coefficients. Every real combination of the first wave with unit coefficient has a nonzero standing incident part. The [fluid disk estimates](planar-doubling-along-fluid-paths.md), Sections 1–4, give the following two consequences exactly as in Section 1 of the forced circle argument.

* On compact subsets of the limiting fluid reached from the gap, $G_n\to G^*$ smoothly, by doubling along paths starting in the gap.
* For any fixed nonzero real row on $G_n$ the numbers of components of its signed superlevels above $2h$ reaching $10h$ in the fixed ball are bounded independently of $n$ and $h>0$. Scaling all coefficients of the row just changes $h$.

These facts also follow for moving first directions by rotating to fix the direction or passing to subsequences of the unit coefficients. No bound on the inverse of the four-row Gram matrix is used. If a ray missed the limiting material, a compact path from the gap to the far exterior would survive. Doubling from the far exterior inwards bounds the original complex first wave on a compact subannulus of the gap. Its gap norm is therefore bounded by the independence of the limiting first two rows on that subannulus. Thus a far exterior limit would be a combination of the decaying circular modes in (3), impossible for a plane wave with an outgoing correction. This proves the first assertion.

### A real row at a contact

Let $A_j(\theta)$ be the image of $(\cos(j\theta),\sin(j\theta))^t$ by the two columns of $T$ belonging to order $j$. Let $D_j(\theta)$ be the image of $(-\sin(j\theta),\cos(j\theta))^t$. Put $d_j=Z_j'(b)\ne0$, $x=\log(r/b)$. The projected value and the projected outer derivative column at $re^{i\theta}$ are
$$
  V_T=\sum_j Z_j(r)A_j,\qquad
  B_T=\sum_j d_j\big(\cosh(jx)A_j-i\sinh(jx)D_j\big).             \tag{4}
$$
Indeed on the reflected circle the signed orders have factors $(z/b)^{\pm j}$ with $z=re^{i\theta}$. A common nonzero scalar multiplying the derivative column has been suppressed.

We claim that outside a **finite set of angles**, for every $b<r<c$, there is a real row $\ell$ on the first two entries such that
$$
                     \ell V_T=0,\qquad \ell B_T\ne0 .             \tag{5}
$$
The row is chosen at the limiting point, then kept fixed. We may also omit finitely many angles so that $B_T\ne0$ on the entire ray starting at $b$, since its entries are Laurent polynomials of $z$ and at least one is nontrivial.

If $T$ uses a single order, its two columns there are independent. For $x>0$ the real and imaginary parts of $B_T$ then span the plane, proving (5) **even when $V_T=0$**. In the mixed case $\det(A_p,A_q)$ is not identically zero. Its four exponential coefficients with frequencies $\pm p\pm q$ are constant nonzero multiples of the four cross determinants of the signed columns. If all vanished, since both orders occur the matrix would have rank one. Discard the finitely many angles where the determinant vanishes.

For remaining angles, collinearity of $V_T$ with $\Re B_T$ requires
$$
               \frac{Z_p(r)}{d_p\cosh(px)}
                   =\frac{Z_q(r)}{d_q\cosh(qx)} .                \tag{6}
$$
Only finitely many radii in $[b,c]$ satisfy (6). In the Taylor series of $Z_j(r)/(d_j\cosh(jx))$ in $r-b$, the cubic coefficient is $((2-2j^2)/b^2-1)/6$ by the radial equation. Thus the two analytic functions differ. For each of these finitely many radii above $b$, $\det(\Re B_T,\Im B_T)$ is a nontrivial trigonometric polynomial. Indeed the signed columns of $\Re B_T$ acquire distinct multipliers proportional to $\tanh(mx)$ for signed labels $m=\pm p,\pm q$ when forming $\Im B_T$. At a cross frequency $m+l$ the coefficient is the signed-column determinant times the difference of the two multipliers and nonzero factors. Some cross determinant is nonzero, and these frequencies are distinct and nonzero. Discard the finitely many zeros. This proves (5).

### Using just this row in the contact proof

Restrict angles to a closed interval disjoint from the finite exceptions. For any fixed ray there, the **four** entries and their characteristic histories converge on every compact part preceding an early first hit. Here is why the first two bounds suffice. The limiting zero has second coordinate $v=b^2/z$ for $z=re^{i\theta}$. At the outer wall some entry of $G^*$ has a simple zero in that coordinate. The first two entries converge on a full patch since $A_n$ stays away, so the implicit zero for the moving fields gives a uniform analytic reflection on a smaller patch. It agrees with the conjugate coordinate on the actual wall, hence is a joint zero. As in [Section 2, starting and following the first zero](two-bounded-rows-near-the-crossing.md), the reflection continues the other two histories across the outer arc from the gap. Up to any fixed mark with $b<r<c$, the conjugates of the remaining vertical arguments lie in the open gap. The first two entries determine the moving zero by $B_T\ne0$ and convergence on the compact access. For each other row the horizontal history then solves the linear equation (5) of that proof with known vertical data. This gives convergence on the whole compact access. This step uses only the first-zero equation and compact convergence there, with no global energy hypothesis on $G_n$.

Suppose for some $\epsilon>0$ infinitely many distinct rays of the interval have first hits at radii $\le c-\epsilon$. Choose a sequence tending to the smallest such cluster radius, with angles tending to a limit. Let $P$ be the point at that limiting radius and angle. The full value $V=U^*(P)$ is nonzero by (2) and the invertible recombination. Use the **one fixed** unit row $\ell$ in (5) at $P$, extended by zeros on the other two entries. Near these hits, (6) and (10) of [the forced circle argument](a-forced-circle-at-the-crossing.md) give on a local continuation from a late point of each ray
$$
     \partial_z U_n=A_0+B v',\qquad
                  |X'|+|v'|\le C(1+|\partial_z U_n|).
$$
Here $X$ is the horizontal history together with the zero coordinate $v$, $A_0$ is bounded, and $B$ is one complex column near its reference $B_*$. Its first two entries there are proportional to $B_T$ at $P$ with a nonzero common factor. The chart size is uniform since the vertical arguments near $P$ stay in a compact subset of the gap. The complete $B_*$ has independent real and imaginary parts, by the signed-order formula (4) before projection and the invertible real recombination. In particular $t\mapsto2\Re(B_*t)$ on $\mathbb C$ is injective.

Here are details of the reduction in the number of rows in Sections 3–4 of that argument. Replace projection onto $V^\perp$ there by projection onto $\mathbb R\ell^t$, and its complement by the full orthogonal complement of that line. The field used in (5) of that argument is now just $\ell U_n$, with $\ell V=0$. For $Y=U_n-V$ the quadratic form becomes
$$
              (1+\kappa)|\ell Y|^2-\kappa |Y|^2 .
$$
Its Hermitian extension is strictly positive on the complex line generated by $B_*$ for small enough $\kappa>0$, by (5). Consequently (12) there still holds after subtracting a small multiple of $\|X-X_*\|^2$, with a positive multiple of $|\nabla U_n|^2$ on the right. Use the same finite geometric list of levels for this single row. If no level admits both sign paths, (13) there gives one function $f$ bounded by $1+20/M$, zero for $|\ell Y|>10h_{\max}$ and close to one at the seed. In (14) there use just $f-1$. When $|Y|\ge D/2$ the loss is either one in this term or the quadratic form is at most
$$
            (1+\kappa)(10h_{\max})^2-\kappa D^2/4 .
$$
The state cutoff and vanishing near material use $\|X-X_*\|$ and $|V|>0$ exactly as before. In particular they do **not** require $V_T\ne0$.

The supremum over lifts therefore has (16) of that proof, with the gradient of all four rows. The logarithmic cutoff (17) forces vanishing energy on its positive transition near the seed. The area estimate (18) uses the injectivity for the full $B_*$ just checked, so the disjoint metric balls in Section 4 give the same contradiction. Thus at every selected hit one level admits paths of both signs as in (5) of that proof. Its planar alternating path argument now needs the component count only for $\ell U_n$, available above. The common starting sector exists by the minimal cluster radius, since at any slightly smaller radius only finitely many earlier hits in the interval need to be avoided. One can therefore select arbitrarily many such rays in one clear angular interval at that radius and use a single level on sufficiently many of them, contradicting the count. This is the second selection in Section 5 of that proof.

There are only finitely many early hits on each of the chosen closed intervals for each $\epsilon$. Cover the complement of the exceptional angles by countably many such intervals and take $\epsilon=1/l$, $l=1,2,\ldots$. This proves Lemma 2.

## 2. The exterior limit when all the material is within radius $c+o(1)$

Assume from now on that $A_n$ lies in $|x|\le c+o(1)$ and
$$
                              Z_p(c)Z_q(c)\ne0 .                  \tag{7}
$$
Lemma 2 implies that $A$ contains the circle of radius $c$, and its portion inside that circle lies on at most countably many rays. We continue to argue by contradiction along a matching sequence.

Rotate so that the first direction is $(1,0)$. Let $u_n$ be its complex total field for the smaller obstacle, extended by zero on material, and let $h_n$ be its gap $L^2$ norm. On compact sets of $r>c$ we have subsequential smooth convergence to a field $u^+$ for that plane wave with outgoing correction, by the [uniform exterior estimate](unrestricted-planar-enclosure.md) and doubling in the clear exterior. On compact subsets of $a<r<c$ connected to the gap off $A$, $u_n/h_n$ converges on a subsequence to a nonzero combination $u^-$ of (3), by gap normalization and doubling. These compact convergences identify the limits almost everywhere on the two sides of $c$, since every ray except countably many is clear before $c$.

**Claim.** The unscaled limit $u^+$ is the physical disk total field of radius $c$ and $h_n\to0$.

We detail the compactness step since there can be material inside the circle. Set $w_n=u_n/(1+h_n)$ and fix $R>c$. The $L^2(B_R)$ norms of $w_n$ are bounded. Otherwise divide by those diverging norms. The divided fields tend to zero on a collar of $R$ and almost everywhere in $B_R$, by the two compact convergences and the central disk inclusions. The cutoff energy estimate, testing with the conjugate times a squared cutoff supported slightly beyond $R$, gives a uniform $H^1(B_R)$ bound for the zero extensions. Strong subsequential $L^2$ convergence contradicts norm one. The same estimate now gives local $H^1$ boundedness of $w_n$.

The two traces at $c$ of its weak limit agree. The inner trace of $u^-$ is a nonzero trigonometric polynomial by (7). Thus $h_n\to\infty$ is impossible on a subsequence. Take $h_n\to h\ge0$. We have local weak $H^1$ and strong $L^2$ convergence for $u_n$, with traces at $c$ equal to $h u^-(c,\cdot)$. As in Section 2 of [the thin-layer argument](a-thin-layer-with-one-opening.md), the currents $\bar u_n\nabla u_n-u_n\nabla\bar u_n$ have zero distributional divergence across all material boundaries and converge in distributions to the current of the limit. The limiting upper field is the disk total plus the outgoing field with finite Fourier boundary values $h u^-(c,\cdot)$. Thus the matching normal currents at $c$ require
$$
           h(\overline{u^-}g-u^-\overline g)
                    \quad\text{to have finite Fourier support},
$$
where $g$ is the disk total's radial derivative there. Equation (6) of the thin-layer argument excludes this unless $h=0$, proving the claim. In particular the possible vanishing of the two scattered far fields did not have to be excluded in advance.

## 3. A sign count despite the exceptional rays

**Lemma 3.** Under the hypotheses of Section 2, the real part of $g$ has at least $2p$ zeros on the full circle counted with multiplicity. The same holds after any constant phase rotation of $g$.

**Proof.** Write $v_n=\Re u_n$ after the desired phase rotation, and normalize by its own gap norm. This norm is positive by continuation and the incident part. The resulting real fields $f_n$ converge on a subsequence on compact sets of the region inside $c$ accessible from the gap off $A$, to a real combination $f$ of (3) with unit gap norm. This follows also from the choice of $G_n$. Thus $f(c,\cdot)$ is nonzero as a function by (7). Its lowest possible harmonic is $p$, so it has at least $2p$ changes of sign. Indeed, if the changes were at $\theta_1,\ldots,\theta_{2l}$ with $l<p$, the product of $\sin((\theta-\theta_i)/2)$ would be a trigonometric polynomial of degree at most $l$ with nonzero pairing against $f(c,\cdot)$. The constant function handles zero changes.

Choose $2p$ angles in cyclic order of alternating strict signs, off the countable set of early hits. Take a fixed $s<c$ close enough to $c$ that on disjoint small angular intervals around these angles the signs hold **throughout** $s\le r\le c$ for the limiting formula. We may shrink the intervals so the sectors up to $s$, starting in the gap, avoid $A$, since the central rays are clear on these compact pieces. Take a smooth radial graph $\Gamma$ with radius $s$ on smaller intervals, returning to a fixed radius $s_0$ between $b$ and $\min(s,b+\delta)$ outside the larger intervals. Its transitions stay inside the clear sectors. This graph is contained in the limiting gap-side fluid with positive clearance. In particular $f_n$ and their first derivatives are uniformly bounded near $\Gamma$. Fix closed subarcs of positive angular length where the radius is $s$, one for each selected angle.

Take a diagonal sequence $R_n>c$ decreasing to $c$ so slowly, passing to a subsequence if needed, that all material is strictly inside $R_n$ and
$$
                 \frac{u_n(R_n,\cdot)}{R_n-c}\longrightarrow g
                               \quad\text{in }C^\infty(S^1).     \tag{8}
$$
This follows from the exterior convergence of Section 2 on each fixed outer circle and smoothness of the disk solution to its boundary. The choice can be made after the interior and exterior limits are fixed.

**Each subarc has a path of its sign to $R_n$ in the annulus outside $\Gamma$, for all large $n$.** Suppose otherwise on a subsequence for a fixed arc. In the open annulus between $\Gamma$ and $R_n$, keep $f_n$ on the connected component of its strict sign adjoining that arc, and set it to zero elsewhere. Denote this restriction by $z_n$, also extending it by zero beyond $R_n$ up to a fixed radius $R>c$. Its outer trace at $R_n$ is zero, since a nonzero limiting value from the component there would give a path. For the fixed domain $B$ between $\Gamma$ and $R$ we have
$$
       z_n\in H^1(B),\qquad
        \int_B |\nabla z_n|^2-\int_B z_n^2
                =\int_\Gamma z_n\,\partial_{\nu_B} f_n\,dS=O(1). \tag{9}
$$
For this identity truncate the signed magnitude on the selected component above a positive level, extending by zero across its zero boundary. These tests vanish near the outer sphere and all material for each fixed configuration, and can be used up to the smooth inner graph. Passing to zero level gives the identity and the trace there. The bound uses the fixed clear graph.

The $L^2(B)$ norms are bounded. Otherwise divide by them and apply (9) and compactness on the fixed domain. The normalized restrictions tend to zero almost everywhere, since below $c$ the $f_n$ converge off the exceptional rays and above $c$ the restrictions eventually vanish. This contradicts norm one. Thus (9) gives a bounded sequence in $H^1(B)$ itself.

Its weak limit is zero outside $c$ but agrees with $f$ almost everywhere for $s<r<c$ above the selected subarc. Indeed for each nonexceptional angle there, the radial interval from the subarc to any fixed $r<c$ is compact and clear. Convergence and the strict limiting sign place the interval in the chosen component for all sufficiently large $n$, using its starting point on the graph. Strong subsequential $L^2$ convergence identifies the limit. This gives different traces on an open arc of $r=c$ for the same $H^1$ function, a contradiction. This step permits arbitrarily poor bounds for normalized fields near the exceptional rays.

Paths from the different subarcs therefore reach $R_n$. Their sign components must be distinct. A simple path in one component joining two of the same-sign subarcs with its interior in the open annulus cuts off one intervening portion of $\Gamma$ from $R_n$, by planar separation. That portion contains an opposite-sign subarc which could then have no such path. Thus the paths may be taken disjoint and their endpoints preserve cyclic order. The real traces at $R_n$ have at least $2p$ zeros. By (8) and Rolle's theorem the limiting real projection of $g$ has at least that many zeros counted with multiplicity. It is analytic and not identically zero, since otherwise the corresponding real disk solution would have zero Cauchy data and yet a nonzero standing incident part. This proves the lemma.

## 4. Implications

In particular for **any** two-order annulus satisfying (2) and (7), a single phase of the disk derivative with fewer than $2p$ zeros gives the conclusion of Theorem 1 at its radii. Otherwise choose $\eta\downarrow0$ in (1) with exact matching pairs, extract a subsequence, and apply Lemma 3. This argument is uniform over the choices of the two distinct directions. The first is fixed by rotation. The second is used for independence at each finite $n$ and need not stay away from either the first or its opposite.

For the special case where all common material lies in a shrinking layer about radius $c$, the same zero test excludes agreement even for **one** prescribed wave. Indeed there are no early hits, the compact convergence before $c$ uses just that wave, and Sections 2–3 apply directly, using its own two real rows. The two-wave step in the larger geometry was proving Lemma 2.

## 5. Certificates for the orders 330 and 351

The [interval calculation](check_high_angular_orders.py) uses real and complex balls in python-flint. We describe the enclosures so that the proof is reproducible. Let $H_m=J_m+iY_m$ with the usual Bessel functions and put
$$
          L_m(x,y)=\Im(\overline{H_m(x)}H_m(y)).
$$
The radial factors are $Z_m(r)=L_m(a,r)$. By the Bessel Wronskian their derivatives at $a$ are nonzero. Their values at $b$ test each angular order.

**Radii.** The script specifies the center $(x,y)$ by decimals and a closed square of radius $10^{-49}$ in the maximum norm. For $\mathcal L=(L_{330},L_{351})$ use $B=(D\mathcal L(x,y))^{-1}$. The bounds are
$$
        |B\mathcal L(x,y)|_\infty<10^{-49}/2,\qquad
        \sup_{\text{square}}\|I-BD\mathcal L\|_\infty<1/10 .
$$
Contraction gives the exact root $(a,b)$ in this square. All other integer orders $0\le m<366$ have nonzero $L_m(a,b)$. Orders $m\ge366>b$ are excluded by the angular term $m^2/r^2>1$ in the Dirichlet energy. The script checks (7) and the opposite signs of the two radial derivatives at $b$.

To check (2) put $F=\sqrt r\,Z_j(r)$ and use the angle of $(F',F)$ from the positive first axis. Its derivative is $1-(j^2-1/4)\sin^2(\text{angle})/r^2$, between zero and one for $r\ge b$. On $(b,367]$ the angle cannot advance by $\pi$. On $[367,383]$ the calculation covers the interval by 16 subintervals, on each of which at least one absolute sine at the midpoint exceeds the half length. That sine cannot vanish on the subinterval. This covers $c<383$.

Bessel evaluations on narrow intervals use midpoint values and $H'_m(t)=mH_m(t)/t-H_{m+1}(t)$. The Bessel equation on the neighborhoods used, with $t>340$ and $m\le700$, has first-order matrix norm at most 6 in the sum norm. For a radius $d<10^{-40}$ the variation of $H_m$ is bounded by $2d(|H_m(t)|+|H'_m(t)|)$ by integration of the equation. The recurrence for computing high orders is used only at the midpoint.

**The angular bound.** For incidence along the horizontal axis the disk formula in [the thin-layer proof](a-thin-layer-with-one-opening.md), Section 1, gives
$$
 \frac{\pi c}{2}\Re g(\theta)
       =d_0+2\sum_{j\ge1} d_j\cos(j\theta),\qquad
       d_j=\Re\left(\frac{i^{j-1}}{H_j(c)}\right).                \tag{10}
$$
For $J=700$ we check $Y_J(c)<2Y_{J-1}(c)<0$ and $Y_J(c)<-10^{110}$. The recurrence $Y_{j+1}=(2j/c)Y_j-Y_{j-1}$ then gives $|Y_{J+l}|\ge2^l10^{110}$ with constant negative sign for $l\ge0$. The discarded tail from $J$ onward and its first angular derivative each have absolute value below $10^{-99}$.

Use $N=16384$ equally spaced centers and $\sigma=\pi/N$. On each interval $\theta=\theta_i+\sigma t$, $|t|\le1$, write the retained finite series as a degree 26 Taylor polynomial with coefficients $a_l$ and remainder. The code evaluates the coefficients by interval discrete Fourier transforms of the Fourier entries multiplied by $(ij\sigma)^l/l!$ at signed frequency $j$. The absolute remainder bound is
$$
                 E=2\sum_{j=1}^{699}|d_j|(j\sigma)^{27}/27!
                      <10^{-38}.
$$
For the $t$ derivative use $27E$, by applying Taylor's theorem to that derivative. The tail bounds remain valid since $\sigma<1$.

If $|a_0|>\sum_{l=1}^{26}|a_l|+E+10^{-99}$ there is no zero. On **every** remaining interval we verify
$$
                |a_1|>\sum_{l=2}^{26}l|a_l|+27E+10^{-99},
$$
so there is at most one zero and any such zero is simple. By evenness we need only centers from $0$ through $\pi$. Exactly 316 of those intervals remain. Doubling gives at most **632** zeros, allowing double counting at endpoints. At the grid centers the enclosed values stay off zero even with the omitted tail. Their consecutive signs give the matching lower bound of 632 by reflection. This contradicts the **660** required in Lemma 3 and completes the proof of Theorem 1.

**What worked.** Keeping the other two rows in the continuation, but using a single projection for the sign paths, avoids an exterior nondegeneracy condition. The inner curve in Lemma 3 can avoid the exceptional rays at the selected arcs. The high lowest angular order gives a strict numerical contradiction with a full-circle certificate. A preliminary grid of 8192 centers with degree 23 gave an upper bound of 640 before refinement.

**What failed and what remains.** At orders 1 and 20 the previous [test using only the higher modes](signs-from-the-gap-to-the-disk.md) asked for 40 zeros, while sampled values already exceeded that threshold. Here the low order is high enough to test a single prescribed real projection. This argument still uses proximity to an annulus, positive clearance of the common material from the outer central wall and an upper bound on its radius. It gives no exclusion for a completely different gap or for arbitrary material beyond (1).
