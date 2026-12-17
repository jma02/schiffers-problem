# Varying the end of a reflection list

Let $G$ be the exterior, including infinity, of $m\ge2$ pairwise disjoint closed disks in the plane with centers $z_i$ and radii $r_i$. Suppose $f$ is rational, regular and injective on the closed exterior, with $f(z)=az+O(1)$ at infinity, $a\ne0$. Let $D$ have exterior $f(G)$, omitting infinity. The other plane uses $f^\#(w)=\overline{f(\bar w)}$. Use the reflected tiles and compact double $Z$ of [the rational image theorem, Section 1](rational-images-of-several-disks.md). A step between planes is one of
$$
            z\mapsto\bar z_i+\frac{r_i^2}{z-z_i},\qquad
            w\mapsto z_i+\frac{r_i^2}{w-\bar z_i}.
$$
A reduced list has no adjacent equal letters. Assume that the finite poles of the two maps are simple, are in open tiles and project to pairwise distinct points of $Z$ away from its two infinities. At each finite pole consider the $m$ values obtained by taking one step from the pole and applying the other physical map.

**Theorem.** Suppose these $m$ values are distinct at each pole. Then at **every** $k>0$, any two prescribed nonparallel incident directions $d_1,d_2\in S^1$ determine $D$ among all bounded sound-soft $C^2$ solids with connected exterior. In other words, for any such $D'$,
$$
 u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
               \quad(\hat x\in S^1,\ j=1,2)\qquad\Longrightarrow\qquad D=D'.
$$

No derivatives at the disk centers or at the neighbors of a pole have to be nonzero. No arithmetic condition is required. At a fixed $k$ the result still holds if a value repeats, provided each value at each pole occurs for at most one exceptional neighbor as defined in (1) of [the nonparallel theorem](two-nonparallel-waves-without-a-derivative-test.md).

The proof uses an equation on long lists of reflections starting at an ordinary infinity. The equation could hold for particular lists. We show its zero set carries zero mass for the deterministic boundary means of a hypothetical common zero curve. The essential observation is that changing the far end of a list varies its first few coefficients in a calculable direction. Three successive differentiations of the equation in this direction give a nonzero constant.

## 1. An equation on the ordinary list

By the nonparallel theorem we may suppose $m\ge3$ and there is a finite pole with at least three distinct neighbor values. Otherwise we already have the result. Remove the two infinities and all finite pole projections from $Z$ to obtain $Z^o$. Call these punctures ordinary and auxiliary, respectively.

Work on the parameter disk of an off-wall common zero arc as in Section 1 of the nonparallel theorem. The two projections to $Z^o$ are denoted by $P,Q$. They have specified lifts to the disk cover. Consider any fixed two end neighborhoods on these covers with **common singular part** in the sense of that section. We require the first to be reflected ordinary, the second auxiliary with bounded final argument. Either order of the projections is allowed.

Use Sections 1–2 of [the fourth order comparison](fourth-order-comparison-at-two-different-ends.md), which require no arithmetic hypothesis. We recall the notation used here. The large ordinary coordinate is $T$, the large coordinate encountered at the pole is $S^2$. The respective final arguments are bounded. For a list of length $l$ on the ordinary side write
$$
 X_0=T,\qquad X_i(T)=u_i+v_i/T+w_i/T^2+\cdots,\quad
             1\le i\le l,\qquad v=v_1,\quad x=1/T .
$$
Use signed incident coefficients $(\sigma\alpha_j,\sigma\beta_j)$ with $\sigma=\pm1$, where $\alpha_j=ik\bar d_j/2,\ \beta_j=ikd_j/2$ in the first starting half, interchanged in the other. Put $p=k^2/4$ and $\mu_j=\beta_j/\alpha_j$, so $\alpha_j\beta_j=-p$ and $\mu_1\ne\mu_2$.

For any nonempty finite ordinary list define $O_{j,\sigma}(T)$ by its expansion at infinity as in (2) of the fourth order comparison, with opposite endpoint **frozen at the physical anchor** $b_0$. This is the logarithm after removing the leading sign and exponential. Equivalently begin with $\sigma\beta_j(X_1-u_1)$ and add at each step $i$ the log multiplier with differentiated coordinate $X_i$ and opposite argument $X_{i+1}$, subtracting the one with opposite argument $X_{i-1}$. Here $X_{l+1}=b_0$. The multiplier is output divided by input at the endpoint of (3) there, with the identity part included. Define coefficients by
$$
 \frac{O_{j,+}-O_{j,-}}{2\beta_j}
       =2v x+B x^2+E_j x^3+F_j x^4+O(x^5),\qquad
 B=3w_1-\sum_{i=1}^l v_i(u_{i+1}-u_{i-1}),                               \tag{1}
$$
where $u_0=0$ and $u_{l+1}=b_0$ in this sum. Write
$$
 E=\frac{\mu_1 E_1-\mu_2 E_2}{\mu_1-\mu_2},\qquad
 F=\frac{\mu_1 F_1-\mu_2 F_2}{\mu_1-\mu_2}.
$$

These coefficients extend continuously to infinite reduced lists, with exponentially small error after a fixed initial string of increasing length. Indeed the initial coordinate disk in $1/T$ can be fixed small, and the successive reflected disks have diameters at most $C\rho^i$, $0<\rho<1$, by the contraction estimate of [the disk construction](every-finite-disk-array.md). All sufficiently deep disks stay near the limit set, away from the finite poles. The finitely many shallower ordinary charts avoid all poles by the projection hypothesis. Hence the $u_i$ are bounded and all positive order coefficients through any fixed order are $O(\rho^i)$ by Cauchy's inequality. The same bounds hold for the finite coordinates along the path from a pole to the final vertex, in $1/S^2$, starting one step after the pole. Indeed no other vertex over this projected point is marked, and deep disks again avoid all poles.

For detail on the propagation of these estimates, modulo $x^5$ the integral terms after exponential normalization strictly raise order. At a finite step their matrix entries are $O(\rho^i)$ because each contains a derivative of $X_i$, by (3) of the fourth order comparison and the moment rule there. The first inverse has bounded entries and only finitely many possible first coordinates. Inverses are finite geometric sums in the order-raising part. Thus the products are bounded, with tail error $O(\rho^l)$, also for a bounded change to the last frozen argument. The logarithms with constant term normalized to one satisfy the same estimates. The identical finite degree argument works on the pole side after the first inverse. The inputs there for fixed $k$ come from finitely many incoming and outgoing neighbors after normalizing the leading constant, by the uniqueness of the normalized odd series in [the all-pairs proof, Section 1](eliminating-the-intermediate-pole-resonances.md). Only coefficients through fixed order are needed, never a uniform asymptotic remainder over varying histories.

**Claim.** In every limit of such pairs with $l\to\infty$, the limiting ordinary list satisfies
$$
 \begin{cases}
    B=0,&v=0,\\
    F-3D_0 E+4vD_0^3=0,\quad D_0=B/(2v),&v\ne0 .
 \end{cases}                                                             \tag{2}
$$
Limits of lists mean convergence on each fixed initial string.

In fact (4)–(7) of the fourth order comparison give, for each pair separately, a common formal substitution for the four signed equations
$$
 T=a_* S+D_*+L_1/S+L_3/S^3+L_4/S^4+\cdots,\qquad
                         2vD_*=B+O(\rho^l).                              \tag{3}
$$
The second inverse power is absent. The error here just changes the last argument in $B$ from the anchor to the limiting physical value on the other side. Thus the first case follows. In the second case $D_*$ is bounded, as is $L_1$ by (7) there, and $a_*$ ranges over a finite set of nonzero values by (1) there.

In (5) of that comparison subtract the negative sign equation from the positive and divide by $2\alpha_j$. Through degree four on the ordinary side we may use (1) with error $O(\rho^l)$ in the coefficients after (3). The last opposite endpoint is $Y(S^2)=y_0+O(S^{-2})$ with uniformly bounded coefficients, and the last derivative costs $O(\rho^l)$. On the pole side freeze the final opposite argument at $u_l$. With this fixed argument the two normalized logarithms are interchanged by $S\mapsto-S$, by Section 1 of the all-pairs proof. The last integral preserves that symmetry because its differentiated coordinate is even in $S$. Replacing $u_l$ by $X_l(T)$ affects the fourth coefficient by $O(\rho^l)$, since that integral starts at order three and $v_l=O(\rho^l)$. Thus the fourth coefficient on the pole side after subtraction is $O(\rho^l)$.

Expand (1) in $1/(T-D_*)$. Its second coefficient is $B-2vD_*=O(\rho^l)$, and its fourth is $F_j-3D_*E_j+3D_*^2 B-2vD_*^3$. By (3) only these two can contribute to degree four in $1/S$. The common linear term gives $L_4$ in both equations. Subtract the two wave equations to eliminate it, multiply by $a_*^4/(\mu_1-\mu_2)$ and take the limit. This gives exactly the second case of (2).

## 2. Varying an infinite list

Use one starting plane at a time and fix the first letter. Denote its starting map by $f_0$ with $f_0(z)=a_0 z+b_*+O(1/z)$, $a_0\ne0$. For an infinite list $\mathbf i$ let $\xi_{\mathbf i}$ be the point of the limit set in this starting plane with that nesting address. Thus for a prefix $u$ with composition of steps $R_u$ in order of application,
$$
          \xi_{u\mathbf t}=R_u^{-1}(\xi_{\mathbf t})
$$
for admissible tails $\mathbf t$. Write $\theta=a_0\xi_{\mathbf i}+b_*$ and define the constant $\kappa$ by $a_0 f_0^{-1}(T)=T-b_*-\kappa/T+O(T^{-2})$ near infinity.

Define the following differential for an infinite list $\mathbf t$ starting in either plane. With $f_i$ now denoting its successive physical coordinates as functions of the initial parameter $z$, set
$$
 \Omega_{\mathbf t}(z)\,dz=
           \sum_{i\ge0}\big(f_i\,df_{i+1}-f_{i+1}\,df_i\big).             \tag{4}
$$
We use $\Omega_{\mathbf t}$ for the coefficient in this parameter. The sum is meromorphic on the complement of the closed disk of the first letter. In fact the first substitution sends that complement into the corresponding opposite disk. On each compact subset all sufficiently late terms have uniformly bounded coordinates and derivatives $O(\rho^i)$, by the contraction and pole separation used above. The finitely many early terms are rational. This is the differential in [the area calculation, Section 3](the-area-identity-at-critical-centers.md), now allowing finite poles in open tiles.

Consider a long prefix $u$ followed by two tails $\mathbf t,\mathbf t'$ both avoiding immediate cancellation. Write
$$
 R_u(z)=q+\frac{\varepsilon}{a_0(z-z_u)},\qquad
 \theta_u=a_0z_u+b_*,\qquad
 \psi(T)=\frac1{a_0(f_0^{-1}(T)-z_u)}
       =x+\theta_u x^2+(\theta_u^2+\kappa)x^3+O(x^4).
$$
Here $q=R_u(\infty)$, $z_u=R_u^{-1}(\infty)$ lie in the disks of the last and first letters respectively. The nonzero $\varepsilon$ tends to zero exponentially by the derivative estimate on the Möbius composition at infinity. In particular $\theta_u$ converges to $\theta$ along prefixes agreeing on increasingly long beginnings with $\mathbf i$. Writing $\Delta$ for the value on $u\mathbf t$ less that on $u\mathbf t'$, we have exactly
$$
 \Delta\theta=\varepsilon\left(\frac1{\xi_{\mathbf t}-q}
                             -\frac1{\xi_{\mathbf t'}-q}\right).          \tag{5}
$$

We use the variations below as $q$ approaches the limit set inside a disk different from both first letters of the tails. All coordinates at $q$ and their derivatives of bounded order are then uniformly bounded. For shallow substitutions this follows by compactness and invariance of the limit set, which avoids the poles. At depth $s$ along the tail the positive order derivatives are $O(\rho^s)$ on a fixed neighborhood, by contraction. Therefore the estimates are uniform in the tails. Put
$$
 A=\Omega_{\mathbf t}(q)-\Omega_{\mathbf t'}(q),\qquad
 c_j=6/\alpha_j^2+2\mu_j v,\qquad
 c_*=\frac{\mu_1c_1-\mu_2c_2}{\mu_1-\mu_2}.
$$
Then
$$
 \begin{aligned}
 \Delta B&=\varepsilon A+O(|\varepsilon|^2),\\
 \Delta E&=\varepsilon A\,2\theta_u+O(|\varepsilon|^2),\\
 \Delta F&=\varepsilon A\big(3(\theta_u^2+\kappa)+c_*\big)
                                      +O(|\varepsilon|^2).                \tag{6}
 \end{aligned}
$$

Here is a direct derivation. At and after the terminal vertex of $u$ the coordinate on the first list is
$$
 f_s(q+\varepsilon\psi(T))=
       f_s(q)+\varepsilon f_s'(q)\psi(T)+O(|\varepsilon|^2\rho^s),
        \qquad s\ge0,
$$
in each required coefficient, with $f_s$ from the tail. Use the log multipliers of Section 1. The incoming multiplier at $s=0$ cancels between the lists, since the trace up to this vertex is common. Each remaining differentiated coordinate costs $O(|\varepsilon|\rho^s)$. Through first order in $\varepsilon$ only the linear kernel $-p(y-b_0)$ times the derivative contributes. The quadratic terms in the logarithm cost $O(|\varepsilon|^2\rho^{2s})$. For the ratios of earlier normalized traces to endpoint traces we need only
$$
                     1+2\sigma\beta_j v h x^2+O(x^3)                     \tag{7}
$$
at backward displacement $h$, since every differentiated coordinate starts at degree two. Indeed all normalized input traces this far along the list have first coefficient $2\sigma\beta_j v$ by the first inverse in Section 2 of the fourth order comparison. Subsequent bounded transfers start at degree two. Substituting $x/(1-hx)$ for $x$ and taking the ratio gives (7), also for the input of an inverse. These estimates concern polynomials in $h$ through fixed degree, with the moment rule applied afterwards.

At first order the sum of opposite arguments times coordinate derivatives along the edges, outgoing minus incoming, has coefficient
$$
       \sum_{s\ge0}(f_{s+1} f_s'-f_s f_{s+1}')(q)=-\Omega_{\mathbf t}(q).
$$
Indeed each edge contributes once in each direction, and the anchor left at the initial vertex cancels between tails. The terminal derivative tends to zero. By the summable error bounds, the variation of $O_{j,\sigma}$ is consequently $\varepsilon p A$ times the moment integral of
$$
 \psi'(T-h)(1+2\sigma\beta_j v h x^2+O(x^3)),\qquad
 \psi'(T-h)=-x^2-2(\theta_u+h)x^3
               -3\big((\theta_u+h)^2+\kappa\big)x^4+O(x^5)
$$
up to $O(|\varepsilon|^2)$ in degrees through four. Replace $h^n$ by $n!/(\sigma\alpha_j)^{n+1}$. Subtract the two signs and divide by $2\beta_j$ as in (1). The resulting polynomial multiplying $\varepsilon A$ is
$$
                  x^2+2\theta_u x^3+
                    \big(3(\theta_u^2+\kappa)+c_j\big)x^4 .
$$
Taking the weighted difference of the two waves proves (6).

## 3. Boundary means and prescribed continuations of a list

Use the domains of Section 3 of the nonparallel theorem on the parameter disk, cutting all ends on both projections at log height $H$ with a final parameter circle of harmonic measure $o(1)$. Write brackets for integration against harmonic measure at the origin. We use the bounds (6)–(7) there, which precede the exclusion of auxiliary partners. In particular the access size $M$ has $\langle M\rangle=O((1+H)^3)$, and for the sums $L_P,L_Q$ of the two ordinary heights on each projection,
$$
                       \langle L_P+L_Q\rangle\ge c H .                    \tag{8}
$$
The short-list estimate there bounds the mean of any height supported on lists of length at most $n$ by $C(n+1)\sqrt{1+H}$. These lists are read from the large or projected coordinate back to the original tile, after reduction.

Fix a projection and one ordinary starting half. Weight the boundary measure by **its ordinary height divided by $H$** and record the ordinary list. Along a subsequence the masses with each fixed beginning converge. The short-list estimate gives finite measures $\nu$ on infinite reduced lists, one for each starting half. Any fixed-length string specifies a cylinder, the set of lists starting with that string. We need the following property whenever the limit is nonzero. Given a nonempty prefix $u$ and any compatible continuation $w$ of length $s$,
$$
                  \nu([uw])\ \ge\ c_s\,\nu([u]),\qquad c_s>0,             \tag{9}
$$
with $c_s$ independent of $u$. Constants may depend on the subsequence and the projection.

We give details of the passage to these measures because the cuts include auxiliary points and the ordinary height need not equal $H$ on the retained boundary.

* Use the Green function of the averaging domain with pole at the origin and normalization $-\Delta$. In a chart with coordinate $z$ push forward the Green function times $|(z\circ P)'|^2/H$ times area, using the chosen projection, denoted here by $P$. As in Section 1 of [the reflected list proof](reflected-lists-at-an-ordinary-infinity.md), we may restrict to copies of the chart with specified initial lists. The local bounds follow from the $O(H)$ mean hyperbolic distance estimate on the fixed punctured surface, or the compact Poisson test of that section. Testing a Laplacian of compact support on these copies costs $O(1/H)$ by Green's formula. Hence the limiting measures on a countable atlas, after further extraction, have harmonic densities in the chart, continuing across seams with the corresponding relabeling.
* The total density is constant. Indeed solve on the compact double for a potential with Laplacian a smooth bump in the chart and one compensating point mass at an ordinary puncture. The boundary mean divided by $H$ only depends in the limit on the integral of the bump and that ordinary height mean divided by $H$, since the rest of the potential is bounded. Thus every tagged density is bounded and extends across **all** punctures. Applying Green's formula to a cutoff logarithmic height on the selected copies gives the limiting weighted mass as $2\pi$ times the density at that ordinary point, with the normalization of the reflected list proof. This uses exactly the chosen weight, with no replacement by a cut indicator. Bounded-length copies have zero limiting density by the short-list estimate and positivity. The Harnack comparison through a seam therefore identifies null sets under prefixing a letter and changing halves. Every cylinder in both halves has positive mass when one limit is nonzero, since one can prepend any finite string with a connecting string of suitable parity using $m\ge3$.
* For a finite union of cylinders of ends of the reflected tile tree, the tagged densities times $2\pi$ give one bounded nonnegative harmonic function on the **filled** tree of tiles. At each tile express the ends by the lists from that tile. Crossing a seam prefixes its letter with pair cancellation. This is the gluing in [the conditional estimate, Section 2](one-wave-with-unbounded-reflected-values.md). Values on a closed tile are comparable to the value at its ordinary point by a uniform Harnack chain, since all the punctures are filled and there are just two types of tile. For a nonempty $u$ let $h_u,h_{uw}$ be the functions for the two cylinders in (9), with the tree rooted in the starting half. Viewed from the terminal tile of $u$, membership in $[uw]$ asks for the string $w$ there, whereas $[u]$ simply excludes returning along the previous edge. Hence $h_{uw}\ge c_s h_u$ on its entrance seam by positivity and the finite number of length $s$ strings.
* This inequality extends throughout the root side of that seam. To see the required decay on outer boundaries it suffices that the masses of length $b$ cylinders tend uniformly to zero in both halves. Here even just the initial-string version of (2) in the reflected list proof gives $C/K+C(K+1)q_0^b$, $0<q_0<1$, for every fixed $K>1$. In detail discard distances greater than $KH$ by the hyperbolic mean. For the remaining lifts sum the positive half-plane heights of the specified ordinary puncture at the initial projection. The disjoint interval and return estimate there at position zero bounds the sum by $C(1+KH)q_0^b$. It uses the filled reflected tree for the return barrier, so deleting additional points downstairs does not change it. On the disk cover with the additional punctures the normalized cusp still has width one, the orbit disks have uniform separation and the geodesic still visits the prescribed tile. The proof using the Green kernel lower bound on these disks thus applies verbatim. The physical height on each selected lift is at most $2\pi$ times its positive height plus a bounded error. Integrate and divide by $H$, using that the physical chart at a boundary point selects only one lift. This gives the stated estimate also for the weighted means. Take $K=q_0^{-b/2}$ after passage to the limit. On outer boundary tiles of depth $n>|u|$ on the root side, reaching $[u]$ requires a fixed initial string of length at least $n-|u|$. Hence $h_u$ tends uniformly to zero there. Exhaust the root side by these finite trees and apply the minimum principle to $h_{uw}-c_s h_u$. Evaluation at the root proves (9).

## 4. Differentiating an identity on a set of lists

Continue with any nonzero limiting measure $\nu$. In a cylinder with fixed first letter let $I$ be a polynomial in $B,E,F,\theta$ with complex coefficients. We claim that at $\nu$-almost every list where $I=0$ one also has
$$
 {\cal D}I=0,\qquad
 {\cal D}=\partial_B+2\theta\,\partial_E+
                   \big(3(\theta^2+\kappa)+c_*\big)\partial_F .           \tag{10}
$$
In particular $\theta$ is held fixed in this differentiation, even though it varies with the list.

Take a cylinder density point $\mathbf i$ of the zero set. Such points carry its full measure by differentiation along the finite cylinder partitions. One can also see this by approximating the indicator in $L^1$ by functions constant on cylinders and using the maximal inequality obtained by summing over first disjoint cylinders on which the error average exceeds a given threshold. All derivatives of $I$ below are evaluated at $\mathbf i$.

Choose the plane containing a pole $t$ with at least three different neighbor values. Let $b$ be the label of the disk containing $t$. There are two labels different from $b$ with different neighbor values at $t$. Choose any two infinite tails $\mathbf t,\mathbf t'$ starting with these respective letters, in the plane containing $t$. We will show that for every $q_0$ in the part of the limit set in disk $b$,
$$
 ({\cal D}I)\big(\Omega_{\mathbf t}(q_0)-\Omega_{\mathbf t'}(q_0)\big)
 +(\partial_\theta I)
      \left(\frac1{\xi_{\mathbf t}-q_0}
                   -\frac1{\xi_{\mathbf t'}-q_0}\right)=0 .               \tag{11}
$$

Fix $n$. Prescribe the last $n$ letters of a prefix $u$ to be the reversed first $n$ nesting letters of $q_0$. This ensures $R_u(\infty)$ lies in the corresponding nested disk. Begin $u$ with a very long beginning of $\mathbf i$ and insert a connector of two or three letters so that the list is reduced and ends in the chosen plane. Three labels suffice for both parities. After $u$ prescribe the first $n$ letters of either tail. By (9) both extended cylinders have relative mass bounded below by a positive number depending only on $n$. By taking the initial beginning of $\mathbf i$ sufficiently long and of length at least $n$, both cylinders meet the zero set. Select such lists $u\mathbf t_n,u\mathbf t'_n$. They have the same prefix $u$ and both approach $\mathbf i$, while the tails approach the two prescribed tails.

Subtract the zero values of $I$, divide by $\varepsilon$ and let $n\to\infty$. The estimates (5)–(6) give (11) by continuity, including the uniform convergence in (4) near the indicated part of the limit set. This argument needs no comparison between $|\varepsilon|$ and the cylinder masses.

Equation (11) is a meromorphic identity throughout the complement of the two closed first-letter disks, by the identity theorem. Indeed the limit set in disk $b$ has accumulation points there since $m\ge3$. At $q_0=t$ the term multiplying $\partial_\theta I$ is regular. For both tails the terms after the first edge in (4) are also regular there. The projection condition precludes any second pole or infinity on those reduced paths, and the tail converges normally. If the residue of the starting physical map at $t$ is $r_t$, the coefficient of $(q_0-t)^{-2}$ in the difference of the two functions $\Omega$ is
$$
                  r_t\big(f_{1,\mathbf t}(t)-f_{1,\mathbf t'}(t)\big),
$$
where the two values in parentheses mean the physical values after the two different first steps. This follows from $f_0\,df_1-f_1\,df_0$. The coefficient is nonzero. Taking this double pole coefficient in (11) proves (10).

We can now exclude (2) on a set of positive measure. If $v=0$, then $\mathcal D B=1$. Otherwise apply (10) successively to the polynomial
$$
             I=F-3D_0 E+4vD_0^3,\qquad D_0=B/(2v)
$$
and its first two derivatives under $\mathcal D$. All coefficients of $\mathcal D$ are constant under that differentiation. The terms of degrees one and two in $(B,E,F)$ vanish after three applications, while the cubic gives
$$
                         {\cal D}^3 I=3/v^2\ne0 .
$$
Consequently $I$ cannot vanish on a set of positive measure. There are only finitely many first letters, so (2) has zero mass in each half.

## 5. From the means to the physical obstacles

We show that the projected germ of every off-wall arc under consideration lies on a compact analytic curve in $Z\times Z$. Use the means of Section 3. Discard $M>H^5$ and heights at least $H^{3/4}$ on lists of length at most $\lfloor H^{1/8}\rfloor$ on either projection. The discarded mass is $o(1)$ by the first moment and short-list estimates. Where $\max(L_P,L_Q)\ge2H^{3/4}$, take a larger ordinary height. The other projection must have a height at least $H^{3/4}$ by (4) of the nonparallel theorem. Both lists are long, and both actual arguments are bounded.

If the other end is auxiliary, the two specified lifts must have common singular part. Otherwise (5) of the nonparallel theorem would bound the ordinary height by $C\log(2+M)$, uniformly in the lifts. Therefore the ordinary list is one of those in Section 1. Its **ordinary height mean on this part is $o(H)$**. Indeed if it were bounded below by a positive multiple of $H$ along a subsequence, fix a projection and half with that property. Extract limits of the weighted list measures both on this part and on the full boundary. The first is a nonzero measure dominated by the second on cylinders and hence on Borel sets. It is supported on (2) by the limit assertion of Section 1. More explicitly a list violating (2) has a cylinder neighborhood containing no such finite lists of sufficiently large length, since otherwise a diagonal sequence converging to it would contradict that assertion. This contradicts Section 4. The argument works for either order of the projections.

All remaining large ordinary contributions are thus paired with reflected ordinary ends, except for a total error $o(H)$ in the sum of the ordinary height means. At those pairs (8) of the nonparallel theorem gives the same ordinary puncture and $|S-T|\le C$, where $S$ now denotes the other ordinary coordinate. That estimate uses just the two nonparallel directions and the two long ordinary lists.

For clarity, take the space of meromorphic functions on $Z$ with poles of order at most $N$ at each ordinary infinity. On $Z\times Z$ its tensor square has dimension $(2N+1-g)^2$ for large $N$, with $g$ the genus. At each of the two ordinary diagonal pairs use $s=1/T,t=1/S$ and kill all coefficients of $s^i(t-s)^j$ in $(st)^N R$ for $i+2j<b_N=\lfloor12N/5\rfloor$. This costs at most $b_N^2/4+O(N)$ per pair, leaving a nonzero $R$ in that space. The global bound for $\log|R(P,Q)|$ is $N(L_P+L_Q)+O(1)$. On the paired part it improves to $(2N-b_N)L_P+O(1)$ since $t-s=O(s^2)$ and $L_Q=L_P+O(1)$. By (8) the upper bound for its mean tends to $-\infty$ at fixed sufficiently large $N$. The pullback is holomorphic and hence vanishes identically by the submean inequality, dividing out a possible finite order zero at the origin as in Section 4 of the nonparallel theorem. The zero divisor gives the required compact curve.

Finally apply [the compact curve argument, Section 1](several-poles-over-the-same-point.md). In each auxiliary tree there is only one marked vertex, away from the root, so an infinite reduced path avoiding it exists. That argument rules out an auxiliary partner over an ordinary infinity on the compact normalization by changing the access path. It gives equality of the pulled back differentials for one of the waves and the physical conclusion $D'=D$, since the compactness assertion just proved applies to every required germ in the exterior and in the first reflected tiles. This completes the proof.

**What worked.** The change of a distant tail is small, but its first order effect contains the meromorphic differential (4). The double pole in (11) isolates this effect from the motion of the limiting point. The resulting polynomial test excludes positive boundary weight independently of the frequency and of critical points. [Checks](check_reflection_list_variation.py) verify the signed variations, the change of origin, the third derivative and the pole calculation.

**Limits.** Opposite directions do not give the two overlapping growth sectors or the difference $\mu_1-\mu_2$ used here. The proof also uses the simple separated poles and the condition on exceptional neighbors. It gives no uniqueness assertion for a general $C^2$ true obstacle.
