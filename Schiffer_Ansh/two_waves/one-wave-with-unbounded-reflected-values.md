# One prescribed wave with unbounded reflected values

Let $G$ be the exterior of $m\ge3$ disjoint closed round disks including infinity, and let $\Lambda$ be the reflection limit set. Write $N_n(E)$ for the number of depth $n$ nested disks meeting $E$.

**Theorem.** There exist $h,\tau>0$ depending only on the circles with the following property. Suppose $E\subset\Lambda$ is nonempty and compact and
$$
                          N_n(E)\le C e^{hn}.
$$
Let $f$ be regular and injective on the closed exterior, single valued and holomorphic on $\mathbb C\setminus\Lambda$, with $f(z)=az+O(1)$ at infinity, $a\ne0$. On bounded parts of the plane require the following for $0<\delta\le1$ and $z,z'\notin\Lambda$ with distances at least $\delta$ from $E$:
$$
      |f(z)|\le C\delta^{-\tau},\qquad
      |f(z)-f(z')|\le C\delta^{-M}|z-z'|^\alpha                             \tag{1}
$$
for some $M<\infty$ and $0<\alpha\le1$. The constants here can depend on the bounded set. Then at **every** $k>0$, **each single prescribed incident plane wave** determines the solid with exterior $f(G)$, ignoring infinity, against all bounded sound-soft $C^2$ competitors with connected exterior.

Condition (1) allows actual divergence at $E$. The last section gives an example. In particular the conclusion includes every prescribed pair, including opposite directions. No derivative assumption at any disk center is made.

Use the notation of [the separation proposition](separating-the-exponential-on-long-lists.md). We prove its conclusion (2)–(3) here. Once obtained, [the period and physical-wall proof](one-wave-without-a-center-condition.md) applies without any estimate on deep tiles. Its continuations and ray estimates after choosing a graph are on fixed histories. Fixed-path continuation only needs holomorphy off $\Lambda$, and all first reflected tile charts are regular as functions of the parameter, allowing isolated critical points of the physical map. The compact-germ argument of Section 1 of [the curved array proof](one-wave-for-curved-images-of-disk-arrays.md) also uses just finitely many tiles on any one access. Specifically it changes a fixed path by a finite number of loops, uses the leading comparisons with two nonempty lists or one large end against a regular point, and then works with differentials on the compact normalization.

## 1. Keeping a polynomial bound on the paths

Use $q<1$ large enough for the geometric estimates (2) of [the limit set proof](poles-on-the-reflection-limit-set.md), (2) of [the reflected list proof](reflected-lists-at-an-ordinary-infinity.md) and the terminal return bound there. The base of these exponentials is independent of $f,k$ and the chosen arc. Fix
$$
          0<h<(-\log q)/100,\qquad 0<\eta<1,
$$
where $\eta$ is the lower Lipschitz constant, decreased if necessary, in the nested disk separation estimate of Section 2 of the limit set proof. We choose a large $K_0$ depending only on geometry, then $\tau>0$ so small that
$$
                           K_0\tau|\log\eta|<1/8.                         \tag{2}
$$

In the successive means of [the branching argument, Section 3](one-wave-three-or-more-disks.md), add seam stops at each level $H=2^{j-1}H_1$. Stop on the first separating seam on either disk cover that would introduce a prefix of $E$ or its reversal, of length $n=\lceil K_0\log H\rceil$, into the reduction of **any** subwalk. The conjugate plane uses the same labels. These are precisely the second type of seam cuts of [the positive fraction proof, Section 1](a-positive-fraction-of-bounded-shifts.md). Keep the original return and ordinary cuts of the branching argument, with no low original-tile height cutoff. The new forbidden lengths are nondecreasing, so continued points of a preceding step are still on the allowed sides. A longer forbidden word contains a shorter one, for either orientation.

The mass newly stopped on these seams at this step is
$$
                  O(H^{-a})+O((1+H^2)^2(e^h q)^n)                         \tag{3}
$$
for any fixed $a$. Indeed hyperbolic distance greater than $H^2$ costs less than any inverse power by the exponential moment estimate of [the growth proof, Section 1](a-larger-growth-class-on-the-reflected-tiles.md). For smaller distances apply the positive harmonic majorants in (2) of the limit set proof. The estimates apply to the successive averages: positive harmonic functions have unchanged mean, and the distance majorants for the largest height work throughout all preceding domains. In particular for the path size $L$ (one plus smoothed cylindrical distances) the moments of order $b$ are $O_b((1+H)^{3b})$ as before.

On the allowed sides, every finite compact or reflected coordinate and its first chart derivatives needed in the comparison are bounded by $O_f(H^{1/8})$. This follows from (1)–(2), since the separation is at least $c\eta^{n+2}$ by Section 2 of the limit set proof. There every intermediate coordinate uses a reduction of a subwalk. A seam endpoint uses the retained side and at most one extra step for enlarged charts, which costs only a fixed factor in this distance bound. Use Cauchy's estimates in the enlarged charts. The modified geodesic accesses have polynomial cost in $H+L$ by the path estimates, including the turns replacing cusp excursions without changing the seam labels.

Here is the choice of loss in (3). With size bound $O_f(H)$ in the preceding paragraph, the thresholds at a fixed angular margin in (4) of [the double comparison](comparing-the-two-projections-on-the-double.md) are bounded by $C_{f,\epsilon}(1+H+L)^B$ with a fixed finite exponent $B\ge1$. The exponent can be chosen before $K_0,\tau$, since only polynomial cost in the numerical bound and path size is used in the kernel estimates of Section 1 there. At a variable margin include its inverse in the same polynomial, increasing $B$ once if needed. On a new seam stop one projection is compact and for $\Phi$ in (5) of the separation proof we have
$$
                |\Re\Phi|\le C\epsilon|\Phi|
                           +C_{f,\epsilon}(1+H+L)^B .                    \tag{4}
$$
Indeed if the other end exceeds the threshold, the signed growing rate is impossible at a fixed margin $\epsilon$ by the comparison, since the first projection is compact. Off that margin compare the real part to $\epsilon$ times the large modulus, allowing the primitive error $O(1+L)$ as in (4) of the positive fraction proof. By Cauchy–Schwarz the integrated square of the polynomial term on these new stops costs at most a constant times $(1+H)^{6B}$ times the square root of (3). To guarantee summability take, more specifically,
$$
                      K_0(-\log q-h)>20+16B,\qquad a>20+16B.
$$
Use this choice in (2).

At returns use (4) also, with the exponentially small return mass. On regular main cuts the signed rate difference is at most $O_f(1+H^{1/8})$, including a possible direct end. With two nonempty lists it is bounded by a fixed constant. These are the two comparisons following (5) of the double comparison. To apply them at a shrinking margin, use the small power of $e^H$ and the path exceptions of Section 3 of the branching argument with the power chosen sufficiently small for $B$. The factor $H^{1/8}$ is absorbed in the polynomial thresholds. On a direct end use the full incident with the opposite actual argument in its exponential. When the opposite end has comparably large signed growth this is the same principal factor as before, with its log modulus altered by at most $O_f(1+H^{1/8})$. The tip and large-path exceptions have the same summable square costs as in that argument. First-step costs are fixed. Since (3) is summable with arbitrarily small total for large initial height, the retained mass can still be kept above $1/2$.

Apply the mean identity for $\Re(\Phi^2)$, taking $\epsilon$ in (4) small and absorbing the resulting small multiple of the second moment. This gives
$$
                    \int|\Phi|^2\,d\mu_j=O_f(1+H^{1/4}).
$$
In particular $\int|\Re\Phi|=o(H)$. On the good part with two nonempty lists the first targets range over a fixed finite set. At a fixed angular margin, with $L\le H^5$, the relative errors in their leading terms are $O_f((1+H)^{b}e^{-H})$ for some fixed $b$, by the same polynomial threshold estimates. Thus (4)–(7) of the separation proof and the cylinder-limit argument there still apply. Indeed the exponential polynomial needs only the $o(H)$ first moment, and the axis curves and shift count need polynomial bounds on the good part. No regularity at the points of $E$ was used.

## 2. Conditional bounds for continuing a list

Write $\nu$ for either limiting infinite-list measure with the starting half specified, using the construction in Section 1 of the separation proof. We need a refinement of the reflected list proof. With $q_1=\sqrt q$, every prescribed consecutive block of $s$ letters **after** an arbitrary fixed prefix, conditional on that prefix, has relative mass at most
$$
                              C q_1^s,                                    \tag{5}
$$
uniformly in the length of the prefix and the position of the block after it. Relative mass means the mass of the intersection divided by the mass of the prefix cylinder. These are deterministic measures for the given waves.

Without conditioning on a prefix, the estimate follows by using $K=q^{-s/2}$ in the bound $C/K+C(K+1)q^s$ of Section 2 of the reflected list proof and passing to the limit at each fixed position. The finite-mean bound there applies here since the positive lift heights have unchanged mean under successive averaging and the distance bound remains $O(H)$. The two starting halves have positive mass.

To prove (5), root a copy of the reflected tiling in the given half. For any finite union $B_0$ of cylinders of ends of its tree there is a bounded nonnegative harmonic function on the filled tiled surface whose value at the root ordinary point is $\nu(B_0)$. In each tile express the same ends by their reduced lists starting at that tile. Use $2\pi$ times the corresponding tagged density of Section 1 of the reflected list proof for that half. The labels differ across a seam by prefixing its letter and canceling an immediate repetition. Thus the densities continue through the seam by that proof. The ordinary punctures have been filled by bounded removability. This constructs the function on the whole tree of tiles. The functions are monotone in the selected ends and agree with their masses at the ordinary points in the corresponding coordinates. Values on the closed tile are comparable to those at its ordinary point by a uniform Harnack chain, since a slightly enlarged filled tile is compact in normalized coordinates and there are only finitely many types.

For a nonempty prefix $u$ let $h_u$ be this function for its cylinder, $h_*$ for the subset imposing the later block. At the terminal tile of $u$ the prefix condition requires just that the next letter not be the edge back. Its mass there is bounded below by a positive constant, by positivity of every cylinder in the two halves. The subset mass there is at most $C q_1^s$ by the unconditioned bound. Thus on the entrance seam of this tile $h_*\le C' q_1^s h_u$. The inequality extends to the entire root side. Indeed exhaust that side by tiles to depth $n>|u|$. From a boundary tile there, reaching any of the specified ends requires a fixed initial string of length at least $n-|u|$ toward the common ancestor. Hence $h_*$ on the outer cuts is $O(q_1^{n-|u|})$ by the same unconditioned bound and Harnack comparison. Apply the maximum principle and let $n\to\infty$. Evaluation at the root proves (5).

## 3. The infinite expansions used in separation

Fix a small $0<\gamma<1/4$, to be decreased depending on $M,\alpha$. Put $b_j=\lceil\gamma j\rceil$ for the position $j$ on a list, now using $j$ for a letter index. The depth $j$ disk containing the corresponding ordinary image has nesting address given by the first $j$ applied letters in reverse order. Call the test at $j$ successful if its first $b_j$ nesting letters disagree with every length $b_j$ prefix of $E$, using the conjugate set on the other side. At a success the whole disk has distance at least $c\eta^{b_j+2}$ from $E$. By (1), its image off $\Lambda$ has size at most $C e^{C'\gamma j}$ and oscillation at most $C\rho^{\alpha j}e^{C'\gamma j}$, with $\rho<1$ from contraction and $C'$ fixed independently of $\gamma$. We also have these estimates on the fixed small reciprocal disks of the ordinary germ, with the oscillation bound controlling its positive-order coefficients by Cauchy's inequality.

We can choose **one** $\gamma$ for all orders in the formal matrix calculation (10) of the separation proof. In fact each kernel monomial of index $t\ge0$ contains
$$
          (y-b)^{t+1}(X_j(T)-X_j(T-r))^t X_j'(T-r),
$$
where $b$ is a fixed anchor and $r$ a displacement. Every factor of the potentially large opposite argument is paired with a decaying difference or derivative of the differentiated coordinate. At any fixed order, with successive successful tests, this costs at most a constant depending on the order times $(\rho^{\alpha j}e^{2C'\gamma j})^{t+1}$ after displacement moments. Choose $\rho^\alpha e^{2C'\gamma}<1$. The final frozen opposite argument may instead come from the other list. Its constant term can be kept bounded by discarding terminal prefixes of $E$ of a fixed large length $s$, costing $C(e^h q)^s$ by the return estimate. Shorter terminal lists use finitely many charts. Its higher coefficients are bounded by the successful tests. Thus on lists successful from one fixed $j_0$ onward, with these terminal bounds, the finite-order matrices have exponentially small tails uniformly, with a common exponential rate. The finitely many early terms have fixed bounds for each order.

The total finite-mean cost of failures at $j\ge j_0$ on either list is bounded by
$$
              C/K+o(1)+C(K+1)\sum_{j\ge j_0}(e^h q)^{b_j}                 \tag{6}
$$
by the block bound, using the distance restriction once. The same bound in the limit follows by finite unions and then increasing the number of positions. Almost every infinite list is successful eventually. On such lists the infinite units of the separation proof exist by the preceding matrix estimates.

We claim that almost every such unit belongs to the **finite** collection determined by (11) of that proof. Here is a precise way to pass to the limit, since uniform continuity on the full list space is unavailable. Work along a subsequence with the cylinder limits of Section 1. Fix an arbitrarily small loss. On the two finite lists simultaneously impose success from a fixed index, the terminal bounds and the fixed angular margin estimates, within this loss by (6) and Section 1. Require also $|C|\to\infty$ by taking the lower cutoff to increase sufficiently slowly, using the shift count of the separation proof. Pass to a further limit of these restricted measures on the pair of lists, appending arbitrary infinite prolongations temporarily to define cylinder convergence. Keep the finite chart and leading-factor choices as tags. Each marginal is dominated by its original limit with mass deficit at most the specified loss.

Every point of this restricted support is approached by finite pairs agreeing to arbitrarily many initial places. It is successful from the fixed index, by testing one position at a time. For any fixed truncation of the series, the matrix tails beyond $l$ positions cost $O(e^{-c l})$ with changed prefactors, uniformly on the restrictions. Thus the units from the finite lists converge coefficientwise to the two infinite units, regardless of the temporary prolongations. Apply the axis argument of Section 3 of the separation proof to these sequences. This proves the assertion on each restricted support. The possible axis polynomials come from the **same** (5) there, independently of the losses. Let the losses tend to zero to get the asserted full-measure conclusion.

## 4. Prolonging the chosen finite lists

It remains to justify the much faster approximation (12) of the separation proof. Mere weak convergence from Section 3 would not suffice. We select finite lists that can be continued with the exponential tail estimate all the way from their actual lengths.

At each sufficiently large position $j$ add the following restriction. For every integer $0\le v\le\gamma j/4$, the first $a_j=\lfloor\gamma j/2\rfloor$ nesting letters at step $j$ must differ from letters $v+1,\ldots,v+a_j$ of every address of $E$. Here the symbol $v$ counts future letters and the plane of the address can be either conjugate copy. These extra exclusions at $j\ge j_0$ cost at most
$$
      C/K+o(1)+C(K+1)\sum_{j\ge j_0}(1+j)
                   e^{h(\gamma j/4+a_j+1)}q^{a_j}.
$$
The series converges by the choice of $h$. We can impose all restrictions together while keeping positive mass on the good graphs with escaping shifts. We retain $l,l'\ge H^{1/4}$ and the polynomial bound for $|C|$.

Take one such finite list of length $l$. Under **any** reduced prolongation the test succeeds at $l+v$ for $1\le v\le\gamma l/4$. Otherwise reading past the $v$ added letters in nesting order gives one of the excluded strings at $l$, since $b_{l+v}-v\ge a_l$. For $j>l+\gamma l/4$, a failure requires at least
$$
                   \min(b_j,j-l)\ \ge\ \gamma j/5
$$
specified consecutive letters in the future portion, for one of at most $C e^{h b_j}$ words. Conditional on this exact length $l$ prefix in the **limiting** law, (5) bounds the total remaining failure fraction by
$$
                       C\sum_{j>l+\gamma l/4} e^{h b_j}q_1^{\gamma j/5}
                                   \longrightarrow0 .
$$
Every prefix has positive mass. Thus for each sufficiently long chosen list there exists a prolongation with all later tests successful and unit in the fixed finite collection. Do this separately for the two lists, since there is no condition on the joint law of the artificial prolongations.

The actual two-variable units (8) of the separation proof now differ from the separated quotients (10) there by $O(\exp(-c\min(l,l')))$ in each fixed degree. This proves (12) there by the polynomial shift and length bounds. Sections 3–4 there and the period and physical-wall proof finish the theorem. The measures in this argument select lists in the continuation of a proposed zero arc. No incident direction or obstacle is discarded.

## 5. An unbounded example

Use the four disks of [the noncircular example, Section 3](two-waves-for-noncircular-images-of-disk-arrays.md). There a positive measure on the part of $\Lambda$ inside the first disk satisfies $\mu(B(z,r))\le Cr^{1+\alpha}$ for some $0<\alpha<1$. Restrict to a sufficiently small neighborhood of a support point and normalize to mass one, retaining this bound with a changed constant. Let $L$ be the composition of reflections in two of the **other** disks, sending the complement of the first of those two into the second. Its attracting and repelling fixed points are in those two disks, respectively in the second and the first. Indeed a power of the contraction on nested disks gives the attracting point and the inverse does the same on the other disk. Equivalently in the Möbius coordinate taking the two fixed points to zero and infinity it acts as multiplication by a number of modulus $\lambda<1$. Write $\xi$ for the attracting point. Both points are in $\Lambda$.

Put $r_n=\lambda^n$, and let $\mu_n$ be the image of the restricted measure under $L^n$. Its support is in $\Lambda$ at distances comparable to $r_n$ from $\xi$. The maps $(L^n-\xi)/r_n$ on the support are uniformly bi-Lipschitz by the Möbius coordinate formula. Choosing the original support small enough ensures the scaled supports have diameter less than half their distance to zero, simultaneously for all $n\ge1$. Define
$$
           H_n(z)=\int\frac{d\mu_n(t)}{z-t},\qquad
           J_n(z)=H_n(z)/H_n(\xi),\qquad
           f(z)=z+\epsilon\sum_{n\ge1} J_n(z).
$$
The denominators have modulus comparable to $1/r_n$ by the angular spread bound and positivity. The scaled measures obey the same ball bound with uniform constants. By the dyadic Cauchy kernel estimate in the noncircular example, $\|J_n\|_\infty\le C$ and its $\alpha$-Hölder constant is $O(r_n^{-\alpha})$. The series converges locally normally off $\Lambda$, and the perturbation has exterior Lipschitz constant $O(|\epsilon|\sum r_n)$ by subtraction of fractions, since all supports stay a fixed distance from the closed exterior. Thus small nonzero $\epsilon$ gives an admissible exterior with leading coefficient one.

For $d=|z-\xi|$ small and fixed sufficiently large $B$, terms with $r_n>Bd$ are $1+O(d/r_n)$ by subtraction at $\xi$. Those with $r_n<d/B$ are $O(r_n/d)$. The remaining bounded terms are bounded in number. Consequently
$$
                  \sum J_n(z)=\frac{\log(1/d)}{|\log\lambda|}+O(1).
$$
Thus there is actual unbounded growth, satisfying the first bound of (1) for **every** $\tau>0$ with $E=\{\xi\}$. For two points at distances at least $\delta$ from $\xi$, sum the Hölder bounds for $r_n\ge\delta/B$. For the rest subtraction costs $C r_n|z-z'|/\delta^2$. This proves the second bound in (1), for example with $M=2$.

**What worked.** The measure of a later block can be controlled uniformly after an arbitrarily long prescribed beginning by a comparison on the entrance seam. This permits the finite lists to use infinite expansions with a common error rate. [Checks](check_unbounded_reflections.py) cover the exponent margins, continuation indices and the example's scaling. The ball bound uses the earlier [integer calculation](check_deformed_arrays.py).

**Limits.** The exponent allowed for growth is small and geometry dependent. This proof gives no general result for poles of positive integer order or for arbitrary analytic obstacles.
