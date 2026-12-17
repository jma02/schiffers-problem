# Comparing the two projections on the double

Let $G$ be the exterior of at least two pairwise disjoint closed disks with centers $c_i$ and radii $a_i$ in the plane, including infinity. Use the [reflected copies of the exterior](two-waves-for-noncircular-images-of-disk-arrays.md). In brief, invert the exterior in each of the circles, then continue by reflection, avoiding adjacent retracings. The copies including their boundary circles will be called closed tiles. The depth of a tile is the number of steps in the reduced list. The points left out are the compact limit set $\Lambda$ given by infinite nested lists.

Assume that $f$ is single valued and holomorphic on $\mathbb C\setminus\Lambda$, has $f(z)=az+O(1)$ at infinity with $a\ne0$, and is regular and injective on the closed original exterior. Assume also that
$$
             |f|\le C(1+l)^N\quad\text{on every closed tile of depth }
                           l\ge1                                          \tag{1}
$$
for fixed $C,N$ with $N\ge0$. This includes maps bounded on bounded subsets of their domain with a common bound near $\Lambda$, for instance the Hölder maps of the linked paper. We do not assume any comparison of derivatives on reflected tiles.

Let $K$ denote the bounded planar solid with exterior $f(G)$, ignoring infinity.

**Theorem.** At any $k>0$ the following conclusions hold, against all admissible sound-soft competitors in the indicated dimension.

1. In the plane **any two nonparallel directions prescribed in advance** determine $K$.
2. Suppose $N<1/3$, the array is symmetric about the real axis and $f(\bar z)=\overline{f(z)}$. In $\mathbb R\times\mathbb R^3$ the solid
   $$
                        D=\{(x,y): x+i|y|\in K\}
   $$
   is determined by **one prescribed direction**, including either axial direction. In particular this deals with an opposite pair on the axis.

In both conclusions determination means that equality of the complete complex far-field patterns for the stated directions implies equality of the solids. Neither symmetry nor analytic boundary is required of the competitor. The assumptions allow coincident limiting values of the reflected coordinates and critical points on the reflected tiles. We give a noncircular example in Section 4.

## 1. Estimates for a variable number of reflections

For the first assertion rotate so the first direction is 1. This rotates the physical map and preserves (1). For the second assertion a nonaxial direction is covered by [the rotational theorem](../scratchpad/soft-rotational-obstacles-all-rivals.md). Reverse the axis if necessary. By Section 1 of [the four-dimensional proof](four-dimensional-axial-arrays.md), axial matching forces rotational invariance of the competitor. In the meridian plane with signed transverse coordinate $r$, multiplying the total field by $2ir$ gives an odd Helmholtz solution with outgoing correction, zero on the meridian walls. Write $X=x+ir,\ Y=x-ir$ in that plane, and use the same two complex coordinates in the planar assertion. We use the following two choices of incident term and their signed versions from physical conjugation:
$$
        e^{\alpha(X+Y)},\qquad (X-Y)e^{\alpha(X+Y)},\qquad
                         \alpha=\pm A,\quad A=ik/2.                       \tag{2}
$$
For the second planar direction replace the two coefficients in the exponential by $\alpha_2=ik\bar d_2/2,\ \beta_2=ikd_2/2$ and allow simultaneous reversal of their signs.

Use the compact double $Z$ obtained by gluing the original exterior and its conjugate along corresponding boundary points. Its two infinities are $p_z,p_w$. The charts on the two halves at infinity are the physical coordinates $f$ and $f^\#(w)=\overline{f(\bar w)}$. The respective reciprocals are local parameters. At an end call the large physical chart variable $T$, regardless of which half it is on. A list from this end starts by taking the inverse exterior map and then applying the parameter changes
$$
          z\mapsto\bar c_i+\frac{a_i^2}{z-c_i},\qquad
          w\mapsto c_i+\frac{a_i^2}{w-\bar c_i}
$$
in alternation. Apply the physical map of the resulting plane after each step. The resulting coordinates are $X_0(T)=T$ and
$$
       X_j(T)=u_j+v_j/T+O_j(T^{-2}),\qquad j\ge1 .
$$
Use a second copy of this notation with $S$ and primes. In the physical comparison the actual coordinates are the final coordinates of the lists. The initial steps, indexed by 1 here, are the steps **from the respective infinities**.

We use the continuation and ray estimates of [the noncircular array proof, Section 2](two-waves-for-noncircular-images-of-disk-arrays.md), [the estimates allowing small angles, Sections 2–3](one-wave-pairing-of-all-ends.md), and Section 2 of the four-dimensional proof. We spell out the uniformity needed under (1). The mixed equation is $V_{XY}=-(k^2/4)V$. The continuation on the product of the disk covers of $Z\setminus\{p_z,p_w\}$ uses the physical coordinate differences and differentials in its integral, with no division by any derivative. The original wall identity gives the first transfer, and the remaining continuation is by the same Volterra equations through successively shorter lists. This is local on finite paths away from the punctures, so (1) more than suffices for existence.

Let $M\ge2$ bound the two lengths of the compact prefixes and numbers of crossings as in the small-angle proof. Include cutoff turns in those prefixes. Use $P(M)$ for a positive polynomial upper bound which can increase from one use to the next. On every list under consideration, $j\le CM$, and uniformly for $|T|$ above a fixed constant,
$$
      |u_j|+|v_j|\le P(M),\qquad
      |X_j(T)-u_j|\le P(M)/|T|,\qquad |X'_j(T)|\le P(M)/|T|^2.            \tag{3}
$$
These follow by Cauchy in $1/T$ on a fixed disk and (1), after reduction of retracings. In particular $u_1,v_1$ range over fixed finite sets. On compact prefixes the same polynomial bounds on the coordinates and their derivatives hold in finitely many slightly enlarged parameter charts by Cauchy. For a chart across a seam use also the adjacent tile, canceling one step when appropriate. These charts stay away from the two punctures. Thus all physical prefix lengths are polynomially bounded.

As in the small-angle proof put $Z_1=AT,Z_2=AS$ smoothly cut off to zero off the ends and $R=\max(1,|Z_1|,|Z_2|)$. When at most one actual variable is on a direct large end, for $0<\delta<1/10$ we have, for fixed $C,B$,
$$
 \begin{gathered}
 R>C(M/\delta)^B,\qquad \max_i|\Re Z_i|\ge\delta R\\
 \Longrightarrow\quad
 \Re Z_1,\Re Z_2\text{ have the same sign},\quad
 \min_i|\Re Z_i|\ge \delta R/2,\qquad
 |\Re(Z_1-Z_2)|\le C M^N+j_0\big|\log(|T|/|S|)\big|,                          \tag{4}
 \end{gathered}
$$
where $j_0=0$ in the plane and 1 in four dimensions.

Here are details on passage from the estimates cited above to (4). Set $\gamma=c\delta$ with $c$ sufficiently small. Increase the starting radius on the terminal rays to $t_0=K(M/\gamma)^b$ with $K,b$ large fixed. The added prefix lengths, coordinates and number of crossings cost only a polynomial in $M/\gamma$. The kernel estimate and Volterra inversions in Section 2 of the small-angle proof thus give an error at ray length $t$ of size at most $\exp(P(M/\gamma)+\gamma t)$, after absorbing factors $\exp(P(M/\gamma)\sqrt t)$ and decreasing the initial choice of $\gamma$ by a constant factor if necessary. To check the inversions, on compact pieces the argument differences and path lengths in the weighted arclength norm there are polynomially bounded. Choosing a polynomial weight rate bounds each integral norm by $1/2$, and there are $O(M)$ such inversions.

On terminal rays for a differentiated reflected coordinate the kernel bound for $t\ge s\ge t_0$ becomes
$$
        P(M)t s^{-2}\exp\big(P(M)\sqrt{(t-s)/s}\big).
$$
Indeed (3) controls its difference by $P(M)(1/s-1/t)$, and the other coordinate has size at most $t+P(M)$. The integral norm after weighting by $e^{-\lambda t}$, $\lambda\ge\gamma$, costs $P(M)/(\gamma t)$ by absorbing the square root into $\gamma(t-s)/2+P(M)/(\gamma s)$ and splitting at $t/2$. This works also with an extra factor $t$ in the norm. Choose $b,K$ large enough that these small errors sum to less than $1/4$ at $t_0$ over $CM$ steps. For a differentiated direct coordinate, composing on the right with the inverse constant convolution as in the small-angle proof leaves the second kernel argument $X_j(t)-u_j$. The bound from the series is $P(M)t^{-1}\exp(P(M)\sqrt{(t-s)/t})$, again giving a small integral norm. Constant convolutions and their inverses have norm at most $\exp(P(M)/\gamma)$, allowed in the prefix error. On incident inputs all retraced homogeneous transfers cancel exactly. There is only one first step from a large variable on a reduced nonempty list. Its exponential multiplier uses $u_1$, which is uniformly bounded. The subsequent errors total $P(M)/(\gamma t)$ relative to the growing exponential, by applying the two norm bounds to the identity plus integral factors and their inverses. The final integral against a reflected differential with endpoint $t\ge c'\delta R$ has relative cost bounded on its last half by
$$
          \frac{P(M)R}{\gamma t^2}\exp\left(\frac{P(M)R}{\gamma t^2}\right).
$$
The earlier half is exponentially smaller. For the linear incident factor differentiate only the transfer on an exponential input in the coefficients $(a,-k^2/(4a))$ at $a=\alpha$, as in the four-dimensional proof. Cauchy's estimate on a circle of radius $c''\gamma$ costs one extra power of $\gamma^{-1}$ for the relative error, and differentiating the exponential supplies the linear factor.

Explicitly, for two nonempty lists the leading contributions from (2), on rays with signed real rates at least $\delta R/2$, are respectively
$$
   (-1)^l e^{\alpha(T+u_1)},\quad (-1)^{l'}e^{\alpha(S+u'_1)}
           \quad\text{or}\quad
   T e^{\alpha(T+u_1)},\quad -S e^{\alpha(S+u'_1)} .                        \tag{5}
$$
Their relative errors cost $P(M/\delta)/R$. For a direct end use the full incident term there. Its opposite argument has size $O(M^N)$ by (1), and the extra linear factor, if present, has modulus comparable to the large coordinate. Thus the logarithm of the leading coefficient in modulus, after accounting for the linear factor, can cost $CM^N$ in this case. Choosing the largest real rate and its growing sign forces the other rate to be at least $\delta R/2$ with the same sign, since otherwise the crude exponential bound with the cutoff rate $\gamma$ cannot balance it. Comparing moduli proves (4). For two nonempty lists one can keep a constant instead of $CM^N$.

## 2. The compact curve

Start with a reached physical zero arc on a regular inverse chart in the original exterior or in an open first reflected tile, using conjugate physical paths. Use all the fields required in the assertion under consideration, including their physical conjugates. Pass to the normalized complex zero curve in the product of disk covers, then its universal disk. Both projections are nonconstant by the real arc. We show that the image in $Z\times Z$ lies in a compact analytic curve.

If there are just two disks, $\Lambda$ consists of two points. Near each, (1) gives at most a power of $1+|\log\operatorname{dist}(\cdot,\Lambda)|$. Indeed the nested disks of depth $l$ have diameters at most $C\rho^l$ with $0<\rho<1$ and contain the corresponding limit point. Each singularity is removable by the Laurent coefficient estimate, so $f$ is affine. Both theorems in this case follow from the [two-disk](one-wave-two-disks.md) and four-dimensional array proofs. We use at least three disks below.

Use Sections 1–4 of [the branching argument](one-wave-three-or-more-disks.md) and Section 3 of the four-dimensional array proof. Here are the modifications, including the losses in (4). Use the differential on $Z$ with purely imaginary periods and principal parts $d(AT)$ at the two punctures, in their respective physical coordinates. Existence follows by prescribing the residue-free principal parts and adjusting by holomorphic differentials to kill the real periods as in the branching argument. Write $\Phi$ for the difference of its primitives on the two projections. Then
$$
    |\Re(\Phi-Z_1+Z_2)|\le C,\qquad |\Phi-Z_1+Z_2|\le CM .                 \tag{6}
$$
This uses the compact double and its two puncture parameters. There is no path dependence of the real parts.

Use the successive Dirichlet means $\mu_s$ there, with upper scale $R_s=e^{H_s}$ and a return cut when the first projection reaches the original rim. The underlying tree, height and compact path estimates use the parameter disks, so (2), (5), (6) of that argument hold with our local charts. For example the change of the logarithm of the unfolded coordinate at infinity is bounded, with bounded derivatives in the compact transition. The moment estimate remains $\int M^b\,d\mu_s\le C_b(1+H_s)^{3b}$ for $b\ge1$, and also for smaller positive $b$ by Jensen. On the main cuts the triggering real part exceeds $R_s^{1-\tau}$ in modulus up to a fixed factor after removal of the tips and $M>R_s^\tau$ as there. Choose $\tau$ sufficiently small for (4). The return restriction prevents two direct large ends after the first step. On the first step discard triggering empty lists as there. Hence the two heights are at least $H_s/2$ for the purpose of the short-list bound. The retained main masses $\nu_s$ are at least $1/2$ and have two nonempty lists.

We need only
$$
                    \int|\Phi|^2\,d\mu_s\le C(1+H_s)^{6N}+C.              \tag{7}
$$
On the regular main cuts, including stops for short lists, (4) and (6) give $|\Re\Phi|\le C_\epsilon M^N+\epsilon|\Phi|$ for any fixed $\epsilon>0$. Indeed if $|T|,|S|$ are within a factor two the logarithm is bounded. Otherwise $|T-S|\ge cR$ there and $M\ll R$, so $|\Phi|\ge c'R$ at large scales and the logarithm is $O(1+\log R)$. On return cuts use $|\Re\Phi|\le C\delta_0|\Phi|+P_{\delta_0}(M)$ with arbitrarily small fixed $\delta_0$, by (4) and the compact first projection. The polynomial error squared on returns is summable by the return mass estimate and the path moments, just as for (9) of the branching argument. Previously stopped parts retain their mass and the same pointwise estimates at their stopping points. The bounds for the artificial and exceptional cuts are unchanged. Thus (7) follows by absorbing the two small multiples using $\int|\Phi|^2=2\int(\Re\Phi)^2-\Re(\Phi(0)^2)$.

For fixed small $\epsilon>0$, on $\nu_s$ retain points with $M\le H_s^5$, $|\Phi|\le H_s^{3N+2}$ and triggering real part of modulus at least $\epsilon R_s$. By (7), the path moments and the tip estimate in Section 4 of the branching argument, the omitted mass is at most $C\epsilon^{J_0}+o(1)$ with fixed $J_0>0$. On these points both sizes are comparable to $R_s$, $|T-S|\le P(H_s)$ and (5) applies to the growing sign. It follows that $e^{A(T-S)}$ differs from a member of a fixed finite set of nonzero numbers by at most $P_\epsilon(H_s)/R_s$. In the linear case use $S/T=1+O(P(H_s)/R_s)$. Thus at each such point
$$
                  S=T+C_*+O(P_\epsilon(H_s)/R_s),\qquad |C_*|\le P(H_s),  \tag{8}
$$
with $C_*$ chosen to cancel the two constant exponential coefficients, including signs.

For each point the same zero extends onto a sector graph $S=T+C_*+O(1/T)$ at infinity, with constants there allowed to depend on the fixed histories. This is the tube argument of Section 5 of the branching proof. On a small fixed tube around $S=T+C_*$ move the first argument along increasing signed growth, in a narrow sector starting just behind the point. The errors relative to the leading terms are bounded by $P_\epsilon(H_s)/(R_s+t)$ at forward distance $t$, since (3) and the estimates in Section 1 are uniform and the additional turns are bounded. The extra factor $S/T$ gives an error of the same size. Rouché's theorem against $1-e^{\alpha(S-T-C_*)}$ supplies a unique simple zero, and all other identities persist by continuation.

We prove that the possible $C_*$ form a fixed finite set.

* **Planar case.** At infinity along this graph the second direction sees coefficients $\alpha_2$ or $\beta_2$ on $T,S$ according to the respective starting halves. If the halves differ, choose a ray inside the sector on which the two real rates differ and one of the signs yields a strictly larger positive rate. This is possible since $\alpha_2\ne\beta_2$. The fixed-list transfer for that wave gives a contradiction. Thus the starting halves agree. For $j=1,2$ denote the coefficients in that half and the other half by $A_j,B_j$. Compare moduli of the leading terms along a growing ray for each wave, reversing signs as necessary. This gives
$$
                       \Re\{A_j C_*+B_j(u'_1-u_1)\}=0 .                 \tag{9}
$$
Since $B_j=-\bar A_j$ and $A_1,A_2$ are independent over $\mathbb R$, $C_*=\overline{u'_1-u_1}$. This proves finiteness with no restriction on $N$.
* **Four-dimensional case.** We require the first polynomial construction in Section 3 of the four-dimensional proof. Its terms are $Q_j e^{j\Phi}$ with integer index $j=0,\ldots,m_0$ and inverse character coefficients of pole order at most $L$ at both punctures in each variable. The same vanishing order $6L$ at the finite limiting constants works, since powers of $H_s$ in (8) cost only $O(\log H_s)$ after taking a logarithm. The only change to the mean inequality is the term $m_0\int|\Re\Phi|\,d\mu_s$, now $O(1+H_s^{3N})=o(H_s)$ by (7) and $N<1/3$. Thus a nontrivial polynomial relation holds. Substitution of $a=1/T,\ 1/S=a/(1+a t),\ e^{A(T-S)}=e^{-At}$ gives a nonzero analytic germ after clearing poles as there. Preparation and normalization put $S-T$ on one holomorphic branch in a finite root of $1/T$. The two signs can consequently be compared on that same branch. On fixed lists the corrections to the two leading linear terms in (5) are
$$
             1+(2\alpha v_1-u_1)/T+O(T^{-2}),\qquad
             1+(2\alpha v'_1-u'_1)/S+O(S^{-2}).
$$
Indeed the first transferred exponential has correction $2\alpha v_1/T$ by the calculation of (3) in the noncircular array proof. The later bounded steps and final bounded integral start at order two. Differentiating the exponential factor in the incident coefficient, with the appropriate sign for the starting half, gives the additional $-u_1/T$ after division by the leading linear factor. This uses only a Taylor expansion of each fixed coordinate and is valid also for $v_1=0$. Writing $S=T+C_*+D_*/T+o(1/T)$, the first order comparison gives
$$
                 \alpha D_*+C_*=2\alpha(v_1-v'_1)+u'_1-u_1
                           \qquad (\alpha=\pm A).                        \tag{10}
$$
The coefficient exists since the branch has the $O(1/T)$ remainder on its initial sector. Hence $C_*=u'_1-u_1$, proving finiteness.

For both problems use the final polynomial construction, Section 6 of the branching argument. In $a=1/T,\ b=1/S$ we have $b-a=O(R_s^{-2})$ and $b-a+C_*a^2=O(P_\epsilon(H_s)R_s^{-3})$. For $n$ possible shifts choose $\eta>0$ with $n(2+\eta)^2<2(2n+1)$. Using the product of the $n$ factors $b-a+C_*a^2$ in that construction, order $h=\lfloor(2+\eta)L\rfloor$ at the four puncture pairs costs at most $2nh^2/(2n+1)+O_n(h+1)$ conditions. This is less than the available $(2L+1-g)^2$ for large $L$, where $g$ is the genus of $Z$. The log bound on the retained good points is $(2L-h)H_s+O(\log H_s)$, and away from them only the two pole heights enter. The omitted mass can be made arbitrarily small, and the earlier permanent stops contribute $o(H_s)$ by summability. The same mean contradiction supplies a nonzero meromorphic equation on $Z\times Z$. This proves the compact curve assertion.

## 3. The two projections coincide up to reflection

Let $P,Q$ be the two projections to $Z$ from the normalization of the compact irreducible curve through the germ. They are finite surjective maps. The field identities persist along paths on this normalization avoiding inverse images of the punctures, using the corresponding determinations. We will use **all** inverse images of the two punctures.

At any point $q$ over a puncture of $P$, we can arrange a nonempty first list by changing the continuation path. For clarity, stop close to $q$ and append powers of a loop there before the short terminal approach. Under $P$ a loop going out through one seam and back through a different one, avoiding the finite forbidden and critical values, has a positive power lifting to a closed loop by finiteness. Thus the reduced list can be made arbitrarily long. The same applies under $Q$ if it too ends at a puncture. If $Q$ instead stays regular at a finite point, the first reflected trace grows on a suitable ray with no balancing exponential, impossible by (5) and the fixed-path estimates. This also applies to a finite point on a seam using its local charts. By symmetry of the argument the puncture preimages for $P$ and $Q$ coincide as sets.

We can arrange both lists nonempty with any specified first step **from the large coordinate** for $P$. First make the $Q$ list nonempty. Next use high powers of the loop just described for $P$, returning by the specified circle. In the other projection the added loop either reduces to the empty word or has powers of unbounded reduced length: cyclic reduction of the even word gives this directly. Thus the $Q$ list remains nonempty for high powers. The last crossing toward the puncture for $P$ is the prescribed one. This is the path change of Section 4 of the four-dimensional proof; it leaves the meromorphic germs $T,S$ at $q$ unchanged.

Both large coordinates now have the same pole order and leading term. Otherwise some ray in a local parameter and one of the signs in (2) give a strictly larger positive rate on one side, with two bounded actual arguments. Next $S-T$ has no pole by (4) on growing sectors with fixed lists. Write $S=T+C_q+o(1)$. For the planar case the second direction forces the same starting half, and (9) gives $C_q=\overline{u'_1-u_1}$. For the axial case (5) first improves the remainder to $O(1/T)$ along a growing ray and (10) gives $C_q=u'_1-u_1$. These comparisons are on the meromorphic germs at $q$ and have no unknown change of branch between signs.

In the planar case the two sets of possible first target values are identical because the starting halves coincide. In the axial case they are identical even for opposite starting halves, by symmetry of the array and $f$. The value $C_q$ is fixed for every change of paths. Since every first target on the first side can be attained, translation by $\overline{C_q}$ or $C_q$, respectively, sends a finite nonempty set into itself. Iteration forces $C_q=0$. This reasoning requires no distinction between circles with the same target. We have proved
$$
               S-T\longrightarrow0\qquad\text{at every such }q.           \tag{11}
$$

Let $\omega$ be the differential used in (6). Then $P^*\omega-Q^*\omega$ is holomorphic by (11), including at ramification points. Its periods are purely imaginary. The real part of its primitive is a global harmonic function on a compact connected surface, hence constant. Thus
$$
                                 P^*\omega=Q^*\omega.                     \tag{12}
$$
If the two puncture values agree at even one $q$, take the same local primitive $F$ of $\omega$ there. It has a simple pole with expansion $AT+\text{constant}+O(1/T)$. By (12) the difference $F(P)-F(Q)$ is constant locally and tends to zero by (11). Since $1/F$ is a local coordinate, $P=Q$ locally and hence globally.

In the axial case there is also a holomorphic involution $J$ interchanging the two halves by the identity of their numerical parameter coordinates. Indeed the symmetric array makes the two copies identical and the same gluing applies after the exchange. The physical charts at infinity agree under $J$ since $f^\#=f$. Thus $J^*\omega=\omega$ by uniqueness of the period normalization. If the punctures at $q$ differ, replace $Q$ by $JQ$ in the preceding local argument. We obtain $P=JQ$ globally.

On the real arc $Q=\tau P$ where $\tau$ is the antiholomorphic reflection of the double interchanging the halves by conjugation. In the planar case $P=Q$ forces the arc onto a seam. In the axial case the other possibility $P=JQ$ requires the **unfolded parameter to be real** in the open tile. In the original exterior this gives precisely the physical axis. In a reflected tile these real parameters need not give physical axis points.

## 4. Recovering the physical solid

The last-exit argument and the local comparison at contact apply on the regular original exterior and rim collars. An open exterior patch would yield a real analytic zero arc, by regular nodal structure of a nontrivial quadrature. In the axial case a meridian wall cannot follow the physical axis, since its normal at axial points is axial. Thus the competing solid is contained in the reference solid. For the contact argument, in an inner collar one must also consider the reflected tile. At a nonreal point of the parameter circle the unfolded parameter in a sufficiently small inner collar stays nonreal. At a real circle point the circle is centered on the real axis by symmetry and disjointness, so inversion preserves the real line and $f$ maps real points to real points. Thus the additional real-parameter alternative cannot give a wall patch leaving the rim at contact. Contact is open as well as closed along the rim and forces inclusion of the whole corresponding component by connected exterior.

If a component is missed, use a path starting in its free collar and entering its first reflected tile, in the unfolded variable going out to infinity on a growing ray. In the axial case stay strictly on one side of the real axis in the **unfolded** exterior, choosing a side meeting the circle. Such a path exists: the upper part of the exterior of a symmetric disk array is connected, since one can reflect paths there by taking absolute imaginary parts and then perturb off the line. The lower part works as well. Avoid the isolated critical points of the physical map and choose the growing sign to suit the terminal ray. A first earlier contact with the competitor gives a forbidden zero arc on a regular chart in the open tile. Otherwise continue to the end of the path. Its physical image has finite length by (3) on this fixed list, with bounded field and first derivatives by agreement with the competitor up to the limit, including a boundary limit. Differentiating the characteristic formula along the two conjugate paths and applying Gronwall as in Section 5 of the four-dimensional proof then bounds both traces. The first reflected trace grows exponentially by Section 1, a contradiction. Hence no component is missed. Rotational invariance recovers the full solid from the section in the axial case.

**Example.** In the symmetric array with centers $101i,-101i,175,58$ and respective radii $100,100,100,15$, use Section 3 of the noncircular array proof with the rigid motion $z\mapsto-i(z-101)$. Transport its positive measure to the disk at $175$ by one further inversion in that circle, and average with its conjugate. Inversion on the original supporting disk is bi-Lipschitz, carries the limit set there into the limit set, and preserves the ball mass bound up to a constant. The resulting nonzero symmetric measure $\mu$ is supported strictly inside the disk at $175$. For small real $\epsilon\ne0$ use
$$
                        f(z)=z+\epsilon\int\frac{d\mu(\xi)}{z-\xi}.
$$
The Hölder estimate there gives (1) with $N=0$, and $f$ is real under conjugation. Its nonzero $1/z$ coefficient and the disk automorphism argument there exclude circularity of each of the four walls. Revolving gives three physical components, two meeting the axis and one away from it.

**What worked.** Fixing the local displacement at *every* puncture makes the difference of the pulled-back differentials holomorphic. Equality of their real-normalized primitives near just one matched pole then determines the whole correspondence.

**What needed care.** The exponential coefficient for an empty list can cost $CM^N$ in positive logarithm, even though both reflected contributions in (5) have fixed leading coefficients. For the axial first polynomial we used $3N<1$. The planar argument here needs nonparallel directions. The [checks](check_double_projections.py) cover the coefficient comparison, the finite translations, the growth exponents and the symmetric example.
