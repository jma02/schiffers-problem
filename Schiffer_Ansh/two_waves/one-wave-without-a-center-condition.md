# One prescribed plane wave without a center condition

Let $G$ be the exterior of $m\ge3$ disjoint closed round disks in the plane, with infinity included. Let $\Lambda$ be the limit set of their reflections. Assume $f$ is regular and injective on the closed exterior, $f(z)=az+O(1)$ at infinity, $a\ne0$, and single valued and holomorphic on $\mathbb C\setminus\Lambda$. Suppose it extends continuously to $\Lambda$ and on bounded sets, for each $b>0$,
$$
        |f(z)-f(z')|\le C_b(1+|\log |z-z'||)^{-b}
                                  \quad(0<|z-z'|<1/2).
$$
In particular any positive Hölder exponent suffices. Let $D$ be the solid with exterior $f(G)$, ignoring infinity.

**Theorem.** For every $k>0$ and every incident direction $d$,
$$
     u^\infty_D(\hat x,d,k)=u^\infty_{D'}(\hat x,d,k)
                      \quad(\hat x\in S^1)\quad\Longrightarrow\quad D'=D
$$
for any bounded sound-soft competitor with $C^2$ boundary and connected exterior. No condition on the derivatives at the disk centers is imposed. Thus each wave of any prescribed pair suffices in this class.

Rotate to $d=1$ and write $A=ik/2$. We use [the exponential separation proposition](separating-the-exponential-on-long-lists.md), with all its notation. We work with a real zero arc of the total field off the reference seams, in the original exterior or in a first reflected tile reached across its own rim, in a regular inverse chart. We include the conjugate field in its complexification. Paths in the two coordinates are considered separately on the twice-punctured compact double $Z$. The continued field and its conjugate are holomorphic on the product of the two disk covers, as in [the double comparison, Section 1](comparing-the-two-projections-on-the-double.md). Projected paths, once started on a specified determination, give the continuation. The reduced lists record the walks on the reflected tree after deleting immediate reversals. A path ending in its original tile has an empty list, called direct below. Turns within an ordinary puncture chart do not change this list. All paths before the final rays below are finite, with no uniform bound on their lengths required.

## 1. Two direct ends

A common zero cannot continue to two direct ends with
$$
                          T,S=-iR+O(\log R),\qquad R\to\infty,             \tag{1}
$$
on fixed accesses followed by rays with bounded angle changes. Write $a_0=k/2,\ r_1=|T|,\ r_2=|S|$. The incident term has modulus
$$
                  \exp(a_0(r_1+r_2)+o(1)),
$$
since $|\Re T|+|\Re S|=O(\log R)$. The scattered term is $O(\exp(a_0(r_1+r_2))/\sqrt R)$.

For the latter assertion use the two empty lists estimate in Section 1 of [the single-wave estimates](one-wave-pairing-of-all-ends.md). We explain the minor modification for (1). Subtract the exact incident term. Each scattered trace at a direct end has bound $C_\epsilon e^{\epsilon s}$ for every $\epsilon>0$ at radial distance $s$, also for its derivative, allowing a fixed history. This is the empty-list case of the fixed-path trace estimates, since retraced transfers cancel on the incident input and compact sources contribute at most $\exp(O(1+\sqrt s))$. For the final characteristic formula use radial paths to the actual endpoints from a fixed large cutoff, allowing bounded rotations at the cutoff. The Riemann kernel with arguments $u,v$ has modulus at most $I_0(2a_0\sqrt{|uv|})$ and its $u$ derivative is bounded by $a_0\sqrt{|v/u|}I_1(2a_0\sqrt{|uv|})$. For compact sources use $2\sqrt{|uv|}\le r_1+r_2+O(1)$, with both arguments comparable to $R$. On the first half of the first ray use
$$
                 2\sqrt{|uv|}\le r_1-s+r_2+O(1).
$$
The bound $I_1(t)\le I_0(t)\le C e^t/\sqrt{1+t}$ for $t\ge0$ gives the saving after integration against the trace, taking $\epsilon<a_0$. The last half has a strict exponential loss by the same arithmetic mean bound, using the cruder derivative bound $a_0^2|v|e^{2a_0\sqrt{|uv|}}$. The other ray is identical with variables exchanged. The estimate keeps $r_1+r_2$ in the exponent throughout, so a logarithmic displacement causes no power loss. This proves the assertion.

## 2. A period with no change of tile

Suppose the projected germ is not contained in a compact analytic curve. Use (2)–(3) of the separation proposition. We claim that on either finite cover **every loop returning to its starting reflected tile has period zero** for the corresponding $\eta_i$. Loops avoid the poles and the points over the two ordinary punctures. We may avoid any additional finite set by perturbation. A return here refers to the reduced walk of the projected loop on the reflected covering, with puncture turns ignored. It can be tested by reducing its list of seam labels to the empty word. This property is preserved under conjugation by a path.

Suppose such a loop on the first cover has real period $\Pi\ne0$. Work at the fixed charts in (3) of the separation proposition. The equality $s=t+C$ holds on reached germs with $|\Re C|$ arbitrarily large and $|\Im C|$ bounded. Here $t,s$ are univalent near infinity. Throughout the argument we continue this equality using local primitives, continuing the field identities at the same time. Indeed wherever one primitive is regular in the sense of having nonzero derivative, its local inverse gives a graph parametrized by the other point on its finite cover. The field identities pull back to holomorphic identities on this graph. They persist along a path of such graphs by uniqueness of continuation, including through a branch of the projection to $Z$ on the parametrizing side.

Base the loop at $t_0=-iR_0$ in the first chart with $R_0$ large and fixed. A connecting path to the loop and back has no effect on either period or reduced return. Take $C$ sufficiently large in real modulus. From the germ at infinity one can reach $t_0$ with both coordinates in their ordinary charts, since the plane with the two closed disks $|t|\le r$ and $|t+C|\le r$ deleted is connected for any sufficiently large fixed chart cutoff $r<R_0$. The chosen paths in the charts do not alter the two reduced lists.

While traversing the loop on the first cover the second primitive is $t+C$ with $t$ continued along the loop. The excursion of $t$ from its starting value is bounded on one traversal. Reverse the loop if needed so $\Pi$ and $\Re C$ have the same sign. At the $n$th return the second coordinate is $s=t_0+C+n\Pi$. It stays in its original ordinary chart throughout every repetition since the real displacement grows. Both reduced lists at return are unchanged. We can therefore replace $C$ by
$$
                             C_n=C+n\Pi                                  \tag{2}
$$
with arbitrarily large real modulus **after fixing the two finite lists**.

Choose for each side a fixed path from its chart to a direct end, undoing its finite walk. On the base surface this is obtained by retracing an access to the original half and going to its own ordinary puncture. Perturb the compact part to avoid the finite branch values and projections of poles, without changing the reduced walk, and lift starting at the chosen point of the finite cover. The second path starts at a fixed $s_0$ in the original second chart. We will bring that coordinate to $s_0$ within its chart after following the first path. Both choices are independent of $n$.

There is a small technical point when the new end is ramified or $a_i$ has a zero or pole there. In a local parameter $\zeta$ with $T=\zeta^{-e}$, the first primitive, continued with any fixed determination, has the form
$$
                   t=T+c\log T+c_0+O(|T|^{-1/e}).                        \tag{3}
$$
Indeed the pullback of $\omega/A$ has primitive $T$ plus a regular function, and the logarithmic derivative in (2) of the separation proposition contributes a logarithm plus a regular function. We have used the same letter $t$ for the continued primitive, subtracting the accumulated $n\Pi$ so its starting value is again $t_0$. On a chosen angular sector slightly larger than the closed lower half-plane at infinity it has an inverse with $T=t+O(1+\log|t|)$ on the lower half-plane for large $|t|$, using a fixed sheet. To see this take the root and logarithm on a slightly larger sector of opening less than $2\pi$. On $|T-t|=K(1+\log|t|)$ for sufficiently large $K$, the correction in (3) is smaller than $|T-t|$. Rouché gives a unique simple root there, and the local inverses agree. The same holds on the second side with $S,s$. Choose the terminal portions of the two fixed paths on such determinations, ending far down in the indicated sectors.

For clarity here is the switch between the two paths. Take $s_0=-iB$ with $B$ sufficiently large for the first new inverse and the original second chart, allowing the fixed bound on $|\Im C_n|$. End the first path at $t=-iB$, increasing $B$ first if needed. The compact approach and choice of first inverse are independent of $B$ once a terminal sector has been chosen. The second path from $s_0$ may now be fixed, ending at $s=-iB'$ for a sufficiently large fixed $B'$. Choose $n$ sufficiently large after both fixed paths have been selected.

1. Traverse the first path with $s=t+C_n$ remaining in the original second chart by the large real offset.
2. From $t=-iB$ join to $t=s_0-C_n$ by the straight segment. Both $t$ and $s=t+C_n$ stay far down in the lower half-plane, so the new first inverse and original second inverse apply.
3. Follow the second path, keeping $t=s-C_n$ on the new first determination. On this path $s$ varies in a bounded set independent of $n$, so $t$ stays near a distant point on the positive or negative real axis. The small angular enlargement in (3) suffices.
4. Continue down the ray $s=-iR$, $R\ge B'$, with $t=s-C_n$. Both inverses now stay valid. Both lists are empty, and at fixed $n$ equation (3) and its counterpart give (1).

This is a contradiction by Section 1. All large continuations here were within fixed ordinary charts after the relevant access. No bound on traces uniform in the number of turns was used. Interchanging the two sides proves the period claim on both covers.

## 3. The remaining differential on the double

A small loop around any point of a finite cover has trivial reduced walk, including around a ramification point or a point over an ordinary puncture. The pullback of $\omega$ has zero residues. By Section 2, integrating (2) of the separation proposition around such a loop shows that the order of $a_i$ there is zero. Thus the section has neither zeros nor poles. Its log modulus is a harmonic function on the compact cover because the character is unitary. It is constant. In flat frames the section is therefore constant, and both differentials are pullbacks of
$$
                               \eta=\omega/A .
$$
Consequently on the original projected zero germ
$$
                               P^*\eta=Q^*\eta.                           \tag{4}
$$
Indeed this holds on the reached graph and continues back, now without reference to either finite cover. Furthermore the integral of $\eta$ around every seam is zero. Move the seam a little into a half away from the finite branch values. A positive power of this loop lifts to a closed loop on the finite cover, with trivial reduced walk. Section 2 gives the assertion. For a compact projected zero germ (4) already holds by Section 1 of [the curved array proof](one-wave-for-curved-images-of-disk-arrays.md). To check the normalization in that case directly, the two pulled-back principal parts agree by the leading end comparison on its compact normalization. The difference of the differentials has only real periods and is holomorphic there, hence zero.

If all the relevant arcs have compact projected germ, Sections 1 and 3 of the curved array proof already give the theorem. They use no center derivative assumption. Otherwise the seam period conclusion above is a property of the **same** differential on $Z$ independent of the arcs, and (4) holds on every relevant arc.

Write $\tau$ for the antiholomorphic reflection exchanging the two halves. Since $\eta$ has real periods and the physical coordinates in the two ordinary charts are conjugate under $\tau$, we have $\tau^*\bar\eta=\eta$ by uniqueness of normalization. The imaginary part of a primitive of $\eta$ is single valued on the twice-punctured surface. Normalize this harmonic function $V$ to be zero at one seam point. Then $V\circ\tau=-V$, so **all** seams have $V=0$.

On each closed half we have a single-valued meromorphic primitive $F$ of $\eta$ with $\Im F=V$, since the seam periods and puncture residue vanish and the half is planar. Choose additive real constants on the halves so that $F(\tau p)=\overline{F(p)}$, using the primitive of the appropriate half. Their real parts need not be identified along the seams. Each has a single simple pole at its own ordinary infinity and the expansion $T+c+O(1/T)$ or $S+c'+O(1/S)$ there.

Each primitive maps its open half conformally onto the sphere less a finite union of closed real intervals. Indeed the boundary image is such a union, by reality on the seams. For a finite value outside that union the argument principle gives exactly one inverse image counted with multiplicity, since every boundary winding is zero and there is one simple pole. No interior point can map to the boundary image. Otherwise an interior neighborhood of that point maps onto a neighborhood of the value. Disjoint interior patches approaching a boundary preimage have open images meeting that neighborhood off the real axis, contradicting the count. This proves the assertion without any assumption that the critical points on the seams are simple.

## 4. Returning to physical walls

On a real arc $Q=\tau P$. By (4) the difference
$$
                          F(Q)-F(P)=h                                    \tag{5}
$$
is constant on its complexification in the two open halves, with $h$ purely imaginary. We can continue this germ until both $F$ coordinates are large along a downward vertical ray with this difference. Indeed in the first $F$ plane delete its real intervals and the second plane's intervals translated by $-h$. The complement of these finitely many bounded horizontal segments is path connected, as one sees by first moving to a nearby horizontal line missing all segments and going beyond their endpoints. Use the two conformal inverses. This path stays entirely in the same two halves and the field identities continue on (5).

For an exterior arc the two lists are empty. The resulting ends satisfy (1), a contradiction. Hence there is no exterior off-wall zero arc. By the last-exit argument this gives $D'\subseteq D$ for closed solids. In detail, if the competitor has material in the reference exterior, join such an interior material point through that exterior to infinity. A last exit gives a relatively open competitor wall patch adjoining the common unbounded fluid inside the reference exterior. There the reference total field has zero trace by Rellich uniqueness and continuity. Its interior nodal set supplies a regular analytic subarc, impossible. Here and in the collar argument we use the planar analytic nodal structure of a nonzero real quadrature, as in Section 3 of the curved array proof.

Consider a first reflected tile across a fixed rim $i$. On every reached arc in this tile both lists have length one. There is **at most one value of $h$** in (5) for all such arcs of that tile. In fact let $u_i,u'_i$ be the limiting first physical coordinates after the single substitution from the two respective infinities. They are fixed for the tile, with no derivative condition. At the two ends reached on (5),
$$
                 S-T=h+c-c'+o(1).
$$
The leading terms on the growing ray are $-e^{A(T+u_i)}$ and $-e^{A(S+u'_i)}$ with relative errors tending to zero, by (5) of the double comparison for the planar wave. Their sum must cancel to leading order. Thus
$$
                        \Im(h+c-c'+u'_i-u_i)=0.
$$
Since $h$ is purely imaginary, it is unique. By (5) and physical conjugacy, on the parameter half of the first projection every such real arc lies on the **same horizontal level** $\Im F=-\Im(h)/2$. This uses the unfolded parameter in the reflected tile, before applying the physical map which can have critical points or overlaps.

For a component where the two closed solids touch, use a collar of the rim on which the physical map is regular and one-to-one. The competitor exterior now includes the reference exterior. In a small neighborhood of contact the two boundaries are tangent graphs by containment, and wherever the competitor wall leaves the rim the strip between the graphs is in the competitor exterior. The field agrees there with the reflected continuation by continuation across the free rim. Thus off-rim pieces of that wall lie on the indicated level, first on regular zero subarcs and then by continuity. A level accumulating at the rim must have height zero. In a local holomorphic coordinate flattening the seam, $F$ is real on the seam and nonconstant. At any seam point a real-preserving local change of coordinate writes $F-F(p)=\pm z^q$ for some $q\ge1$, by taking a root of its nonzero analytic factor. Every other zero-level branch makes a nonzero angle with the seam. The $C^2$ competitor cannot leave the rim tangentially along such branches. This also excludes a sequence of off-rim points approaching contact tangent to the rim. Hence contact is open and closed along the reference component. A whole rim in the competitor forces inclusion of its filled component by connectedness of the competitor exterior.

Finally suppose the rim is entirely free of the competitor. Choose a starting point just inside the first tile near a regular seam point of $F$. There is a path from such a point to infinity in the unfolded half avoiding the possible horizontal level and ending along a growing ray for one sign. Indeed on each closed seam $F$ is a nonconstant real function. Its tangential derivative has both signs, so the inner collar has points with $\Im F$ of either sign by the Cauchy–Riemann equations. Start on the side of zero opposite a nonzero excluded height, or either side for height zero or no excluded level. Follow a vertical ray in that open half-plane. Perturb the compact part to miss the isolated critical points of the physical map, which is regular in the collar and has a nonconstant holomorphic germ in the reciprocal parameter near the terminal infinity. The last part may be taken as a straight ray in the unfolded physical coordinate $T$, since $F=T+c+O(1/T)$ there.

A first contact with the competitor before the endpoint would give a local wall patch with zero trace of the continued field in a regular inverse chart, hence a forbidden reached arc there. Self-overlap of the physical image elsewhere does not affect this local argument. With no such contact the actual physical path and its conjugate have finite lengths to the endpoints, by holomorphy of the first substituted coordinates in $1/T$. The continued field and its first physical derivatives along the physical pair are bounded, by equality with the competitor field in its exterior and up-to-boundary regularity, even if the endpoint itself is on its boundary.

For the last contradiction use the characteristic formula as in the final paragraph of the curved array proof. On the two bounded paths of finite length the integral kernels and their first derivatives are bounded. In the representation by the two anchored traces, the undifferentiated endpoint terms are the two traces. Differentiating separately in the two coordinates bounds the size of each trace derivative by a constant times one plus the two trace moduli and their accumulated absolute integrals along the paths. Parametrize by the sum of their arclengths. Integration and Gronwall's inequality bound both traces up to the endpoint. This contradicts the growing first reflected trace in Section 1 of the double comparison. Its nonzero leading factor $-e^{\pm A(T+u_i)}$ needs no lower bound on the derivative of the substituted coordinate. The sign here uses either the field or its physical conjugate from the same illumination. This excludes a free rim and proves $D'=D$.

**What worked.** Repeating a loop with nonzero period and empty reduced walk makes the shift arbitrarily large while fixing the two finite lists. This lets both paths retrace their reflections. If there is no such loop, the only possible differential comes from the original double. The primitive on either half then has real boundary values and exactly one pole. [Checks](check_period_loops.py) test the path switches, reduction and the two-direct-end exponent comparison.

**Limits.** The proof needs the continuation of the exterior map and the decay used in the separation proposition. General sound-soft walls need not have such a continuation. This argument makes no claim for a general pair of prescribed waves outside these hypotheses.
