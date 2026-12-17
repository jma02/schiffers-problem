# Opposite waves at two reflected ends

Take the exterior $G$ of $m\ge3$ disjoint closed disks of radii $r_i$ and centers $c_i$. Let $f$ be regular and one-to-one on the closed exterior with $f(z)=az+O(1)$ at infinity, $a\ne0$. Let $D$ have exterior $f(G)$, omitting infinity. For a physical coordinate $T=f(z)$ in the first half the first reflected argument at circle $i$ is
$$
             f^\#\left(\bar c_i+\frac{r_i^2}{z-c_i}\right)
                    = u_i+\frac{v_i}{T}+O(T^{-2}),\qquad
              v_i=a r_i^2\overline{f'(c_i)} .
$$
Here $f^\#(w)=\overline{f(\bar w)}$. In the other half the coefficients are conjugated. They are unchanged by rotating the physical map, as far as the $v_i$ are concerned.

**Theorem.** Suppose
$$
                 \{v_1,\ldots,v_m\}\cap\{\bar v_1,\ldots,\bar v_m\}
                         =\varnothing .                                  \tag{1}
$$
Then any two prescribed **distinct** directions, including opposites, determine $D$ against every admissible bounded sound-soft $C^2$ competitor with connected exterior, at any $k>0$, in the following cases.

* $f$ satisfies (1) of [the limit set theorem](poles-on-the-reflection-limit-set.md) with no extra poles off the reflection limit set $\Lambda$. This includes rational maps with all finite poles on $\Lambda$.
* $f$ is rational and satisfies the assumptions of [the deep pole theorem](deep-poles-at-many-projected-points.md), increasing its depth threshold if needed, still depending only on the parameter disks, the fixed projected points and the two bounds for pole number and order.

For example take unit disks about $0,6,12$ and $f(z)=z+i\epsilon/(z-t)$ at $t=3-\sqrt8\in\Lambda$. For $0<\epsilon<(1-t)^2$ the perturbation has exterior Lipschitz constant less than one. All $v_i$ have strictly positive imaginary part. The same applies to a real pole $t$ inside a disk at an arbitrarily deep even reflection of $3$ in the first two disks, with $\epsilon$ sufficiently small and positive. In the latter example take the projected points to be $3$ in the two halves.

The nonparallel cases are the linked theorems. Rotate the opposite directions to $1,-1$ and put $A=ik/2$, $p=k^2/4$. For equality of the two far fields, consider any real common zero arc reached in the original exterior or first reflected tile as in [the shared projection argument](several-poles-over-the-same-point.md). Include both physical conjugates. We use its notation for the double $Z$, the projections $P,Q$ of the disk of the normalized common zero curve, and their lifts. We first give a local comparison that does not require (1).

## 1. Comparing two reflected traces on one branch

At the two ordinary ends write $T,S$ for the respective unfolded large physical coordinates. Assume **both** reduced lists from infinity are nonempty, of lengths $l,l'$. Assume the fixed walks have only the root large over either ordinary puncture, with all other coordinates holomorphic in the reciprocal parameter. Use
$$
         X_1(T)=u+v/T+w/T^2+O(T^{-3}),\qquad
         Y_1(S)=u'+v'/S+w'/S^2+O(S^{-3})
$$
for the two first steps. The actual arguments are $X_l(T),Y_{l'}(S)$.

**Local comparison.** If on fixed determinations the common zero extends on a sector as
$$
                          S=T+C_*+o(1),                                   \tag{2}
$$
then $v=v'$. If $v\ne0$, write $t=T-w/v,\ s=S-w'/v'$ and $L=C_*+w/v-w'/v'$. In the notation of (7) of [the three-coefficient comparison](one-wave-for-curved-images-of-disk-arrays.md) one has
$$
                    2v L=B_2-B_1,\qquad
                   e^{A(C_*+u'-u)}=(-1)^{l+1-l'}.                         \tag{3}
$$
Here the coefficients $B_i$ are computed in $t,s$ and do not depend on $C_*$. In particular with $v$ bounded away from zero and the first germs from a fixed finite set,
$$
                     |C_*|\le C(1+|B_1|+|B_2|).
$$

To justify the comparison across sectors, the nonzero function
$$
         W(T,S)=(U_+-\overline{U_-})(X_l(T),Y_{l'}(S))
$$
uses conjugation before analytic continuation. The incident terms cancel. Identical vanishing would make the same nonzero scattered field both incoming and outgoing, impossible by Rellich uniqueness and the physical wall condition. Each final coordinate is a nonconstant germ, so restricting to the two independent arguments here preserves nonvanishing. We have
$$
             W_{TS}=-p X_l'(T)Y_{l'}'(S)W,\qquad
             \log^+|W|\le C\sqrt R
                 \quad(R/8<|T|,|S|<8R)
$$
on each bounded interval of lifted angles. Indeed the fixed trace estimates of [the direct and reflected proof, Section 1](one-direct-and-one-reflected-end-for-opposite-waves.md) apply separately to each trace with zero incident input. In the last characteristic formula both actual arguments and their fixed access paths followed by the reflected terminal rays stay bounded. The mixed coefficient is $O(R^{-4})$. These fixed estimates need no uniformity over different lists.

We verify the approximation hypothesis of [the half-turn proposition](carrying-a-zero-graph-through-a-half-turn.md). Choose $\alpha=\pm A$ with $\Re(\alpha T)\ge\epsilon |T|$ on a smaller sector and write $S=T+x$ with $x$ in a fixed bounded disk containing $C_*$. Use the segments in (7) of the direct and reflected proof **on both sides**, ending at $T$ and $S$, respectively, with the same backward displacement $\bar\alpha t_0/|\alpha|$, $0\le t_0\le\delta R$. Choose $\delta$ sufficiently small as there. On the first side, with the operators $L$ of (3) there, use the first input $-e^{\alpha(T+X_1(T))}$ for $L_{X_1,X_0}f_1$, $X_0=T$, and pass the traces through the reduced list by (7) there. Use the analogous prescription at $S$. Add the outputs of the final two operators with opposite arguments frozen at $Y_{l'}(S)$ and $X_l(T)$, respectively, and divide by $e^{\alpha T}$. This gives a holomorphic function of $T,x$ on $R/4<|T|<4R$ with expansion
$$
                (-1)^l e^{\alpha u}+(-1)^{l'} e^{\alpha(x+u')}
                           +O(R^{-1}).                                    \tag{4}
$$
Indeed after division by the corresponding exponential along each segment the integral norms are $O(R^{-1})$ at the first inverse and $O(R^{-2})$ at the other finite operations, by exponential decay with backward displacement and the $O(R^{-2})$ derivatives. On the initial smaller growing sector at $R<|T|<2R$ the error relative to the divided full field is $O(e^{-cR})$ in absolute value. The discarded prefixes lose $|\alpha|\delta R$ in real rate up to $O(1+\sqrt R)$, exactly as in Section 2 of the direct and reflected proof. Retraced transfers cancel in the homogeneous part, and compact data, including the anchor term of the final formula, have the same smaller bound.

The constant $C_*$ must cancel the two leading terms in (4), which gives the exponential equality in (3) for either starting sign. This is a simple root in $x$. Rouché's theorem gives an annular approximating graph $x=C_*+O(1/R)$ exponentially close to the true branch on the initial sector. Thus the half-turn proposition with $W$ supplies common zeros exponentially close to this **same approximant** on an opposite growing ray, on a sequence of radii comparable to $R$. The expansions of the segment integrals in inverse powers extend over the entire annulus. This follows by Taylor expansion at fixed backward displacements and integration against the decaying exponential as in the three-coefficient comparison. The earlier part of a segment is exponentially suppressed, and the Taylor remainders on the last part are bounded by inverse powers times polynomials in the displacements. Hence the two signed expansions for $S-T$ agree coefficient by coefficient through any fixed order.

For precision, with the original coordinates the log corrections of the two contributions through order two have the forms
$$
       2\alpha v/T+(\alpha P_1+2v)/T^2,\qquad
       2\alpha v'/S+(\alpha P_2+2v')/S^2
$$
up to $O(|T|^{-3})$, with $P_i$ independent of sign. The first inverse gives $2v$ and $2v'$ in the sign-independent terms. This uses only the expansion to second order as in (12)–(13) of the direct and reflected proof, including when a first coefficient vanishes. The bounded transfers have just an $\alpha$ multiple at this order. Solving the log equation, the order two coefficient of $S-T-C_*$ is
$$
                 P_1-P_2+2v'C_*+2(v-v')/\alpha .
$$
Thus $v=v'$. If this common number is nonzero, use (7) in the three-coefficient comparison in the translated variables. The sign-dependent part of the order three coefficient of $s-t-L$ is then $2(B_1-B_2+2vL)/\alpha$, proving (3). In particular for lists of length at most $M$ whose finite coordinates in the end charts are bounded by $U\ge1$ on fixed reciprocal disks,
$$
                    |B_1|+|B_2|\le C(1+M)(1+U)^2.                        \tag{5}
$$
The first coefficients contribute fixed constants, and each bounded operation contributes a product of a first derivative in the reciprocal parameter and a bounded difference of neighboring constants, by Cauchy's estimate and the cited calculation.

## 2. Measuring the ordinary ends first

Use one Dirichlet mean on the parameter disk at a fixed origin as in Section 3 of [the derivative-free proof](two-nonparallel-waves-without-a-derivative-test.md). Take $R=e^H$ and the following cuts.

* For every ordinary end on both projections use $|\Im(AT)|+10|\Re(AT)|=R$ in the respective physical chart.
* In the deep pole case only, cut off all auxiliary log heights at $H^{5/4}$. Use all the fixed punctures of that theorem, including unused ones.
* Take an artificial parameter circle sufficiently near radius one to have mass $o(1)$, as in the derivative-free proof.

The ordinary heights are at most $H+O(1)$. The means of every puncture height and of both hyperbolic distances are at most $C H+O(1)$ by the compact Poisson comparison, using just an ordinary puncture as reference on each side. In particular auxiliary cuts have mass $o(1)$. As in the deep pole theorem the leading geometric constant in the distance estimate is independent of the map, frequency, directions and arc, since log charts differ by bounded functions. The cylindrical distances are at most $H^5$ outside mass $o(1)$ by the moment estimate with upper height $O(H^{5/4})$. At heights above $H^{3/4}$ discard lists up to any fixed depth at cost $o(1)$ by the short-list proof using the $O(H)$ distance mean. In particular discard empty lists there.

For $0<\epsilon<1/100$ the part of the ordinary cut where $|\Re(AT)|<\epsilon R$ has mass at most $C\epsilon^2+o(1)$ with absolute leading constant, by the tip estimate of [the branching proof, Section 4](one-wave-three-or-more-disks.md). Indeed use the real parts of
$$
           \left(\frac{2R}{R+R^{-1}\pm i Z_i}\right)^2
$$
where $Z_i$ equals $AT$ on the ordinary ends and is cut off smoothly elsewhere. They are nonnegative on the cut domain and at least $c\epsilon^{-2}$ for the appropriate sign on the indicated part. Their mean is bounded by $4+o(1)$ since the compact Laplacian cost is $O(H/R)$. Thus at the remaining ordinary cuts a signed wave has real rate at least $\epsilon R$.

In the limit set case discard the exceptional accesses of Section 2 of the limit set proof. The mass loss is $o(1)$ and every relevant compact and terminal coordinate bound, length and crossing count costs $\exp(o(H))$. In the deep pole case discard distances above $KH$ at cost $C/K+o(1)$ for a large fixed $K$. We show that a partner in an auxiliary chart costs at most
$$
                       C_r K N q^{d_0}+o(1),                    \tag{6}
$$
where $q<1$ and $C_r$ depend only on the fixed data in the deep pole theorem. Here no leading dependence on $\epsilon$ is needed.

In fact the coarse bound (4) in that proof on the auxiliary height $j$ becomes $H\le C_r j+O_{f,k,\epsilon}(1+\log H)$. The only use of nonparallelism there was to give a signed exponent at least a fixed positive fraction of the ordinary size. This is supplied by the cut. Fixed factors in that fraction enter only additive constants after taking logs. If the auxiliary walk avoids all poles the same comparison gives $H=O_{f,k,\epsilon}(1+\log H)$, impossible. Hence only bad lifts of Section 2 there are possible. They are within its distance cutoffs by construction. Their total height mean is at most $C K H N q^{d_0}+o(H)$ by (2) there, which gives (6). A compact partner is likewise impossible in either case by ordinary dominance.

For an ordinary partner the rate comparison (4)–(5) in [the double comparison](comparing-the-two-projections-on-the-double.md) applies with the estimates for the retained accesses. The partner is on a nonempty list and has the same signed rate up to $O(1)$. Both sizes are comparable to $R$ for fixed $\epsilon$. At each such point the comparison gives
$$
                    S=T+C_*+O(\exp(o(H))/R).                            \tag{7}
$$
Here $C_*$ is a logarithm of the leading coefficient ratio divided by the signed coefficient, with the appropriate period. Its real rate is bounded but initially its modulus could be comparable to $R$. Use the growing cone starting at this point as in Section 3 of the derivative-free proof. Moving $T$ forward in a small cone about the direction of maximal growth makes both $T$ and $T+C_*$ grow with fixed positive margin relative to $R$ plus the distance moved. The normalized error is bounded by $\exp(o(H))$ divided by this new size. Only bounded extra turns are needed. The simple leading equation gives an actual zero graph by Rouché, and all the identities persist on it by continuation. It satisfies (2) on a sector at infinity, with the same constant, for these now fixed histories.

Apply Section 1. By (1) the two ordinary punctures must be the same, and $v=v'\ne0$. By (3) and (5), $|C_*|\le\exp(o(H))$. With $s=1/T,\ t=1/S$ this gives
$$
                            t-s=O(e^{-2H+o(H)}).
$$

## 3. The compact equation

Use the last construction of the derivative-free proof. With denominator order $L$ at the two ordinary punctures and only two diagonal pairs, impose the weight cutoff $\lfloor 12L/5\rfloor$ on the numerator in $s,t-s$ with respective weights one and two. This costs less than the dimension for large $L$. The resulting nonzero meromorphic function pulled back to the parameter disk has log modulus at most
$$
               (2L-\lfloor 12L/5\rfloor)H+o(H)
$$
on the retained part, and at most $2LH+O(1)$ elsewhere. Choose $\epsilon$ small, next $K$ large and finally $d_0$ large in the deep pole case, so that the omitted mass is below $1/20$ for large $H$. The choices do not depend on $k$ or $f$. The log mean tends to minus infinity, forcing the compact curve.

Both projections therefore pull back the same ordinary second-kind differential by Section 1 of the shared projection argument. In the deep pole case the clean paths required there are supplied by the depth threshold as before. With only limit set singularities the same argument works because any fixed compact path and fixed ordinary end lists use just finitely many tiles. For this application one may use directly the last two sections of [the equal primitive proof](a-single-wave-with-polynomial-growth-on-reflected-tiles.md), once equality of the differentials holds. This gives $D'=D$.

**What worked.** Opposite waves allow an annular approximation to be compared on both growing rays of the same zero graph. Delaying the auxiliary cuts makes the angular estimate available on almost all of the averaging boundary. The [checks](check_opposite_reflected_ends.py) verify the log comparisons, the rotation invariant, the examples and the cutoff margins.

**Limits.** The local comparison remains valid when (1) fails. The count used in this proof needs the restriction on the starting halves. No separation within a single half is assumed.
