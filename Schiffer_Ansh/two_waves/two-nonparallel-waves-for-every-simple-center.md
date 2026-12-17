# Two nonparallel waves for every rational exterior with at most a simple pole at zero

**Theorem.** Let $D$ be a planar sound-soft Jordan obstacle whose exterior map $f$ is rational, regular and one-to-one on the closed unit exterior in the sphere, with a simple pole at infinity and at most a simple pole at zero. There is no restriction on the other poles. Fix any $k>0$ and any $d_1,d_2\in S^1$ with $d_1\ne\pm d_2$. If a bounded $C^2$ sound-soft competitor $D'$ with connected exterior satisfies
$$
         u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
                  \qquad(\hat x\in S^1,\ i=1,2),
$$
then $D'=D$.

When $f(0)$ is finite use the [return to infinity](returning-to-infinity-for-rational-exteriors.md). Write $a$ for the leading coefficient at infinity and $b_1$ for the residue at zero when the latter is a pole. The [smaller](simple-pole-at-zero.md) and [larger](large-residue-at-zero.md) residue arguments give the assertion if $|a|\ne|b_1|$. We treat the missing angles in the [equal modulus proof](equal-residue-at-zero.md). In particular, the directions are chosen without using the first pattern.

## 1. Which fields can be used?

Let $|a|=|b_1|$, write $c=a/\bar b_1$, $\lambda=k^2/4$, and put
$$
       s_{\rm d}=\frac{ik}{2\sqrt c},\qquad
       \omega_i=\sqrt c\,\bar d_i,\qquad
       \Omega=\{\omega_1,-\omega_1,\omega_2,-\omega_2\}.
$$
We use complex unit directions and one common square root. Each member $q$ of $\Omega$ specifies a field, using physical conjugation to change sign. Its two spectral points in units of $s_{\rm d}$ are the set
$$
                               G(q)=\{q,\bar q\}.
$$
The horizontal pole is at $q$ in these units, the vertical one at $\bar q$. This is the notation of the equal modulus proof, with $\alpha=s_{\rm d}q$ and $\gamma=s_{\rm d}\bar q$. That proof already treats all cases except the following two.

* One incident line has real $\omega_i$. The distinct sets include $\{1\},\{-1\}$ and at least one two-element set.
* The two nonreal lines are reflected into each other. The sets are $G(q)$ and $-G(q)$, with $q$ neither real nor purely imaginary. **Both elements of each set occur as horizontal poles** among the fields.

Suppose there is a distinct match. We recall exactly which features of the reduction we use. Section 1 of the equal modulus proof, through the limiting modulus comparison, needs only two nonparallel waves. It gives fixed lifts near the two zero parameters. In the physical coordinates
$$
 X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)}
$$
the original diagonal there is $X=P(Y)=cY+\Delta(Y)$, with $\Delta$ holomorphic at infinity and nonconstant. Indeed without an additional pole the derivative vanishes on the rim, and with one the pole sets prevent $A=cB+\text{constant}$ for the two coordinate maps. Use $T^2=-\lambda XY$, $s=T/X$, $S=s/s_{\rm d}$. At the two successive half-turns, the initial limiting ratios $S_0$ have modulus one and are negatives of one another. Work at either of them.

Call a set retained when it omits $S_0$. For a field in a retained set the angular formula (5) of [the larger residue proof](large-residue-at-zero.md) holds for $S$ sufficiently close to $S_0$. This uses a small outward deformation in each inversion at its own singularity away from the saddle, as in the equal modulus proof. At a limiting value $S_*$ of such ratios the projections of the poles are
$$
                   p(v/S_*),\qquad
       p(w)=1-\tfrac12(w+1/w),\qquad v\in G(q).                           \tag{1}
$$
If $q=\bar q$, the two pole residues in the angular differential add to $2$. In that case there may also be a logarithmic remainder. When the set has two elements only the vertical singularity may carry such a remainder.

We justify the choice of the circles in Section 2 of the larger residue proof even if the only retained fields have singleton sets. What is needed there is a disk in the log ratio on which the angular amplitude has upper bound $\exp(C(1+\ell))$ and a point on a smaller disk with modulus at least $\exp(-C'(1+\ell))$, with compact access length $\ell=O(\log K)$ at initial size $K$. For two distinct spectral points use the isolated horizontal pole as there. For a singleton, continue the amplitude to a small punctured neighborhood of its sole spectral point on the log plane. On this fixed access it is a fixed amplitude plus a holomorphic change on the whole log plane, by the [small trace estimate](equal-pole-small-traces.md). Fix the terminal angle windows and anchors as in the cited construction. All prior turns are included in the changes. On compact continuation disks off the singularity we have the stated upper bound.

If the fixed amplitude has nonzero change around the point, take a regular point with two distinct values. Their difference is independent of all the holomorphic changes, so at least one has modulus bounded below by a positive constant. If the change vanishes, the logarithmically bounded remainder after the pole is removable by Laurent expansion. Multiply by the local defining factor to obtain a fixed nonzero value at the point. The upper bound for this product on the disk follows from the maximum principle. In either case propagate a bound on the initial smaller disk along the fixed chain or chains by three-circles. An initial supremum smaller than $\exp(-C'(1+\ell))$ would contradict the fixed lower bound at the end for sufficiently large $C'$. This proves the required point bound. The point can be taken in an arbitrarily small fixed central disk. Applying Jensen and Harnack about it with uniform margins gives the same zero count and control of the nonvanishing factor on the target disk as in [Section 2 of the fixed lift proof](fixed-lifts-with-shared-poles.md).

Thus one retained field suffices for the circle construction at each index. There is always such a field. We obtain the two fixed determinations, each with a sequence of actual common zeros with $T\to+\infty$ and $S\to S_*$ in an arbitrarily small preassigned neighborhood of its own $S_0$. We use the same center for the two log ratio circles before the sign change as there.

## 2. The limiting ratio is the original one

We use the simple pole contradiction in Section 3 of the larger residue proof. In particular, if a pole of one field has projection strictly between $0$ and $2$, is the only spectral point of that field over the projection and the segment to it meets no other singularity of that field or of a second field, the two angular estimates are impossible. The same proof applies to a complex projection with the straight segment missing $2$. A nonzero pole with a logarithmic remainder works as well.

First suppose that at least two distinct sets are retained. Then
$$
                                 S_*=S_0.                               \tag{2}
$$
Indeed two different spectral points can have equal projections only if their product is $S_*^2$. A projection can be $0$ or $2$ only at $S_*=\pm v$. Shrink the initial neighborhoods so that any such occurrence forces (2), using the finite number of candidates. Otherwise all the distinct retained points project separately. At $S_0$ the projections are in $(0,2]$, at most one point giving $2$. Thus the least modulus at $S_*$ is less than two, and a segment to a point realizing it avoids every other projected point. Another retained set supplies the regular comparison, a contradiction.

The only case with just one retained set is a reflected pair and $S_0$ in the other set. Suppose $S_*\ne S_0$. Both elements $S_0,\overline{S_0}$ of the omitted set are available as horizontal poles. We may use **one of these fields on the fixed sequence**. If $|S_*|>1$, take the horizontal pole at $S_0$. It is strictly inside the horizontal inversion circle in the limit, since $|S_0/S_*|<1$. Its vertical pole stays separated in angle from the saddle and permits the usual outward deformation. If $|S_*|<1$, take the field with horizontal pole at $\overline{S_0}$. Its vertical pole is now strictly inside its own circle, since the vertical ratio has modulus $|S_*|$. The horizontal one is separated in angle. If $|S_*|=1$, both singularities are separated from the saddle because $S_*\ne S_0$ and the neighborhood excludes $\overline{S_0}$. In each case the two inversion integrals give the angular estimate with a fixed positive margin along this sequence. The projection of $S_0$ is nonzero and arbitrarily close to zero, while all other projections are bounded away from zero. It supplies the single pole contradiction against the retained field. This proves (2) in all cases.

Suppose next $S_0\ne\pm1$. If a set was omitted it has two elements. Exactly one singularity of a field from it occurs at the saddle. A retained amplitude is nonzero as a germ by its nonzero pole on continuation, including the singleton case. The scaled Hermite estimate applied to it gives, after passage to a subsequence,
$$
                       \sqrt{2T}\log(S/S_0)\longrightarrow b\in\mathbb R .
$$
By (4) of [the equal modulus proof](equal-residue-at-zero.md) the omitted field, divided by $e^{2T}$, has nonzero limit. Up to a nonzero factor that limit is $\int_0^\infty e^{\pm b x-x^2/2}\,dx$. The separated inversion and the logarithmic remainder are $o(1)$ in that normalization. This rules out an omitted set.

If all sets are retained and at least three are present, a closest projection in $(0,2)$ can occur in at most two sets by (1). No two distinct elements in a single set have the same projection because their product is one. Thus we have the single pole contradiction using a set missing that projection.

It remains to consider the reflected pair when both sets are retained. A closest projection is in $(0,2)$. If it occurs in only one set, argue as above. Otherwise let $v_1,v_2$ be its two spectral points in the different sets. Choose as the two fields those with **horizontal** poles at $v_1,v_2$. Their vertical points have strictly larger projections, since $S_0^2\ne1$. Both amplitudes therefore have only simple meromorphic poles at the first projection. In the variable $y=\log(S/S_0)$ their locations are $p(v_i e^{-y}/S_0)$. As $(v_1/S_0)(v_2/S_0)=1$ the derivatives at zero are opposite and nonzero. Choose the segment length just beyond this projection and short of the other two and $2$. The [comparison for poles with the same projection](two-poles-with-the-same-angular-projection.md) contradicts the two angular estimates. This proves
$$
                          S_*=S_0\in\{1,-1\}
$$
on both sequences.

## 3. The displacement on the diagonal

We detail the choice of fields for the coincident projections in Section 3 of the equal modulus proof. All nonreal signed values are retained. Their two points project to $p_0=1-\Re(q/S_0)\in(0,2)$. A second field with projection larger than $p_0$ supplies the regular segment in (8) of the larger residue proof.

* For the reflected pair take the two signed values in the set with $p_0<1$. The other set has projection $2-p_0>1$. The two chosen values have distinct squares, since the lines are nonparallel.
* If one line is real, take **both signs** of the nonreal line. Use the real singleton at $-S_0$ for both comparisons. Its projection is $2$, so even when the two nonreal signs have equal projection, each comparison ends strictly before that singleton.

Consequently the fixed-contour difference (10)–(12) of the larger residue proof applies to both chosen fields. The comparison on matching determinations uses the outward deformations at the separated pole angles as in the equal modulus proof. In particular the common formal displacement $X-P(Y)$ has constant term $C$ and satisfies, for $D_0=\alpha-\gamma\ne0$ and $\Delta(Y)=\delta_0+d_mY^{-m}+O(Y^{-m-1})$ with $d_m\ne0$,
$$
 X-P(Y)=C-\frac{\gamma C}{cD_0}\Delta'(Y)
         +\left(\frac{\gamma^2 C^2}{2c^2D_0^2}
                     +\frac{\alpha\gamma C}{c^2D_0^3}\right)\Delta''(Y)
                       +o(|Y|^{-m-2}).
$$
This is (14) there. Its derivation uses only the separated comparison segment for each chosen field and its distinct inverse points, available above. For the reflected pair, comparing the first corrections gives $C=0$ since $\gamma/D_0=1/(q^2-1)$ differs. For the two signs, only the last term in parentheses changes sign, again giving $C=0$.

The final argument of Section 3 of the equal modulus proof now applies. The simple zero in displacement makes the formal root agree with the diagonal to every order. The same nonreal signed field is regular at the saddle on both sequences, whether or not it was chosen to compute $C$ on both. Subtracting the matching determination gives small traces and zero formal expansion on the exact diagonal at both consecutive half-turns. The longer arcs and half-plane argument then give exact vanishing there. The simple central Hermite root forces the continued graph to coincide locally with the diagonal, so $t=u$ on the normalized component. This contradicts the reached physical arc off the rim.

**What worked.** In the reflected case either inverse point can be made the horizontal pole. This permits both the inside-circle choice near a dropped field and the use of two meromorphic singularities at a shared projection. For a real incident line the opposite singleton provides a regular comparison all the way to any projection short of two. [Checks](check_all_simple_center_lines.py) enumerate the angular alternatives on finite grids.

**Scope.** This proof uses nonparallelism. It does not settle all opposite incidences, a higher order pole at zero or arbitrary true obstacles.
