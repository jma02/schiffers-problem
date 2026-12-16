# Opposite directions with a large residue at zero

**Theorem.** Suppose the planar sound-soft Jordan solid $D$ has a regular one-to-one rational exterior map $f$ on the closed unit exterior in the sphere, with leading coefficient $a$ at infinity and a simple pole at zero of residue $b_1$, where $0<|a|<|b_1|$. Put $c=a/\bar b_1$. Fix $k>0$ and a direction $d\in S^1$ satisfying
$$
                        \sqrt c\,\bar d\notin\mathbb R .                    \tag{1}
$$
The two prescribed directions $d,-d$ determine $D$ against every bounded sound-soft solid with $C^2$ boundary and connected exterior. Condition (1) loses exactly one unoriented line for the given map. In particular the direction perpendicular to that line is allowed. The other finite poles may have arbitrary multiplicities.

This complements the [two nonparallel directions theorem](large-residue-at-zero.md) under the same assumptions on the map. For smaller residue the [opposite-direction proof](opposites-at-zero.md) permits all directions. We give the additional steps required for the present case.

## 1. The fixed pair for the reversed size inequality

Use the coordinates and constants of the [one-wave fixed pair proof](fixed-lifts-with-shared-poles.md),
$$
 X=A(t),\quad Y=B(u),\quad \lambda=k^2/4,\quad
       \alpha=ik\bar d/2,\quad \beta=ikd/2,\quad \sigma=c\alpha,\quad
                       \gamma=\beta/c .
$$
The signed fields use the two opposite incident waves and their physical conjugates, after normalization at the origin of these translated coordinates. At $t=u=0$ the original diagonal is $X=P(Y)=cY+\Delta(Y)$ as in (2) of the nonparallel theorem. Here $0<|c|<1$, and (1) is equivalent to
$$
                           c\bar d^2\notin(0,\infty).                      \tag{2}
$$

Assume a matching distinct competitor, and use its off-rim arc and normalized curve. The proof of the fixed pair proposition through the alternatives $u=0,\bar p_j$ applies with the following changes.

* Section 1 there and the compact change estimates hold for any nonzero $c$. In the omitted-angle test of Section 2 put $T^2=-\lambda xy$, $s=T/x$, $h=\alpha/s$, $j=-\sigma s/\lambda$ in the translated coordinates used there. The fixed ratio $|y/x|$ is taken sufficiently large depending on $c$. Since $|j|=|c|/|h|$ we now have
$$
     \min_{\pm}|1\pm(h+1/h)/2|>
               \max_{\pm}|1\pm(j+1/j)/2|>2 .
$$
Both vertical distances may be taken greater than two. The two angle restrictions (7) there put the argument of $j$ near $\pi/2$ modulo $\pi$. Thus the two nearer projected points $1\pm(j+1/j)/2$ are nonreal and distinct, and the segment to either misses the other and two.
* Choose the sign with nonpositive limiting real vertical exponent before the $1/j$ term, as in that proof. The same strict gap holds for its angular formula. In fixing the side circle, the saddle on the log plane need no longer be in the half-plane containing the horizontal pole and excluding the vertical singularity. Instead use the bounded simply connected neighborhood of a path to the horizontal pole from [Section 2 of the larger-residue proof](large-residue-at-zero.md). It avoids the distinct vertical singularities and all other copies of the horizontal pole. The same nonzero residue and compact bounds give the quantitative circle exclusion. The proper projection and choice of a test ray for the second sign are unchanged.
* For the final contradiction of Section 2 of the fixed pair proof take the **vertical** projected point as the first singularity. Its pole term is nonzero by (4) of the larger-residue proof. The possible logarithmic remainder contributes at most $O((1+\log|T|)/|T|)$ relative to the residue on the short slit, by Section 3 there. The other integral extends across the entire narrow comparison wedge. This gives the same contradiction to the exponential root estimate as before. No ordering between the two vertical distances is needed.

Sections 3–4 of the fixed pair proof thus still give the alternatives in (1) there, since they need the omitted angle and the two unequal-size estimates, with no other use of $|c|>1$ before the final limiting-ratio argument. An additional pole $u=\bar p_j$ is excluded by Sections 2–3 of the [nonzero-pole theorem](rational-exteriors-with-multiple-poles.md) using opposite waves. The remaining pair $t=u=0$ has comparable $|X|,|Y|$ at the all-scale centers, and slope one. In the unequal-size comparison choose a bounded log angle shift of the larger coordinate to make its signed real exponent grow, exactly as in the fixed pair proof.

## 2. Forcing the original ratio

Return to untranslated $X,Y$ in the phase,
$$
          T^2=-\lambda XY,\qquad s=T/X,\qquad
          h=\alpha/s,\quad j=-\sigma s/\lambda,\qquad hj=c\bar d^2 .
$$
At a subsequential limiting ratio the two moduli are at most one. If one exceeded one, the other would be strictly less than one and a simultaneous phase rotation would expose the single dominant residue, by Section 1 of the larger-residue proof. Write $p(q)=1-(q+1/q)/2$.

Here we have fewer signed poles than for nonparallel incidence. Use instead the nonzero solution
$$
                         W=U_+-\overline{U_-} ,
$$
continued from the physical plane. It vanishes on the proposed curve. Its nonvanishing as a solution follows from the incompatibility of a nonzero scattered wave being both incoming and outgoing. Its two traces are small. Indeed the verification in Section 3 of [the displacement proof](opposites-at-zero.md) applies for every $c\ne0$. The initial horizontal trace has its plane canceled on the lifted exterior, and the inverse change in the Laplace equation uses only the simple pole track $P(Y)$ and the small horizontal edge. No size ordering is used for these estimates.

Take both phase indices $l=n,n+1$ as in Section 2 of the larger-residue proof, keeping the same accesses. With
$$
            H=(\log X+\log Y+\log\lambda+i\pi)/2,\qquad
            x=(\log Y-\log X+\log\lambda+i\pi)/2
$$
they use $T=(-1)^l e^H$, $s=(-1)^l e^x$. For at least one index the angular amplitude of $W$ is not identically zero. Indeed for the original-anchor representation it is the entire function (9) of the displacement proof and two consecutive identically zero amplitudes would give $W=0$. For the translated representation (4) of the larger-residue proof, with the translation exponential included there, this is the same germ. To verify this without any choice of transform constants, fix $s$ near its starting value and let $T\to+\infty$ on the given determination. The leading limit of $\sqrt{4\pi T}e^{-2T} W$ is the value of each amplitude by Gaussian scaling of its angular integral, since both traces are small. The argument holds on an open set of $s$, and gives equality there.

Suppose the initial limiting ratio is different from the original one, so $h\ne j$. We show that for either index we can choose one signed field with a regular saddle and an isolated accessible projected pole. Since $|hj|<1$, the points $p(h),p(j)$ are distinct for that field.

1. If both moduli are less than one, all signs are allowed. Select a projected point of least modulus among $p(\pm h),p(\pm j)$. It cannot lie on $[0,2]$ by the reciprocal-root equation, or be real greater than two since the opposite sign supplies the closer negative value. The other point of the same field misses the segment.
2. If one modulus is one and its argument is nonreal, its projection is strictly between zero and two. The other argument is interior, with projection off $[0,2]$. Either sign has a regular saddle.
3. If one argument is $\pm1$, use the sign making it $-1$. The other argument is $-c\bar d^2$ and has modulus less than one. By (2) it is nonreal or positive real. Its projection is therefore nonreal or negative, and the segment misses two. The saddle is regular for this chosen sign.

The strict separations for this one amplitude persist on small neighborhoods, including when another sign projects to the same point. Use the side-circle construction of the larger-residue proof for that amplitude at each index. It gives sequences on the positive $T$ rays with fixed determinations and limiting ratios in the two neighborhoods. In particular this works for the index where the amplitude of $W$ is nonzero. At that index the selected signed amplitude and the amplitude of $W$ both satisfy the exponentially small integral estimate (5) there. The latter is entire in the log variable, so after combining the two inverse angular branches its initial germ continues on the segment past the chosen pole, avoiding the other branch value two. The comparison in Section 3 there, including the log remainder estimate for a vertical pole and the lifted negative ray convention, gives a contradiction. This proves that the initial ratios tend to the original one.

## 3. Retaining both half-turns

At that ratio $h=j=\pm\sqrt c\,\bar d$ with both moduli less than one. By (1) their projections for the two signs are **nonreal with opposite imaginary parts**. Take the pair of side circles sufficiently near these ratios and with common center in the $x$ coordinate. Both signed fields now have regular saddles. Even if the amplitude of $W$ were identically zero on one index, the following argument works on both.

On a fixed positive sequence, if the actual limiting ratio is slightly different from the original one, the two projected points of either sign are distinct. The pair for one sign lies in one open half-plane above or below the real axis and the pair for the other lies in the opposite half-plane. Select the point of smaller modulus within the first pair (either if equal). The segment to this point avoids the other and two, and the other sign is regular across it. This contradicts the simple pole comparison again. Thus the actual limiting ratios on the two fixed sequences are both the original one. Their $x$ limits are the same since the circles are small and $e^{2x}=-\lambda/c$ at either limit.

Sections 4–5 of the [larger-residue proof](large-residue-at-zero.md) now apply. We specify where the choice of incident directions enters. At the coincident projection in Section 4 those arguments use only a single line with $h$ nonreal, and both signs on that line. The other sign supplies a regular comparison integral for the two inverse branches of the chosen one. The displacement equations (13)–(14) have the same constant and opposite last correction, so the constant is zero. The finite integration lemma and exponential decay on consecutive half-turns in Section 5 use a single signed field and simple physical pole charts. They yield exact agreement of the graph with $X=P(Y)$, forcing $t=u$ and contradicting the off-rim physical arc. This proves the theorem.

**What worked.** The amplitude of the field with canceled incident terms need only be nonzero on one of the two half-turns. Once that forces the center ratio, the original two signed fields control both half-turns. This avoids requiring four distinct signed poles in the comparison.

**Where this stops.** On the remaining line the two projected values at the original ratio are real, one negative and one beyond the branch point two. The segment comparison for both signs is then unavailable. A pole at zero of higher order also lies outside this proof.

[Checks](check_opposite_residue.py) test the choice of segments, the reversed order of pole distances, the negative-ray case and the two neighboring half-turns.
