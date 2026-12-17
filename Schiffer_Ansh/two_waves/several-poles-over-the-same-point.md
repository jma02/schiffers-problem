# Several poles over the same point

Let $G$ be the exterior of $m\ge2$ disjoint closed disks, with infinity included. Let $f$ be rational, regular and one-to-one on the closed exterior with $f(z)=az+O(1)$ at infinity, $a\ne0$. Let $D$ have exterior $f(G)$ with infinity omitted. Use both physical maps $f$ and $f^\#(w)=\overline{f(\bar w)}$ and the two halves of the compact double $Z$ of the parameter exterior. Require the finite poles to lie in open reflected tiles, projecting away from the two ordinary infinities $p_z,p_w$. Their projections can **coincide**. Call the distinct projections auxiliary points.

For each auxiliary point start with its parameter in the half containing it. Form a tree of reduced words by applying the substitutions, in alternation,
$$
                 z\mapsto\bar c_i+\frac{r_i^2}{z-c_i},\qquad
                 w\mapsto c_i+\frac{r_i^2}{w-\bar c_i},
$$
for the disk centers $c_i$ and radii $r_i$. Append a letter to move along its edge, erasing an immediately repeated letter in pairs. The root is the empty word. Mark a vertex when its parameter is a pole of the corresponding physical map. The marked set is finite and does not contain the root. These are the trees of [the rational image proof, Section 2](rational-images-of-several-disks.md), allowing several marks.

**Theorem.** Assume the following.

1. There are at most two distinct auxiliary points and every finite pole is simple.
2. In each tree no two marked vertices are adjacent.
3. In each tree there is an infinite reduced path from the root visiting no marked vertex.

Then for every $k>0$, every pair of nonparallel prescribed directions $d_1,d_2$ and every bounded sound-soft competitor $D'$ with $C^2$ boundary and connected exterior,
$$
          u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
                    \qquad (\hat x\in S^1,\ j=1,2)
              \quad\Longrightarrow\quad D=D'.
$$
Condition 3 only requires checking paths as far as the greatest marked depth. The theorem for one finite pole in [the mixed-pair proof](one-finite-pole-at-all-frequencies.md) follows in particular without using the turn calculation. Section 1 below also gives a statement for **one** wave and arbitrarily many auxiliary points, conditional on compactness of the projected curves.

**Example.** Take unit disks centered at $0,6$ and start at parameter $3$ in the first half. Put
$$
 t_0=3,\quad t_j=6+\frac{1}{1/t_{j-1}-6},\qquad
 f(z)=z+\sum_{j=1}^N\frac{a_j}{z-t_j}.
$$
Here $N$ is arbitrary. The two inversions at each stage have labels $1,2$ in that order. Hence $t_j$ lies in the open tile at depth $2j$ with projected point $3$ in the first half. The tiles are distinct. The conjugate poles project to $3$ in the second half. All marks have even depth and the path starting with label $2$ and alternating avoids them. If $a_j\ne0$ and $\sum |a_j|/\operatorname{dist}(t_j,\overline G)^2<1$, subtraction of values proves the exterior assumptions. The same example allows more disks disjoint from these disks and avoiding $3$ in their closures.

## 1. Avoiding all marked vertices on a compact curve

For this section require only condition 3, allowing arbitrary finite orders and adjacent marks. Fix just **one** incident plane wave. Rotate its direction to 1 and put $A=ik/2$. Suppose a common zero arc of the continued field and its physical conjugate, reached in the original exterior or a first reflected tile, has projected germ on a compact analytic curve in $Z\times Z$. Work on the compact normalization of the irreducible curve through the germ with finite projections $P,Q$. As in [the double comparison](comparing-the-two-projections-on-the-double.md), use the differential $\omega$ on $Z$ with purely imaginary periods and principal parts $d(AT)$ in the two physical charts at infinity and no other poles. We claim
$$
                               P^*\omega=Q^*\omega .                      \tag{1}
$$
The projections on the real arc are interchanged by the antiholomorphic reflection. In this assertion we consider regular off-wall arcs away from punctures and critical points. Continuation of the fields to the product of disk covers after deleting the ordinary and auxiliary points is unchanged. It only uses compact paths away from the deleted points and the finite-length recursion of [the reflection proof, Section 1](every-finite-disk-array.md).

Take a point $q$ over an ordinary infinity for $P$. Both signed identities continue along paths avoiding all puncture fibers. A regular second value is impossible. Indeed make the first list nonempty by appending a high power of a loop crossing out and back through different seams before a short terminal approach. A positive power lifts to a closed loop by finiteness of $P$, with branch values and images of forbidden points avoided. On a suitable ray the first reflected contribution grows as a nonzero constant times $e^{\pm AT}$, by (3) of [the derivative-free proof](two-nonparallel-waves-without-a-derivative-test.md), while the other contribution stays bounded. Only fixed paths and a sign with strictly positive real growth are needed. This includes a regular second value on a seam by its compact charts.

Suppose instead $Q(q)$ is auxiliary. We describe a change of paths in more detail, since avoiding all poles on the **unreduced walk** is important. Stop close to $q$ in the two end charts with a nonempty $P$ list. Take a reduced word starting with a clean path from condition 3, longer than every marked depth. Extend it to an even cyclically reduced word $w$. For two labels take an alternating word of even length, and for three or more labels one can append letters avoiding repetition and finishing with a label different from the first. Every power $w^j$ stays on an unmarked path when read from the root.

Choose a loop in the second projection based at the stopping point with seam labels in **reverse** order to $w$, crossing exactly those seams and making no other crossings. This is possible by joining in the successive connected halves, avoiding a finite set of branch and forbidden values. A fixed positive power lifts to a closed loop by finiteness of $Q$. Append high powers of that closed loop before the short terminal approach to $q$. In the first projection one obtains either an empty reduction of the added loop, leaving the list nonempty, or an even nonempty reduced word whose powers have unbounded reduced lengths by cyclic reduction. Thus the final $P$ list is nonempty for all sufficiently high powers.

In the second projection let $L$ be the number of seam crossings on the **old** access, including its fixed initial path from the field anchor. Read the new crossings backwards from the terminal end. The first part is a high power of $w$. The remaining $L$ steps decrease depth by at most $L$ altogether. Taking the power so large that its length exceeds $L$ plus every marked depth makes every vertex of this full walk unmarked. This includes vertices visited during immediate reversals.

In the trace continuation the vertices used over the final radial segment are exactly obtained by reading the crossings from the last back toward the first. Indeed the recursion dropping the first crossing leaves the same segment with one fewer substitution, until the unfolded root is reached. Every argument on this terminal walk therefore extends holomorphically in the local parameter across the auxiliary point. The root trace is regular by the original exterior representation. Compact history terms are entire functions of the terminal physical arguments by the characteristic formula. Each remaining equation is a regular Volterra equation in that parameter, with analytic kernel including the coordinate derivative. Ordered integration gives extension across the point, hence boundedness, without any control on the orders at the avoided poles. This contradicts the signed growing first contribution exactly as for a regular second value.

We conclude that $Q(q)$ is ordinary, and conversely by symmetry. At such a pair choose both lists nonempty by the usual successive loops. For either ordinary chart the only large vertex is the root. The signed exponential estimates then show the two ordinary coordinates $T,S$ have identical principal parts on the normalization. In detail unequal orders or leading coefficients give a ray with a unique largest positive signed real rate. Once the leading terms agree, a pole of $T-S$ makes the ratio of the magnitudes unbounded or tending to zero on an interior growing ray, impossible for the two nonzero leading coefficients. Therefore the difference in (1) is holomorphic, with purely imaginary periods, and vanishes by compactness.

In particular, if in a proposed one-wave match **all** the projected off-wall germs reached in the exterior and the first reflected tiles lie on compact curves, then $D'=D$. Indeed (1) is precisely the hypothesis used in Sections 4–5 of [the equal primitive proof](a-single-wave-with-polynomial-growth-on-reflected-tiles.md). Include the finitely many auxiliary points among those avoided by the chosen paths. Their primitive values on the possible determinations are countable, so the slanted segments and horizontal rays there can still be chosen. At a boundary contact one works in a collar disjoint from these points. In a missed component their avoidance on the physical path is ensured by also excluding their imaginary primitive heights at the starting seam. The comparisons at the original and first reflected infinities are unchanged.

## 2. Estimating visits to several poles

Use all three conditions and both nonparallel waves. We need the ordinary height comparison with a mixed pair used in Section 3 of the mixed-pair proof. At an auxiliary point choose any reciprocal local coordinate $1/X$. At each mark the physical coordinate has the form
$$
                  D_i(X)=a_i X+b_i+O(1/X),\qquad a_i\ne0 .
$$
Here $D_i$ denotes just a coordinate germ. At every other vertex the physical coordinate is uniformly bounded with derivative $O(|X|^{-2})$. The finitely many short words follow by deleting the full list of projections, and the deep tiles stay in a common neighborhood of the limit set avoiding the finitely many poles. The same compact access bounds as in the mixed-pair proof hold.

Consider the trace equations there on $X=r e^{i\theta}$. Condition 2 ensures at most one large argument per edge. We verify the bound
$$
                     \log^+|\text{trace}|\le
                     \mathcal P(M)+C(1+M)\sqrt r                         \tag{2}
$$
for a polynomial $\mathcal P$ in the compact access and crossing cost $M$, including cutoff turns. The compact sources satisfy it since the kernel has at most one large argument. For a bounded differentiated coordinate the integral on $r_0\le s\le r$ has kernel bounded by $Cr s^{-2}\exp(C\sqrt{(r-s)/s})$ exactly as in Section 1 of the mixed-pair proof. If the differentiated coordinate is $D_i$, compose on the right with the inverse constant convolution at the limiting other argument, integrating with respect to $dD_i$. Constant convolutions in this coordinate still add their arguments. Indeed their composition on the radial path uses the same termwise integrations of powers in $D_i$ by primitives, independent of the shape of the image path. Thus at each output the other kernel argument is $O(1/r)$. Since
$$
        |D_i(r e^{i\theta})-D_i(s e^{i\theta})|\le C(r-s),\qquad
        |dD_i|\le C\,ds ,
$$
the reduced kernel is $O(1/r)$ and the two constant convolutions have kernels at most $C\exp(C\sqrt{r-s})$. Constants are uniform by finiteness of the marks. The weighted norm proof there now applies to every occurrence of every mark, giving (2) after $O(M)$ transfers. In particular, this step does not require a common large coordinate **value** at different vertices.

On a reflected ordinary end of height $h=\log|T|$ a signed wave grows with rate at least $c|T|$. The proof of (4) in the derivative-free proof applies, since even a large final auxiliary argument has size $O(|X|)$ and (2) gives the crude bound required there. When the final auxiliary vertex is unmarked, both actual arguments are bounded. By (2) the ordinary growing term then gives
$$
                     h\le \tfrac12\log|X|+C\log(2+M).
$$
This proves exactly the mixed comparison needed.

## 3. Conclusion

Apply Section 3 of the mixed-pair proof with $l_0$ greater than **all** marked depths and with the two auxiliary points allowed unconditionally. The height and short-list estimates count punctures on the base, not vertices above them. At large ordinary heights on the retained part of the means, any auxiliary partner therefore has unmarked final vertex. There are at most eight ordered ordinary-auxiliary pairs. The two ordinary diagonal pairs and their finite sets of translations are unchanged. Thus inequality (5) there and its mean argument produce a compact curve through each putative off-wall arc. Section 1 gives the physical conclusion. Alternatively for two nonparallel directions one may end the compact comparison by $P=Q$ as in Section 4 of the derivative-free proof, since ordinary points have only ordinary partners.

**What worked.** A sufficiently long repetition in the last part of the access pushes even the unreduced old walk beyond every pole depth. For variable histories the absence of two adjacent marks lets each radial transfer keep the square-root growth estimate. [Checks](check_shared_pole_projection.py) verify the example, paths with reversals and a convolution identity under nonlinear parametrization.

**Limits.** Condition 3 is used on compact curves. Condition 2 is used in the radial bounds, and condition 1 controls the mixed-pair count and coordinate orders. The one-wave argument here does not establish compactness in general.
