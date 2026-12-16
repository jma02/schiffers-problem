# Equal moduli at zero and infinity, and three directions in advance

Let $D$ be a bounded planar sound-soft Jordan solid with a rational exterior map regular and one-to-one on the closed unit exterior in the sphere. Write
$$
                        f(w)=aw+O(1)\qquad(w\to\infty),\qquad a\ne0 .
$$
All competitors are bounded sound-soft solids with $C^2$ boundary and connected exterior. Fix $k>0$. The measured data for each incident plane wave are its full complex far field.

**Theorem 1.** Suppose $f$ has at most a simple pole at zero. Any **three pairwise nonparallel directions fixed in advance** determine $D$. The orders and the number of poles away from zero are unrestricted.

**Theorem 2.** Two nonparallel directions suffice if the modulus of the residue $b_1$ at zero differs from $|a|$, including $b_1=0$. In the remaining case $|b_1|=|a|$ set
$$
            c=a/\bar b_1,\qquad \omega_i=\sqrt c\,\bar d_i ,
$$
using complex unit numbers for the directions and either common square root. Two nonparallel directions suffice also in this case provided
$$
               \omega_1,\omega_2\notin\mathbb R,\qquad
                         \omega_1\ne\pm\bar\omega_2 .                      \tag{1}
$$
For example if $c=1$ the excluded configurations in (1) have a direction on the real axis or have the two incident lines reflected into one another across it. The condition is a sufficient condition.

The assertions for unequal moduli follow from the [nonzero-pole](rational-exteriors-with-multiple-poles.md), [smaller-residue](simple-pole-at-zero.md) and [larger-residue](large-residue-at-zero.md) theorems. In particular the new case in this note is the equality. The proof uses the comparison in the larger-residue theorem. We give the changes in detail because the two singularities of a field are now on the same spectral circle, and they can also coincide.

## 1. Selecting fields and two determinations

Assume $|a|=|b_1|$. There is another finite pole, since otherwise the derivative of $a w+b_0+b_1/w$ vanishes on the unit circle. Use the notation of [Sections 1–2 of the larger-residue proof](large-residue-at-zero.md), with
$$
 X=A(t),\quad Y=B(u),\quad
 \alpha=ik\bar d/2,\quad\beta=ikd/2,\quad \sigma=c\alpha,\quad\gamma=\beta/c,
 \qquad \lambda=k^2/4 .
$$
In particular the original diagonal is $X=P(Y)=cY+\Delta(Y)$, where $\Delta$ is nonconstant holomorphic at infinity with first nonconstant term $d_m Y^{-m}$, $d_m\ne0$. Fix $\kappa=(ik/2)\sqrt c$, $s_{\rm d}=\kappa/c$. Then $\kappa^2=-\lambda c$. For each signed field write $\omega=\alpha/s_{\rm d}$. This is the $\omega_i$ above or its negative, with both signs available by physical conjugation. Its spectral singularities are at
$$
                 \alpha=s_{\rm d}\omega,\qquad
                 \gamma=s_{\rm d}\bar\omega .
$$
Thus the distinct sets
$$
              \{\omega,\bar\omega\},\qquad \omega\in\{\pm\omega_i\}_i         \tag{2}
$$
are pairwise disjoint and have one or two elements.

We need just the following two properties of the incident lines.
* Two of the lines have nonreal $\omega_i$.
* There are at least three distinct sets in (2).

For three nonparallel lines at most one has a real $\omega_i$, and the six signed values require at least three sets. For two lines satisfying (1) the two lines contribute disjoint sets even after the sign changes. Each gives two sets except that a purely imaginary value gives one set. At most one line is purely imaginary. This proves both properties.

Suppose a different competitor gives the same data. As in Section 1 of the larger-residue proof, choose a pair of nonparallel directions to obtain fixed lifts over $t=u=0$ with nonzero common height measure. All other zero identities continue on the same normalized component. This reduction only uses $c\ne0$, the two ordinary traces after subtraction, the finite-coordinate proposition and the extra-pole comparison. At the centers of the all-scale comparison we again have comparable $|X|,|Y|$. For
$$
         T^2=-\lambda XY,\qquad s=T/X,\qquad h=\alpha/s,\quad
                  j=-\sigma s/\lambda ,
$$
we now have $|hj|=1$. Consequently the limiting moduli at every subsequential limiting ratio are **both one**. Otherwise a single visible residue dominates at some simultaneous phase rotation, as in Section 1 there. In particular $|s|\to |s_{\rm d}|$.

Set $H=(\log X+\log Y+\log\lambda+i\pi)/2$ and $x=(\log Y-\log X+\log\lambda+i\pi)/2$ on the fixed lifts. Apply Section 2 of the larger-residue proof at simultaneous choices $\Im H=\pi n,\pi(n+1)$ with $T=(-1)^l e^H$, $s=(-1)^l e^x$ at index $l=n,n+1$. For the moment fix one of the two phases and pass to an initial limiting $s=s_{\rm i}$, with $|s_{\rm i}|=|s_{\rm d}|$. Use only fields whose sets in (2) omit $s_{\rm i}/s_{\rm d}$. At most one set has been dropped, leaving at least two. At least one remaining set has two elements. Indeed if the two required nonreal lines are reflected into one another, together they supply two different two-element sets. Otherwise they supply at least three such sets. Thus we can always use a field with $\alpha\ne\gamma$ for the side-circle argument.

For the remaining fields both spectral singularities stay a positive angle from the saddle. In the two separate inversion integrals make the small outward bulges of Section 2 there in each integral as needed. In the horizontal variable the singularity is at $\alpha$, in the vertical one it is at $\sigma$. They are never required to be enclosed by a single deformed contour in the same variable. Both saddle germs are added in the local formula (4) there. If $\alpha=\gamma$, the singularities in that local amplitude coincide on continuation, with residues **adding**. In its differential the residue is
$$
                         1+e^{(\alpha-\gamma)\Delta(\infty)}=2 .
$$
Indeed the two residues in that formula were computed separately before addition. The vertical logarithmic remainder retains the stated bound.

The log-ratio disk for a field with two distinct singularities can be fixed as in Section 2 there. Use a compact chain avoiding the vertical singularity and going to the horizontal pole after its removal. A path in the logarithmic plane need not stay in the circle of either singularity. The same side-circle proof therefore supplies, on a fixed determination, a sequence of actual zeros with $T\to+\infty$ and $s\to s_*$ in an arbitrarily small prescribed neighborhood of $s_{\rm i}$. We can do this for both indices with the disks centered at the same $x_c$ as in that proof. It is essential here to distinguish $s_*$ from $s_{\rm i}$.

## 2. Excluding a ratio different from the original one

Write $\mathcal P$ for the union of the spectral points $s_{\rm d}\{\omega,\bar\omega\}$ for the retained sets. A point $q\in\mathcal P$ projects in the angular integral to
$$
                 p(q/s_*)=1-\tfrac12(q/s_*+s_*/q).
$$
If two distinct points have the same projection, their product equals $s_*^2$. By taking the prescribed neighborhood above sufficiently small, any such equality forces $s_*=s_{\rm i}$, since this is a fixed finite list of possibilities. The same applies to a projected value $0$ or $2$, since then $s_*=\pm q$.

Suppose $s_*\ne s_{\rm i}$. All projected values are distinct, nonzero and different from two. At least one has modulus less than two. To see this, at the initial limit all retained values are in $(0,2]$ and at most one point has value two. This argument uses at least two retained sets. It persists on a small neighborhood. Pick a projected value of smallest modulus. The straight segment to it misses two and all other projected values. Any other retained set supplies a second amplitude missing the endpoint. The simple pole contradiction of [Section 3 of the larger-residue proof](large-residue-at-zero.md) applies, including the case of a logarithmic remainder. A singleton set still gives a nonzero pole of residue two. This contradiction gives $s_*=s_{\rm i}$.

Suppose now $s_{\rm i}\ne\pm s_{\rm d}$. We distinguish whether a set was dropped.

* If none was dropped, at least three sets are present. Each projected value has at most two preimages, and the two distinct points of a single set have product $s_{\rm d}^2\ne s_*^2$. Thus the smallest projected value is strictly between zero and two, has a single inverse point in any one set where it occurs, and misses at least one other set. Apply the same simple pole contradiction.
* If a set was dropped, it has two elements because $s_{\rm i}\ne\pm s_{\rm d}$. For a dropped field exactly one of its two poles occurs at the saddle on this limiting ratio. We justify below that this is impossible on the actual sequence.

To prove the second assertion use one retained field with two distinct singularities. Its angular amplitude is nonzero as a germ by its horizontal pole on continuation. From the scaled Hermite calculation in Section 3 of the larger-residue proof, on a subsequence
$$
                    \sqrt{2T}\log(s/s_*)\to b\in\mathbb R .                \tag{3}
$$
The reality follows from the real simple roots of the Hermite polynomial, as in (10) of the [opposite-direction calculation](opposite-waves-for-rational-exteriors.md). Here $T$ is positive real.

In the inversion integral having the pole at the saddle take an outward radius factor $\exp(A/\sqrt{2T})$ with $A>|b|+2$. The relevant variable is $s\exp(A/\sqrt{2T}+i\theta)$ horizontally or $(-\lambda/s)\exp(A/\sqrt{2T}+i\theta)$ vertically. The pole is enclosed on the inner side of the new circle. After division by $e^{2T}$, the pole term in this integral has a nonzero constant factor times the limit
$$
        \frac1{2\pi}\int_{\mathbb R}
              \frac{\exp((A+i r)^2/2)}{A+b'+i r}\,dr
             =\frac1{\sqrt{2\pi}}\int_0^\infty e^{-b't-t^2/2}\,dt>0,        \tag{4}
$$
with $b'=b$ or $-b$ respectively. Indeed scale $r=\sqrt{2T}\theta$, use (3), and apply precisely the Gaussian bound in (11) of the opposite-direction calculation. The fixed translations in the inversion have nonzero limiting exponential factors. The other circle has its pole separated in angle and can bulge out around that pole, leaving only an $O(T^{-1/2})$ contribution near the saddle. The anchor has the same bound. On the shifted arc the distance to the pole is bounded below by a constant times $T^{-1/2}$, so even the vertical logarithmic remainder costs $O(T^{-1/2}\log T)$ by the Gaussian bound. All other pieces have a strict gap as before. Thus the dropped field cannot vanish. This proves the assertion.

We have shown for both adjacent choices that $s_*=\pm s_{\rm d}$ and the two limiting $x$ values agree, using small disks about the same center. The two spectral ratios are negatives of one another.

## 3. The common ratio on the original diagonal

Take the two nonreal lines from Section 1, labelled $i=1,2$. At either limiting ratio $s_*$ we have $h_i=j_i=\pm\omega_i$ for the corresponding choice of sign. Each of these two lines has both signs available because neither signed value is real. In particular both singularities are separated from the saddle. Their coincident projection is
$$
                        p_i=1-\Re h_i\in(0,2) .
$$
For each line choose the sign with $\Re h_i\ge0$ so $p_i\le1$. We can find a comparison field regular along a slightly longer segment than $[0,p_i]$. When $p_i<1$ take the opposite sign on that same line, with projection $2-p_i>1$. When $p_i=1$, take the sign on the other nonreal line with projection greater than one. This is possible since the two lines are distinct, so at most one is purely imaginary.

We spell out why the coincident singularity argument in [Section 4 of the larger-residue theorem](large-residue-at-zero.md) applies here. Each of the two chosen fields has $h_i\ne1/h_i$. On the two inverse angular branches the two poles are at different spectral points $\alpha_i$ and $\gamma_i$. At a nearby log-ratio displacement $y$ their projections are $p(h_i e^{-y})$ and $p(h_i e^y)$ as there. The segment ends before the other branch value $2$, and the comparison field just selected avoids the entire segment. Thus (8) there holds for auxiliary rays near the positive axis, with a different comparison field permitted for each line. The two sides of the segment are used with a common square root. Earlier, nonreality of the **projection** had been used to separate the opposite sign's segment. The strict ordering here supplies that separation directly.

The construction (10)–(12) there now gives the difference of the incident and reflected residue terms plus a slit term satisfying the derivative bounds (11). The comparison with the exact diagonal uses the same saddle germs. On matching determinations both circles can be deformed with a bulge about each of the two separated pole angles, so the normalized integral at the matching diagonal still has zero formal expansion as required for the finite integration lemma on the two bypasses. Those bypasses are regular even though the original straight segment reaches a singularity. The residue comparison rules out a nonzero root of order $T^{-1/2}$ by varying the test angle slightly. This variation is essential if the exponent difference is imaginary on the central ray.

It follows that for the same common formal root, expressed in $Y^{-1/2}$, the displacement $b=X-P(Y)$ has constant term $C$ and obeys (14) there, in particular
$$
             b=C-\frac{\gamma_i C}{c(\alpha_i-\gamma_i)}
                            \Delta'(Y)+O(|Y|^{-m-2}),\qquad i=1,2 .
$$
The two fractions are different since
$$
                 \frac{\gamma_i}{\alpha_i-\gamma_i}
                              =\frac{1}{\omega_i^2-1}
$$
and the two directions are nonparallel. This remains true upon sign changes. Hence $C=0$. By the simple-root estimate following (14) in that proof, the formal root agrees with the exact diagonal through every order. In this use of the estimate the coefficient $\alpha_i-\gamma_i$ is nonzero because both chosen lines are nonreal. The formal conclusion applies to both sequences.

One more change is needed in [Section 5 there](large-residue-at-zero.md). A longer inversion arc could now meet the poles. Use instead the **difference** of the chosen continued field and the same field on matching determinations, with the same physical variables. This can be done along the whole lifted half-turn. Its two traces are small by the [small trace proposition](equal-pole-small-traces.md) and the compact changes of the base point. More explicitly, the individual traces at fixed opposite anchor change by small terms under an access loop. Moving the opposite anchor on a compact path adds the integral of the Bessel kernel along that history, again small in the varying coordinate. The matching accesses are chosen equal in the two parameters on the original diagonal and continued together over the half-turn.

On the diagonal the difference equals the field on the proposed determinations. At each of the two positive sequences in its own parameter $T$, the difference has zero formal angular expansion on the convergent diagonal graph, by subtraction of the two initial saddle expansions. Use the same signed field from either nonreal line on both rays. Its two signs were retained and have no pole at the saddle at either end. The difference has no nonzero transform singularities, so the arcs out to angles $\pm(\pi/2+\epsilon)$ and the decay estimates in Section 5 apply exactly to it. They give exponential decay on both real tails of a single lifted square root $Q$, since the two limiting log ratios agree. Its bound on the intervening half-plane is $\exp(2|\Re Q|+O(1+\sqrt{|Q|}))$ by the two small traces. The quadrant bounds and boundary log argument of that section imply exact vanishing on the diagonal for the actual field. Finally the simple central Hermite root for the actual field gives equality of its two nearby zero graphs. Returning the identity $t=u$ to the physical arc forces $|t|=1$, a contradiction. This proves both theorems.

**What worked.** Counting conjugate pairs on the spectral circle separates the projected singularities except at a single pole directly at the saddle or at the true diagonal. The Gaussian integral rules out the former. At the latter, comparing two lines settles the constant displacement already at the first derivative of the analytic correction. Subtraction of the matching field permits the longer inversion arc.

**Where this stops.** Two lines that do not satisfy (1) in the equality case are not covered by Theorem 2. Theorem 1 has no angular condition beyond pairwise nonparallelism, but uses three lines. A higher-order pole at zero or a general smooth obstacle need not satisfy the hypotheses.

[Checks](check_equal_residue.py) enumerate the sign sets on finite angular grids and test the Gaussian formula and the first correction coefficient.
