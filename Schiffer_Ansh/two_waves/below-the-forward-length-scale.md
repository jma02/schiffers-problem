# No competing tip at the full forward length scale

Use the planar sound-soft hypotheses and notation in the
[forward-ray theorem](forward-ray-enclosure.md). Thus $S=\max(1,kR)$
when the true obstacle $D$ is enclosed in the disk of radius $R$
about $o$. Use $Q=S$ for $D$ star-shaped about the interior point
$o$, and $Q=S^4$ without that condition. Competitors $D'$ may be
disconnected, with no geometric uniformity beyond admissibility.

**Theorem.** For matches of **one** prescribed incident plane wave,
uniformly in the direction, the true obstacle and its competitor,

$$
           k\sup_{x\in D'} |x-o| = o(Q^2)\qquad (S\to\infty).
 \tag{1}
$$

In other words, for every $a>0$ there is $S_a$ such that all these
competitors lie in $B_{aQ^2/k}(o)$ once $S\ge S_a$. For the
star-shaped class this excludes a tip at any fixed positive
fraction of the Fresnel distance $kR^2$, without smooth uniform
curvature assumptions. In the general class it improves the
$O(S^8)$ bound to $o(S^8)$. The result applies to two directions
even if their separation decreases arbitrarily rapidly. When they
stay separated the [angle-dependent bound](forward-ray-enclosure.md)
is stronger.

## 1. The outgoing wave at the forward scale

As usual normalize $k=1$, $o=0$ and the incident phase at the
origin to one. Let $\theta,e$ be an oriented orthonormal basis,
with the radial direction $\theta$ first. Write $w$ for the
outgoing correction. We claim that along any sequence $Q\to\infty$
the functions

$$
        W_Q(Y,Z)=e^{-iQ^2 Z} w(Q^2 Z\theta+QY e)
 \tag{2}
$$

are locally bounded and holomorphic on compact subsets of

$$
        Y\in\mathbb C,\qquad \Re Z>0
$$

for all sufficiently large indices on each compact set. The
orientation may vary. On $Y=0$ and real $Z>0$ every subsequential
holomorphic limit satisfies
$$
                    |W(0,Z)|\le C/\sqrt Z .
 \tag{3}
$$

The real estimate follows from Section 1 of the forward-ray
proof and the [uniform exterior bound](unrestricted-planar-enclosure.md).
For the star-shaped case the source in the cutoff representation
has $L^1$ norm $O(Q)$ and support $|p|\le C Q$. At the points
of (2), the complex distance to $p$ is
$Q^2 Z-p\cdot\theta+O(1)$ locally uniformly by expanding the
square root. The outgoing kernel after the exponential removal
is therefore $O(1/Q)$ on each compact set by the
[fixed-order Hankel expansion](https://dlmf.nist.gov/10.17.E5).

For arbitrary obstacles the source estimate used before would
leave a growing factor at this scale. Use instead the expansion
and (3), (10), (12) in the
[unrestricted enclosure proof](unrestricted-planar-enclosure.md).
In particular
$$
 \sum_m |a_m|\le C Q,\qquad
 |a_m|\le \exp(C Q\log(2S))(C S/n)^n
             \quad(n=|m|\ge C S),\qquad Q=S^4.
 \tag{4}
$$

On a fixed compact set of $(Y,Z)$ as above let
$$
 T=Q^2 Z\sqrt{1+Y^2/(Q^2 Z^2)}=Q^2 Z+O(1),
 \qquad \varphi=\arctan(Y/(Q Z))=O(1/Q)
$$
using the branches at 1 and 0, respectively. The angular factor
of mode $m$ has modulus at most $\exp(C n/Q)$, since adding
the argument of $\theta$ costs nothing. By the fixed-order
expansion at orders zero and one and the
[order recurrence](https://dlmf.nist.gov/10.6.E1), using the
larger modulus of the previous two orders at each step,

$$
 |e^{-iQ^2 Z} H_n^{(1)}(T)|
           \le \frac C Q (1+C n/Q^2)^n.
 \tag{5}
$$

Here the constants can depend on the compact set. The sector of $T$
is a closed subsector of $|\arg T|<\pi/2$ for all sufficiently
large $Q$. Up to $n\le B Q$ with $B$ fixed, (5) including the
angular factor costs at most $C_B/Q$, so (4) bounds the sum.
For $n>B Q$ the absolute value of a full term is at most

$$
     \frac C Q \exp(C_0 Q\log(2S))
                  \left[C_1\left(\frac S n+\frac S{Q^2}\right)\right]^n .
$$

Since $Q=S^4$, the bracket is at most $S^{-2}$ for large $S$ and
$B\ge1$. Fix $B$ large enough to absorb the preceding exponential.
The tail converges normally and is bounded. This proves the claim
using the actual outgoing series, which agrees with the field on
the real slice.

## 2. What the tip would force

Suppose (1) fails. Along a sequence $S\to\infty$ take a farthest
point $x_*=r\theta$ on a competitor with $r/Q^2\to Z_*>0$.
A finite limit can be arranged by the earlier $O(Q^2)$ bound.
After taking a subsequence assume the directions have limits.
Then $d\cdot\theta\to1$ by
[the forward-ray estimate](forward-ray-enclosure.md), for instance
with exponent $1/2$. Write $c=d\cdot\theta$, $\beta=d\cdot e$.
The exterior side at $x_*$ is accessible from the unbounded common
exterior, so the true total field vanishes on a local wall arc.
The tangent is $e$, and its derivative is zero there at $x_*$.
In the coordinates of (2) this gives

$$
       i Q\beta\exp(i(c-1)r)+
                        (\partial_Y W_Q)(0,r/Q^2)=0.
$$

Section 1 and Cauchy's estimate imply $Q\beta=O(1)$. Pass to a
limit $Q\beta\to b$ and extract a holomorphic limit of $W_Q$ on
the whole indicated product by normal compactness and a diagonal
argument. The total field with the same phase removed tends to

$$
          F(Y,Z)=\exp(i bY-i b^2 Z/2)+W(Y,Z)
 \tag{6}
$$

since $Q^2(c-1)=-(Q\beta)^2/(1+c)$. By (3) the limit is not
identically zero. Every prelimit satisfies the exact equation

$$
      \partial_{YY} F_Q+2i\partial_Z F_Q+Q^{-2}\partial_{ZZ} F_Q=0,
$$

and hence $F_{YY}+2iF_Z=0$. We have $F(0,Z_*)=0$.
In real $(Y,Z)$ coordinates each prelimit has a zero arc through
$(0,r/Q^2)$ with tangent parallel to the $Y$ axis, even if the
length of that arc tends to zero in these coordinates.

## 3. The limiting equation excludes that tangent

Use $s=Z-Z_*$ for the limit, translating the prelimits instead by
$r/Q^2$ so all zero arcs go through the origin. For this section
write $F$ in $(Y,s)$ coordinates. Its trace $F(Y,0)$ cannot vanish
identically. Indeed $F_s=(i/2)F_{YY}$ then gives every derivative
zero on this slice and holomorphy gives a contradiction. Normalize
by a nonzero constant so the first term in the trace is $Y^m$,
$m\ge1$. Give $Y,s$ weights 1 and 2. The equation gives the full
initial part of weight $m$ as

$$
         H_m(Y,s)=\sum_{l=0}^{\lfloor m/2\rfloor}
              \frac{m!}{l!(m-2l)!}(is/2)^l Y^{m-2l}.
$$

There are no lower weights. In particular
$t^{-m} F(tu,t^2)=H_m(u,1)+O(t)$ uniformly on compact $u$-sets.
The roots of $H_m(u,1)$ are simple and lie on the diagonal
$e^{-i\pi/4}\mathbb R$ by
[the Hermite calculation](distant-supporting-points.md).
The reflected function $F^\#(Y,s)=\overline{F(\bar Y,\bar s)}$
has the other diagonal. Thus on small positive slices $s=t^2$
the only possible common root near the origin comes from the
root zero for odd $m$. It is simple and $Y=O(t^2)=O(s)$ by
the simple-root estimate. These roots account for all local
roots, since the $m$ scaled roots exhaust the count on a fixed
small $Y$-circle by Rouché's theorem.

Apply [the shrinking-arc lemma](forward-ray-enclosure.md) to the
translated prelimits. A common complex curve germ of $F,F^\#$
must exist. By the root count it has common multiplicity one and
is a holomorphic graph $Y=b_0(s)$ with $b_0(0)=0$. More explicitly,
encode the roots in the fixed circle by two monic polynomials
with holomorphic coefficients. Their common factor over the
meromorphic functions of $s$ has positive degree by the lemma and
degree at most one by the simple-root count. Its single root is
bounded, so the graph extends across zero. The graph is real on
real $s$ by conjugation and uniqueness.

For the tangent conclusion apply the same lemma after the fixed
holomorphic change $(Y,s)\mapsto(Y-b_0(s),s)$, which preserves
the real plane. Now the only common curve germ is the line with
first coordinate zero and has common multiplicity one. Hence the
prelimit tangents must tend to that line. Yet they are all parallel
to the first coordinate axis, unchanged by the shear. This
contradiction proves (1). $\square$

**Outcome.** At a distance comparable to $Q^2$ the outgoing parts
remain holomorphic and uniformly bounded after removing the radial
phase and scaling transverse distances by $Q$. The fixed positive
longitudinal limit is essential to the argument. At distances
$o(Q^2)$ the scaled points can approach the edge $Z=0$ where
the compact bounds in Section 1 need not be uniform. Thus (1)
supplies neither an explicit rate nor a smaller fixed exponent.
It does not exclude closer competitors.
