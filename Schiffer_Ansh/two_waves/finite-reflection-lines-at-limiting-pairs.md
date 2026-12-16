# Only finitely many pairs of straight lines in each compact part of the strip

Fix a bounded planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior, and $k>0$. Suppose distinct pairs of distinct directions converge, each pair matched in both complete complex patterns by one admissible competitor different from $D$. Competitors may vary. Use the component, strip and four real rows of the [straight segment theorem](straight-zero-segment-at-limiting-pairs.md). Take $E^*=\{\bar z:z\notin D\}$ with closed solid convention. Write a direction as a unit complex number.

**Theorem.** In each compact coordinate rectangle of the strip strictly after its starting rim, there are only finitely many possible pairs of lines
$$
             \mathcal L_z=z_b+\xi\mathbb R,\qquad
             \mathcal L_w=w_b+\bar\xi\mathbb R                      \tag{1}
$$
from the straight segment theorem. Thus, apart from a null set of auxiliary labels, the endpoints of the finite paths there lie on these paired lines. The assertion includes opposite and coalescing limiting directions. For each such pair, if $\sigma$ denotes reflection in $\mathcal L_w$, the connected component of
$$
                               E^*\cap\sigma(E^*)                   \tag{2}
$$
containing $w_b$ is bounded. In particular neither half-line of $\mathcal L_w$ from $w_b$ can stay entirely in $E^*$.

It is enough to use the two real rows of the first limiting plane wave **after** applying the straight segment theorem. Equation (2) concerns the actual exterior of the fixed obstacle, not a limiting competitor.

## 1. Two reflections and the incident exponential

Use $x,y$ as independent complex characteristics and $p=k^2/4$. Fix a common anchor $z_0$ along the rim as in [Section 1 of the strip comparison proof](separation-of-terminal-paths.md). For the two real rows use the column $A(y)$ of their anchored edge values. Near any given point of the embedded strip we have one common determination of $A$ from the rim. In fact the free edge continues along the whole strip, a simply connected set in the conjugated true exterior after the rim. This does not involve the continued graph $Z$.

At a stop as in (1) use the column $V_b$ from [equation (6) of the straight segment proof](straight-zero-segment-at-limiting-pairs.md):
$$
       (V_b)_{xy}=-pV_b,\qquad V_b(x,w_b)=0,\qquad
       V_b(z_0,y)=A(y)-P_b(z_0,y),                                 \tag{3}
$$
where $P_b$ is the terminal history. This column is entire in $x$ and holomorphic in $y$ on a disk about $w_b$ in $E^*$, with continuation along free paths in $E^*$. It is purely imaginary for $x=z_b,\ y\in\mathcal L_w$ near $w_b$. Define
$$
    S_b(x,y)=\bigl(z_b+\xi^2\overline{x-z_b},
                              w_b+\bar\xi^2\overline{y-w_b}\bigr).
$$
Then
$$
                    V_b(x,y)=-\overline{V_b(S_b(x,y))}.             \tag{4}
$$
Indeed the reflected column with the minus sign satisfies the same equation, since the two derivative factors multiply to one. It agrees on $x=z_b$ by the identity theorem in $y$, and on $y=w_b$ by the other zero data. Uniqueness for the two characteristic edges proves (4). We can use (4) on the entire product of the $x$ plane and a free disk centered at $w_b$.

We specify the growth estimates used below. For $d$ the first limiting direction define
$$
           I_\pm(x,y)=\exp\{\pm ik(\bar d x+d y)/2\},\qquad
           V_{b,\pm}=V_{b,1}\pm iV_{b,2}.
$$
Here the first two real rows are the real and imaginary parts of the first complex field. On a path out through $E^*$ followed by a ray near infinity,
$$
                 V_{b,\pm}(x,y)=I_\pm(x,y)+O(e^{C\sqrt{|y|}})      \tag{5}
$$
for $x$ in a fixed compact set. The ray may have any fixed initial offset. Also when $w_b,w_c$ are in a common small patch with the same determination of $A$,
$$
                       V_b-V_c\quad\text{extends to an entire
                       column in }(x,y)                            \tag{6}
$$
with bound $Ce^{C\sqrt{|y|}}$ for bounded $x$. The bounds can depend on the chosen stops and fixed path, which is sufficient.

For details, at $x=z_0$ in (5) the edge of the incident wave is exact. The scattered edge, including the conjugate continuation for the minus row, has at most the stated smaller growth by the compact boundary representation in [Section 2 of the common null vector proof](terminal-null-vector.md). The free Helmholtz kernel at fixed first coordinate has a power series in the product of the coordinate differences, with factorial squares in the denominator, plus the logarithm times such a series. On a fixed final ray the logarithmic and polynomial factors are absorbed by enlarging $C$. The integrable fixed-coordinate logarithm at the anchor is allowed, or the boundary can be displaced locally across the analytic rim. The history itself is an integral of the entire kernels $J(x-z,y-w)$ over a bounded path of finite free-coordinate length with bounded densities, so is entire in both variables with the same smaller growth. Thus in (6) the $A$ terms cancel on $x=z_0$, leaving entire edge data of this smaller growth. On a fixed common $y$ section the data are entire in $x$.

To pass from the edges to (5) and (6), subtract the incident solution in (5) and integrate the characteristic equation on the rectangle from the section and the anchor. Ordered iteration is bounded by the maximum of the edge data times a constant times
$$
                   \sum_{j\ge0}\frac{(p\,l_x l_y)^j}{(j!)^2}
                     \le \exp(2\sqrt{p\,l_x l_y}).
$$
Here $l_x$ is bounded and $l_y=O(1+|y|)$ along the fixed paths with final rays or on straight segments for (6). This also proves the claimed entire continuation for (6).

Suppose now infinitely many different line pairs occur in a compact rectangle. Pass to a sequence with $w_b,z_b,\xi$ convergent, since the free marks are in a compact strip patch after taking a subsequence, the physical marks are bounded and $|\xi|=1$. Subscripts $b,c$ below denote two sufficiently late members. The product $S_c S_b$ has form
$$
                   (x,y)\longmapsto(\bar\lambda x+s,\lambda y+t),
                   \qquad |\lambda|=1 ,                           \tag{7}
$$
and converges to the identity as the two indices tend to infinity. Combining (4) for both members with (6), for $V=V_b$ we have
$$
                   V(\bar\lambda x+s,\lambda y+t)-V(x,y)=B(x,y),   \tag{8}
$$
where $B$ is entire and has the smaller growth of (6). Indeed substituting $V$ for $V_c$ in its reflection introduces only the entire difference and its reflected conjugate. All comparisons begin on a common open product patch, since the two centers are close in a fixed free disk and both reflection identities hold there after shrinking.

Continue (8) out along one fixed path to infinity from the patch. Choose the path first from the limiting free center to a point far outside the obstacle, with positive clearance. For all sufficiently late pairs the image path under $y\mapsto\lambda y+t$ is free too, including an outward ray beyond a sufficiently large fixed disk. Short connections at the start can be made inside the patch. On the ray apply (5) to the plus combination of (8). Take its direction so that $ikd y/2$ has maximal positive real slope $k/2$. If $\lambda\ne1$ the rotated exponential has strictly smaller slope $(k/2)\Re\lambda$, which cannot cancel the original term modulo $O(e^{C\sqrt{|y|}})$. Therefore $\lambda=1$. The same comparison gives
$$
                        e^{ik(\bar d s+d t)/2}=1 .                 \tag{9}
$$
A single incidence could allow a translation satisfying (9). We eliminate it using the scattered field.

## 2. The translation and access to infinity

Suppose $t\ne0$. The two determinations in (8) can be taken on the **same** exterior sheet near a far point: the starting $y$ and $y+t$ in the common patch are joined there by a short segment, and the narrow band between the chosen path and its translate is disjoint from the obstacle for sufficiently small $t$. The identity of these determinations after the same connecting segment at the far end follows by homotopy of continuation in that band. From the far point follow a circular arc of sufficiently large radius to the direction $t/|t|$, with its translate still in the free exterior band. Thus (8) holds with one common determination of $V$ on a half-plane
$$
                \Re(y\bar t/|t|)>R
$$
for large $R$, since the half-plane is simply connected and translation by $t$ takes it into itself. Here and throughout, $x$ can range over the entire plane.

We can therefore continue $V$ to both whole complex planes by the formula
$$
          V(x,y)=V(x+ns,y+nt)
                         -\sum_{j=0}^{n-1} B(x+js,y+jt) .          \tag{10}
$$
For any compact set choose $n$ large enough that the first term is on the chosen half-plane. The formula is independent of further increases in $n$ by (8). This entire continuation agrees with the original germ by retracing the path, so (3) gives entire continuation of both real rows of $A$ as functions of $y$.

This is impossible. The other characteristic edge at the real starting point is the conjugate reflection of each real edge and is therefore entire as well. Solving on these two edges by the rectangle series gives an entire extension of the actual total fields, agreeing first near the analytic rim and hence in the connected exterior. Subtract the incident wave. An entire outgoing Helmholtz solution is zero by Green's identity on large disks and Rellich's lemma. But the incident traveling wave alone cannot vanish on the rim. Thus $t=0$. Equation (9) and smallness then give $s=0$ as well. Since each $S_b$ is an involution, $S_c S_b$ being the identity means exactly the same pair of lines. This contradicts the distinct sequence and proves finiteness.

For the remaining assertion fix one line pair. If the component in (2) were unbounded, continue (4) on a path in it to a large exterior circle and then along a ray of maximal positive slope for $I_+$. The two real equations give
$$
                  V_{b,+}(x,y)=-\overline{V_{b,-}(S_b(x,y))}.
$$
The reflected exponential from (5) has $y$ coefficient $ik\bar d\,\xi^2/2$. Comparison of the real slopes forces $\bar d\,\xi^2=d$. In that case write
$$
      S_b(x,y)=(\xi^2\bar x+s_0,\bar\xi^2\bar y+t_0),
      \quad s_0=z_b-\xi^2\bar z_b,\quad
                     t_0=w_b-\bar\xi^2\bar w_b .
$$
The reflected and conjugated leading exponential on the right before the minus sign is $I_+(x,y)$ times
$$
                     \exp\{ik(d\bar s_0+\bar d\bar t_0)/2\}.
$$
The exponent is real because $\xi^2=d^2$ makes the expression in parentheses purely imaginary. This strictly positive factor cannot equal $-1$. The error terms have smaller growth, a contradiction. This proves (2).

**What worked.** The imaginary boundary identity on one straight segment gives an exact reflection in the two characteristic variables. The product of two nearby reflections can be followed to infinity even if neither individual reflection can. A small nonzero translation would extend both edges to entire functions.

**Where this stops.** These are finitely many *pairs of lines* on any compact strip patch. Infinitely many contacts on one fixed pair have not been ruled out. The assertion requires an accumulating family at fixed $D$, whereas a single exceptional pair could be isolated.

[Finite checks](check_reflection_lines.py) test the product of reflections, the sign obstruction and the translation formula.
