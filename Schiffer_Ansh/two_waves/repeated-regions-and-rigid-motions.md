# Repeated regions of disagreement and rigid motions between crossings

Take $k>0$ and two distinct prescribed incident directions, possibly opposite. The measurements are complete complex sound-soft far fields. The obstacles are bounded nonempty $C^2$ solids with connected exteriors. We give two tests based on repeated local geometry. In the first, the dimension need not be small. In the second, the copies need not be translates.

## 1. Translated copies

Suppose the two total fields $U_1,U_2$ of one obstacle $D$ have the required zeros at the translates by all $t\in T$ of one of the following configurations. Here $T\subset\mathbb R^n$ is finite and nonempty, $m=|T|$, and $E$ is the exterior of $D$.

* A fixed bounded connected open region $C$ in $\mathbb R^n$, $n\ge2$. Each $C+t$ is in $E$ and the fields vanish on $\partial(C+t)$. Let $h$ be the real dimension of the Dirichlet eigenspace at $k^2$ on $C$.
* In the plane, two transverse analytic wall arcs with a chosen sector between them. At each translate, the fields have analytic germs vanishing on the two arcs and agree with those germs on the translated sector near the vertex. Let $h$ be the real dimension of the local Helmholtz solutions vanishing on the two arcs. Only finite $h$ gives a restriction.

Assume the component of
$$
                         \bigcap_{t\in T}(E-t)                        \tag{1}
$$
containing $C$ or the chosen local sector is unbounded. This is a passage to infinity for the **aligned** exteriors. No symmetry of $D$ is assumed. These hypotheses arise, for instance, under a two-wave match with repeated nested replacements or repeated exposed crossings, by the [trace and continuation arguments](finite-realizations-in-five-dimensions.md).

For $m>1$ define
$$
 r=\max_{v\ne0}\#\{t\in T:t+v\in T\}.
$$
For $m=1$ set $r=0$. Count directed differences, so reversing the direction sends $v$ to $-v$.

**Theorem 1.** The necessary dimension is
$$
                         h\ \ge\ 4m-2r\ \ge\ 2m+2.                   \tag{2}
$$
For a single incident plane wave the bound is $h\ge2m$. In particular we obtain the following necessary counts for any two distinct prescribed waves.

| Positions of the copies | Required $h$ for equality |
|---|---:|
| Two distinct positions | at least $6$ |
| Three positions forming a triangle | at least $10$ |
| $m\ge2$ positions with no repeated nonzero directed difference | at least $4m-2$ |
| $m$ equally spaced positions on a line | at least $2m+2$ |

Thus each row excludes equality for a dimension below the number shown. For instance two translated regions of dimension four cannot both be used in the same match with (1), although either region separately passes the four-solution count. Adding other obstacles is allowed provided (1) remains valid.

**Example with a guaranteed passage.** Let $K\Subset W$ be smooth bounded solids with connected exteriors, and $C=W\setminus\overline K$ connected. Compare the union of all $K+t$ with the union of all $W+t$ for $t\in T$. Suppose the closed sets $\overline W+v$ for **distinct** $v\in T-T$ are disjoint. This can always be arranged by dilating the set of centers sufficiently. The exterior of the union of the larger copies is connected, so equality gives the required boundary traces for the smaller obstacle. The aligned exteriors in (1) exclude just the closed copies of $K$ at the difference vectors. Their joint exterior is connected, by detours in disjoint exterior collars, and contains $C$. Hence (2) applies. For this example the positions may be chosen after $K,W,k$ are fixed. For every finite $h$, sufficiently many copies rule out equality.

### Proof

Let $F_s(\theta)$ be the far field of $U_s$ at observation direction $\theta$. These two functions are complex linearly independent. Otherwise a nonzero combination of the two incident waves would vanish on $\partial D$ by Rellich's lemma and continuation. Dividing by one incident wave gives a nonconstant exponential in the difference direction that is constant on the boundary and hence in the interior by following perpendicular lines, impossible.

The field $U_s(x+t)$ has outgoing far field
$$
                   e^{ik\theta\cdot t} F_s(\theta) .                \tag{3}
$$
Here we use the outgoing factor $e^{ik|x|}$. The sign follows from $|x+t|=|x|+\theta\cdot t+o(1)$ with $\theta=x/|x|$. The incident coefficient is $e^{ikd_s\cdot t}$ and we need no normalization. If the complex rank of (3) over all $s,t$ is $b$, then $h\ge2b$. Indeed choose $b$ independent patterns. A real relation among the real and imaginary parts of their totals on $C$ or as germs extends on (1) to the exterior of a large ball. The real part of the incident combination decays and hence vanishes by averaging its square over expanding balls. The outgoing combination is purely imaginary and therefore zero by Rellich's lemma. Independence gives the asserted rank. In the region case the zero boundary values give membership in $H^1_0(C)$ by truncation.

It remains to count (3). Write $e_t(\theta)=e^{ik\theta\cdot t}$. We first check that for **every finite set** of distinct vectors these functions are independent on the unit sphere. Choose a unit vector $a$ having distinct dot products with all of them, and take a perpendicular unit vector $b_0$. A relation restricted to $\theta=b_0\cos z+a\sin z$ holds for every complex $z$ by holomorphic continuation. At $z=-iy$, $y\to+\infty$, the term with largest $a\cdot t$ dominates in modulus, forcing its coefficient to vanish. Repeat. Thus we may compare coefficients even after multiplying sums, with $e_te_u=e_{t+u}$.

Choose $a$ separating all distinct vectors in $T-T$ as well as $T$. For a nonzero finite sum $A$ supported on $T$, write $\ell(A)$ for the vector with largest $a\cdot t$ among its nonzero terms. The leading vector of a product of two nonzero sums is the sum of their leading vectors since the maximal pair is unique.

Consider the vector space of relations
$$
                 A F_1+B F_2=0,\qquad
                 A,B\in\operatorname{span}_{\mathbb C}\{e_t:t\in T\}.
                                                                    \tag{4}
$$
Projection onto $B$ is injective. In a nonzero relation neither component is zero, and the two sums cannot be proportional by independence of $F_1,F_2$ and analyticity. Fix a nonzero relation $(A_0,B_0)$ if one exists. If its two leading vectors agree, choose a constant $c$ canceling the leading term of $A_0-cB_0$. Otherwise use $c=0$. In either case
$$
                     v=\ell(A_0-cB_0)-\ell(B_0)\ne0.
$$
Eliminating the far fields from (4) gives
$$
                  (A-cB)B_0=(A_0-cB_0)B.                            \tag{5}
$$
Indeed the difference times $F_1$ is zero and $F_1$ is nonzero on an open set. Analytic continuation gives (5) on the whole sphere. Comparing leading vectors now yields
$$
                         \ell(A-cB)=\ell(B)+v
$$
for every nonzero relation, with the **same** $v$. Row reduction in the $B$ coordinates produces a basis with distinct leading vectors. Each of them belongs to $T$ and stays in $T$ after adding $v$. Hence there are at most $r$ independent relations. This proves $b\ge 2m-r$. A nonzero translation cannot preserve a finite nonempty set, so $r\le m-1$. For one wave the independence of the $e_t$ gives rank $m$ directly. This proves (2).

## 2. Rotated and reflected copies when $h\le5$

Suppose the reference configuration and each of its images under some rigid motions $g(x)=Qx+t$ have the same type of zeros as in Section 1 for the same two waves of $D$. We require only that the component of
$$
                           E\cap g^{-1}E
$$
containing the reference region or sector is unbounded for each $g$ separately. For crossings the chosen sector is to be carried to the chosen sector. Put $P=\{d_1,d_2\}$, and write $F_d$ for the two measured patterns.

**Theorem 2.** If $h\le5$, every such rigid motion preserves $P$ by its linear part and satisfies
$$
             F_{Q^Td}(\theta)
                 =e^{ik(Q\theta-d)\cdot t}F_d(Q\theta),
             \qquad d\in P,\quad Q^T P=P .                           \tag{6}
$$
All these rigid motions fix **one common point** determined by the two measured patterns. In particular none is a nonidentity translation, a glide reflection or a screw motion with nonzero axial translation.

In the plane this gives the following restrictions without any assumption of global symmetry of the scatterers.

* If the directions are not opposite, the only possible nonidentity motion is reflection in a line parallel to $d_1+d_2$ through the common point. At most two distinct copies are possible.
* If the directions are opposite, the possible motions are the identity, the half-turn about the common point and reflections through that point in the lines parallel and perpendicular to $d_1$. There are at most four distinct copies.

For example, a repeated planar crossing carried to the next one by a rotation through an angle other than $0$ or $\pi$ rules out **every** prescribed pair when $h\le5$ and the passage condition holds. Two different reflection axes must be perpendicular and the incident directions must be opposite. For two convex obstacles, a common exterior sector at each crossing with one sector carried to the other gives the passage by the supporting tangent lines.

**Proof.** The normalized total
$$
                     e^{-ik d\cdot t}U_d(Qx+t)
$$
has incident direction $Q^Td$ and the right-hand side of (6) as its pattern. It corresponds to $g^{-1}D$ and satisfies the same local zero conditions as the original experiment. Apply [the common passage argument, equation (1)](finite-realizations-in-five-dimensions.md) to these two experiments. That proof requires only the common space of dimension at most five and the unbounded passage. It gives (6), including the signs of the directions.

To determine the point directly from the measured complex data, minimize over $z\in\mathbb R^n$ the quadratic function
$$
       J(z)=\sum_{d\in P}\int_{S^{n-1}}
           \left|\nabla_{S^{n-1}}\left(e^{ik(\theta-d)\cdot z}
                                     F_d(\theta)\right)\right|^2
           \,dS(\theta) .                                          \tag{7}
$$
Here the gradient is in the observation variable on the unit sphere. The quadratic part evaluated at $v\ne0$ is
$$
         k^2\sum_{d\in P}\int_{S^{n-1}}
                |F_d(\theta)|^2\big(|v|^2-(\theta\cdot v)^2\big)\,dS(\theta)>0
$$
since each pattern is nonzero on an open set. Thus $J$ has a unique minimizer $z_*$. By (6),
$$
     e^{ik(\theta-Q^Td)\cdot z}F_{Q^Td}(\theta)
           =e^{ik(Q\theta-d)\cdot (Qz+t)}F_d(Q\theta).
$$
Orthogonal invariance of the integral and the permutation of $P$ give $J(z)=J(gz)$, so $gz_*=z_*$. In the plane an orthogonal map preserving two nonopposite distinct unit vectors either fixes both or swaps them, giving precisely the listed possibilities after centering. For opposite directions it preserves their line and its perpendicular. This proves the theorem.

**What worked.** Dependence among translations of two patterns forces many copies of a single directed difference. At small dimension even a single rigid correspondence must act on the two measured patterns themselves. The strictly convex quadratic (7) then fixes the center of every such correspondence.

**Where this stops.** The passages in the aligned exteriors have to be checked. Connectivity of each individual exterior alone does not guarantee them. The tests concern repeated geometry. They leave a single nonsymmetric nested replacement without a second copy untreated.

[Checks](check_repeated_regions.py) verify finite coefficient ranks, including examples attaining the algebraic bound, and the center and sign convention in (6)–(7).
