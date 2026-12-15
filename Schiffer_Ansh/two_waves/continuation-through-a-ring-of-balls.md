# Comparing two arrays of balls even when they enclose the gap

Let $n\ge2$, $k>0$. Take fixed sound-soft solids $K\Subset W$ with connected open gap $C=\operatorname{int}(W)\setminus K$. Take $h$ to be the real Dirichlet multiplicity at $k^2$ on $C$. Obstacles are bounded with $C^2$ boundaries and connected exteriors. Use closed solids when taking unions. An array $A$ is a finite collection of closed balls $D_i=\overline B(c_i,a_i)$, disjoint from one another and from $W$. We also use $A$ for their union. A match $(A,P)$ means that for each of two distinct prescribed incident directions in $P$, the full complex far fields of
$$
                          K\cup A,\qquad W\cup A
$$
agree. The two directions can be opposite. Compare two proposed matches $(A,P),(B,Q)$, allowing arbitrary intersections between the arrays.

For each array separately start with $r_i^{(0)}=a_i$ and iterate
$$
 r_i^{(m+1)}=
 \frac{a_i^2}{\min\left\{\operatorname{dist}(c_i,K),
                  \min_{j\ne i}(|c_i-c_j|-r_j^{(m)})\right\}} ,
 \qquad r_i=\lim_{m\to\infty}r_i^{(m)}.                                      \tag{1}
$$
An empty minimum is infinite. Write $A_*$ and $B_*$ for the unions of the balls of radii $r_i$ at their respective centers.

## 1. Conclusions for two prescribed waves

Assume $h\le7$ and
$$
                       \mathbb R^n\setminus(A_*\cup B_*)
                          \text{ is connected}.                              \tag{2}
$$
In $n\ge3$ this is automatic. The next section gives planar tests on each array separately. In particular (2) can hold when $A\cup B$ blocks every path from $C$ to infinity.

**Theorem.** The two pairs of directions have a direction in common. Some nonzero complex mixture of their common waves gives the same total field for $K\cup A$ and $K\cup B$ on $C$ and near infinity. If $h\le5$, then $P=Q$ and this holds for each wave separately. In addition the following restrictions on the arrays hold.

1. Every reduced ball of $A_*$ meets a reduced ball of $B_*$, and conversely.
2. If a ball $D_i$ of $A$ is not contained in $B$, every connected component of its open interior outside $B$ has volume strictly greater than
$$
                     2v_k=2\omega_n (j_{n/2-1,1}/k)^n ,                     \tag{3}
$$
where $\omega_n$ is the volume of the unit ball and $j_{\nu,1}$ the first positive zero of $J_\nu$. The same holds with the two arrays exchanged. Thus if each ball in the two arrays has volume at most $2v_k$, then $A=B$, with no bound on the sum of the volumes or the number of balls.
3. There is a different test for large balls. If both arrays consist of balls of the same prescribed radius $a$ and $r_i\le a/\lambda$ in both, where $\lambda>2$, they coincide provided
$$
             (ka)^2+\frac{\max\{0,(n-1)(3-n)\}}{4(1-2/\lambda)^2}
                          \ \le\ \frac{\pi^2\lambda^2}{4}.                    \tag{4}
$$
In particular $ka$ can be arbitrarily large if the separations increase accordingly.

**A test of one proposed counterexample.** Let $g$ preserve $K,W$ separately. Apply the theorem to $B=gA$, $Q=gP$, using the orthogonal part on directions. If $gP$ misses $P$, the proposed match is impossible under (2) alone. For instance a common central symmetry rules out every nonopposite pair. A planar rotation of order at least four rules out every pair if (2) holds for each power. Indeed, for a two-point set to intersect a rotated copy, the rotation angle has to be zero or one of the two signed angles between the directions.

Under either size test for equality of arrays, $gA=A$ is necessary as well. Then all the direction and symmetry conclusions of [the small auxiliary set theorem](one-possible-small-auxiliary-set.md) hold if applied to a group for which these tests hold. For example a reflection exchanging the directions requires two even and two odd eigenfunctions in the gap. Unlike a total perimeter bound these tests allow arbitrarily many components at fixed positive radius.

## 2. Tests of separation

A sufficient condition in the plane is that within each array
$$
                          |c_i-c_j|\ge 2(r_i+r_j)\quad(i\ne j).              \tag{5}
$$
An upper bound in place of any $r_i$ works too. In particular the following explicit conditions imply $r_i\le a_i/\lambda$ for $\lambda>1$:
$$
  \operatorname{dist}(c_i,K)\ge\lambda a_i,\qquad
  |c_i-c_j|\ge\lambda\max(a_i,a_j)+\lambda^{-1}\min(a_i,a_j).                \tag{6}
$$
For $\lambda\ge\sqrt3$ they also imply (5), since $(\lambda^2-2)\max(a_i,a_j)\ge\min(a_i,a_j)$. For equal radii the threshold in (6) at $\lambda=\sqrt3$ is just a center separation of $4a/\sqrt3$, or a gap of about $0.310a$.

Indeed (1) decreases by monotonicity, starting with a strict decrease. The right side is a contraction on $\prod_i[0,a_i]$ in the maximum norm. A contraction factor is the maximum of $a_i^2/(|c_i-c_j|-a_j)^2<1$ over distinct indices, or zero if none. Use the maximum of the reciprocal terms in each row. The proposed upper bounds $a_i/\lambda$ are mapped below themselves by (6), so iteration from them has the same limit and proves the bound.

For (5), color the two reduced arrays red and blue, and join intersecting closed balls. A cycle would alternate. For each three successive centers $x_{j-1},x_j,x_{j+1}$ of radii $s_{j-1},s_j,s_{j+1}$ on a simple cycle,
$$
    2(s_{j-1}+s_{j+1})\le |x_{j-1}-x_{j+1}|
                          \le s_{j-1}+2s_j+s_{j+1}.
$$
Summing over the cycle forces equality everywhere. Consecutive edges must then continue straight in the same direction at every vertex, impossible. A finite family with this acyclic intersection graph has connected complement. Induct by removing a leaf. A path avoiding the remaining balls can be diverted around the leaf on a slightly larger concentric sphere. Only one other ball can meet that sphere if the enlargement is small, and the complement of one closed cap is connected. If the leaf is contained in the other ball it imposes no restriction. In dimension at least three, (2) holds without (5) by [the convex union argument, Section 2](directions-across-convex-arrangements.md).

For a concrete planar example take an odd $N\ge7$ and $2N$ equally spaced centers on a circle with neighboring chord $8a/5$. Give alternate centers to each array, so the second is the half-turn of the first. Within either array the nearest chord is $(16a/5)\cos(\pi/(2N))>3a$. Put $K,W$ near the center, far enough from the balls for (6) with $\lambda=2$. The original balls cover the entire polygonal circuit, but the reduced arrays allow passage. This is an example of the geometry only. For a test with a fixed bounded central pair one can take $N$ arbitrarily large.

## 3. Why the fields extend

Here is an elementary full-annulus version of [radial continuation for balls](../scratchpad/hard-ball-arrays.md). Suppose a Helmholtz field is given in $a<|x-c|<b$ with trace zero at $a$. It extends as a single-valued Helmholtz field to
$$
                              a^2/b<|x-c|<b .                               \tag{7}
$$
Indeed, put $s=\log(|x-c|/a)$, $\nu=(n-2)/2$ and expand in orthonormal spherical harmonics. Multiplication of a radial coefficient of degree $\ell$ by $e^{\nu s}$ gives a multiple of $f$ satisfying
$$
         f''=(M^2-k^2a^2 e^{2s})f,\qquad
             M=\ell+\nu,\qquad f(0)=0,\quad f'(0)=1 .
$$
For $0<S<\log(b/a)$ and large $M$,
$$
     f(s)=\frac{\sinh Ms}{M}
       -\int_0^s\frac{\sinh M(s-t)}{M} k^2 a^2 e^{2t} f(t)\,dt .
$$
On $[-S,S]$ the integral operator in the norm $\sup e^{-M|s|}|f(s)|$ is $O_S(1/M)$, using the segment between zero and $s$ in either direction. Thus the norm of $f$ is $O_S(1/M)$ and the correction to the first term has norm $O_S(1/M^2)$. In particular $|f(S)|\ge e^{MS}/(4M)$ for sufficiently large $M$. The ratio $|f(s)/f(S)|$ is bounded by $C_S e^{-M(S-|s|)}$. The square summability of the coefficients at $S$ now gives local $L^2$ convergence on $|s|<S$, with the finitely many low modes continued directly by the differential equation. The limit solves Helmholtz distributionally and so is analytic. Varying $S$ proves (7).

At each step of (1) the exterior annulus needed in (7) is available by the previous step. The added regions are within disjoint original balls and agree with the previous field by continuation. The exterior of the limiting balls and $K$ is exhausted by these domains. In particular all continuations are single valued and still have the original incident and scattered fields at infinity.

## 4. Comparing the two continued fields

Removing $K$ from the connected exterior in (2) leaves passages from $C$ to infinity by smooth collar detours. As in [Section 1 of the real intersection argument](one-possible-small-auxiliary-set.md), each experiment gives four independent real and imaginary parts in the same $h$-dimensional space on $C$. Thus a space of real relations of dimension at least $8-h$ has the form
$$
                   \Re U_{K\cup A}(p)=\Re U_{K\cup B}(q)\quad\text{on }C,    \tag{8}
$$
where $p,q$ are complex mixtures of their respective incident pairs. Here $U$ denotes the total field, linear in the incident field.

By Section 3 these identities continue through the exterior in (2) with $K$ removed. At infinity $\Re(p-q)$ must decay, hence vanish by averaging squares. A purely imaginary outgoing difference is also incoming and therefore zero by Rellich's lemma. The difference of the complex totals is $p-q$ throughout this connected domain. In particular it vanishes on $\partial W$. The real sum $-i(p-q)$ contains at most four signed plane waves. It must vanish by [the closed wall lemma, Section 3](simultaneous-frequency-and-wave-changes.md). Hence $p=q$ and the corresponding complex fields agree. The relations are closed under multiplication of the coefficients by $i$. At $h\le5$ the real dimension is at least three, hence at least four, which identifies the whole pair and both fields individually.

Fix any nonzero common input from (8). Its total field has independent real and imaginary parts on every open part of the physical fluid, by the four-field independence above and continuation. If one reduced ball of $A_*$ misses all of $B_*$, the second field is regular on a neighborhood of that ball. Equality outside both sets glues this field to the first one across the missing ball. Consequently the first field extends through the entire original ball and vanishes on its sphere. Such a field is a finite sum of regular spherical modes. Indeed the Dirichlet eigenspace of a ball is finite dimensional and each nonzero angular projection supplies a member, so only finitely many orthogonal projections can occur. Their regular radial factors are constant multiples of $r^{-\nu}J_{\ell+\nu}(kr)$ and extend with the harmonics to all space. They decay at real infinity by the fixed-order [Bessel asymptotic](https://dlmf.nist.gov/10.17.E3). Continuation would give decay of the first total in its physical exterior, impossible for a nonzero finite sum of plane waves plus a decaying field. This proves assertion 1.

Let $H$ be a component of $\operatorname{int} D_i\setminus B$. The second physical total vanishes on $\partial H$. On $\partial B$ this is its own wall condition. On $\partial D_i$ outside $B$ take the common continued value in (8), which is zero by the first wall condition. Thus the real and imaginary parts belong to $H^1_0(H)$ by truncation away from zero. Their independence and the sign-domain argument in [Section 1 of the volume proof](one-possible-small-auxiliary-set.md) give (3). In brief $k^2$ is above the simple first eigenvalue, and each sign of a real eigenfunction requires at least $v_k$ by Faber–Krahn. Equality would put the connected open $H$ in two closed balls with disjoint interiors and with both interiors met, which is impossible. Apply this argument in both directions to get assertion 2.

Finally, for equal radii, assertion 1 provides a ball of $B$ whose center is within $2a/\lambda$ of $c_i$. Consequently $H$ lies in the shell $a(1-2/\lambda)<|x-c_i|<a$. On this shell substituting $v=r^{(n-1)/2}u$ in the radial energy gives the one-dimensional derivative energy plus $(n-1)(n-3)|v|^2/(4r^2)$ integrated in $dr$ and angle. The angular energy is nonnegative. The interval Dirichlet inequality thus bounds the first shell eigenvalue below by
$$
                 \frac{\pi^2\lambda^2}{4a^2}
                    -\frac{\max\{0,(n-1)(3-n)\}}{4a^2(1-2/\lambda)^2}.
$$
By (4) this is at least $k^2$, whereas $\lambda_1(H)<k^2$. Domain monotonicity rules out every such $H$ in either direction. The closed arrays coincide.

**What worked.** Each reflection uses the space made available by earlier reflections. Agreement after continuation forces large enough regions of disagreement inside individual balls, even if the original joint exterior has bounded components. For congruent balls the meeting of the smaller balls confines those regions to thin shells.

**Where this stops.** A cycle of intersecting reduced disks can still block the planar comparison. At large radii without enough separation the shell bound also leaves room for eigenfunctions. Nothing here establishes two-wave uniqueness for arbitrary walls.

[Checks](check_ring_of_balls.py) treat the geometric iteration, the enclosed polygon, the threshold and the shell estimate.
