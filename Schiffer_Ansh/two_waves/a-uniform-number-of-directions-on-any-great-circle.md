# A uniform number of directions on any great circle

Let $n\ge3$. Use sound-soft obstacles with $C^2$ boundary and connected exterior. Allow disconnected material. Scale lengths by the fixed wavenumber $k$ so that $k=1$. Let $K$ be a known bounded connected Lipschitz open set with connected exterior. Only the true obstacle must lie in $\overline K$. We impose no conditions on the size, location or component count of a competitor. We always compare the full complex far fields. No smallness condition on these data is used.

**Theorem 1.** There is a finite $N=N(K,n)$ such that **any** $N$ distinct incident directions on any one great circle determine every admissible obstacle in $\overline K$ against all admissible competitors. The directions are chosen before the measurements. They can all lie in an arbitrarily short arc. More generally, the directions can belong to any one affine hyperplane in $\mathbb R^n$ intersected with the unit sphere.

In particular one may take $K$ to be a ball at any prescribed value of $kR$. The number is uniform over the true obstacles, the competitors, the hyperplanes and the direction sets. We do not obtain a numerical value of $N$.

Here is a more precise form. Count Dirichlet eigenvalues with multiplicity and put
$$
 q=\max(1,\#\{j:\lambda_j(K)\le 1\}),\qquad m=2q-1 .
$$
If distinct obstacles as above match at $m$ distinct directions in a common affine hyperplane, there is a uniform upper bound on the **total** number of matching directions of this pair on the entire sphere. This implies the stated theorem by taking $N$ larger than that bound and at least $m$. In physical coordinates compare the eigenvalues with $k^2$.

**Theorem 2.** If $\lambda_3(K)>1$, two arbitrary distinct matching directions already force every competitor into a fixed ball depending only on $K,n$. The bound is uniform also for directions approaching one another or opposition. If $\lambda_2(K)>1$, this enclosure holds for just one matching direction. These are enclosure conclusions. They do not rule out a second obstacle inside the ball.

We will use a complex combination selected for estimates only. Knowledge that two obstacles match for all the prescribed directions implies the required equality for every such combination by linearity.

## 1. Selecting a controlled complex field

Let $\mathcal V$ be any complex $q$-dimensional space of entire Helmholtz solutions. Denote the incident by $P$, its outgoing correction by $w(P)$ and the corresponding far field by $F(P)$ for an arbitrary true obstacle in $\overline K$. Fix a ball $B_M$ as in [the lemma on positive parts](one-more-eigenvalue-from-the-two-signs.md#1-a-bound-on-one-sign). For some nonzero $P\in\mathcal V$ we have
$$
       |w(P)(x)|+|\nabla w(P)(x)|
        \le C\|P\|_{L^2(B_{M+2})}|x|^{-(n-1)/2},\qquad |x|\ge2M . \tag{1}
$$
The constant depends only on the fixed enclosure, dimension and choice of $M$. In dimension three we have in addition
$$
 \left|\nabla w(P)(x)-i\frac{x}{|x|}w(P)(x)\right|
                      \le C\|P\|_{L^2(B_{M+2})}|x|^{-2}.           \tag{2}
$$

**Proof.** Give $\mathcal V$ the Hermitian norm
$$
           \|P\|_*^2=\|P\|_{L^2(B_{M+2})}^2+\|F(P)\|_2^2.
$$
Use real singular values in decreasing order for the map on the underlying $2q$ real dimensions
$$
         P\longmapsto\Re(P+w(P))\big|_{\{M-3<|x|<M-2\}}
$$
with range norm $L^2$. Its $q$-th singular value is bounded uniformly. Otherwise take the first $q$ real right singular vectors in a sequence with that singular value tending to infinity. On their real unit sphere the associated real incidents have uniform bounds on $B_{M+1}$ by interior estimates, and the far-field norms are at most one. The incoming subtraction in [Section 2 of the same proof](one-more-eigenvalue-from-the-two-signs.md#2-controlling-the-regions-of-disagreement) gives the decomposition required in the positive part lemma with $r=q$. Only bounds inside $B_{M+1}$ for the incident are needed here: the proof uses spherical means on $M-4<|x|<M$, propagation inside $B_M$, and the outgoing representation for the correction at the outer sphere. Alternatively in all applications below the whole incident family is locally bounded by the finite sum estimate in Section 2. The lemma gives a unit vector with bounded annulus norm, a contradiction.

Thus on a real subspace $W$ of dimension $q+1$ the map has norm at most a uniform constant. Since $W\cap iW$ has real dimension at least two, choose $P$ in this intersection with $\|P\|_*=1$. The real and imaginary parts of its total field are bounded on the annulus in $L^2$ by applying the bound to $P$ and $iP$. Interior estimates give bounded smooth Cauchy data of the complex outgoing correction on a fixed sphere strictly there.

For all such choices the incident norm on $B_{M+2}$ stays bounded below. Otherwise along a sequence the incident tends smoothly to zero near that sphere and the far-field norm tends to one. But the imaginary part of the integrated flux $\int\overline{(P+w)}\,\partial_\nu(P+w)$ is zero on the sphere by Green's identity and the sound-soft condition. Subtracting the incident terms gives $\Im\int\bar w\,\partial_\nu w\to0$, whereas this equals $\|F(P)\|_2^2$ by radiation, using the far field as the coefficient of $e^{i|x|}|x|^{-(n-1)/2}$. This contradiction gives the lower bound. The outgoing representation on the sphere and the decay of its kernel now give (1). For (2) differentiate the three-dimensional kernel $e^{i|x-y|}/(4\pi|x-y|)$. After subtracting $ix/|x|$ times the kernel one gains a power of $|x|$ also for the source normal derivative, since $y$ remains on a fixed sphere. $\square$

## 2. Translating the incident space

Consider a span of $m$ different plane waves, with $m$ fixed. We need two facts uniform in their directions, with no separation assumption.

First, any such sums normalized to unit $L^2$ norm on $B_1$ form a precompact family for smooth convergence on compact sets. Every limit is a nonzero entire Helmholtz solution. Here is a proof that allows the coefficients themselves to diverge. In each coordinate $x_l$ a sum satisfies the ordinary differential equation
$$
                 \prod_{a=1}^m(\partial_l-i d_{a,l})P=0 .
$$
On an interval around zero use the $m$ solutions whose initial derivative vectors of orders zero through $m-1$ are the coordinate vectors. These depend continuously with every fixed derivative on the frequencies, including coincidences, by the companion matrix exponential. Products of the one-variable bases in the $n$ coordinates span all the sums, since each exponential factors. They remain linearly independent on a fixed small cube about zero inside $B_1$ by the mixed initial derivatives. The Gram matrices on that cube therefore have uniform positive lower bounds by compactness. Unit norm on the ball bounds all coefficients in these product bases. Taking subsequences proves the assertion. In particular the norm on $B_{M+2}$ is bounded by a uniform multiple of the norm on $B_1$.

Second, on the span with the $L^2(B_1)$ norm let $T_y P(x)=P(x+y)$. This is an invertible complex linear map of the span into itself. Inversion of the translation is implemented by the antiunitary $JP(x)=\overline{P(-x)}$:
$$
                          JT_yJ=T_{-y}=T_y^{-1}.
$$
Indeed $J$ preserves each plane wave. Singular values of $T_y$ thus occur in reciprocal pairs, including multiplicities. The span has dimension $m$ by independence of exponentials (restrict to a line separating the frequencies). For $m=2q-1$ there is a complex $q$-dimensional subspace $\mathcal V_y$ on which
$$
                     \|P\|_{L^2(B_1(y))}\ge\|P\|_{L^2(B_1)} .       \tag{3}
$$
Use the top $q$ right singular vectors. This choice depends on the test location, and uses the same $m$ patterns at every location.

## 3. Proof of Theorem 1

Let $G$ be the unbounded common exterior of a matching pair and $Q_y$ the closed unit cube about $y$ with sides parallel to the axes. We claim
$$
                   |Q_y\setminus G|\to0\quad (|y|\to\infty)        \tag{4}
$$
uniformly over all such pairs and $m$ directions in a common affine hyperplane. For $|y|$ large choose $P\in\mathcal V_y$ by Section 1, normalized so that $\|P\|_{L^2(B_1(y))}=1$. Equations (1) and (3) and the first fact of Section 2 give $|w(P)(x)|\le C|x|^{-(n-1)/2}$ for $|x|\ge 2M$.

Let $v$ be a unit normal to the affine hyperplane of the directions. All $d_a\cdot v$ have a common value, so $|P|$ is constant on each line parallel to $v$. From each $x\in Q_y\setminus G$ take the ray parallel to $v$ with sign making its radius nondecreasing. It misses the true obstacle. Therefore it must meet the closed competitor, since otherwise $x\in G$. At the last contact $x'$ with that competitor, $P+w(P)$ vanishes by equality in $G$ and continuity. Thus
$$
             |P(x)|=|P(x')|\le C(|y|-\sqrt n)^{-(n-1)/2}.
$$
If (4) fails, translate the cubes in a failing sequence to zero. The translated incidents have unit norm on $B_1$ and converge after extraction to a nonzero analytic function by Section 2. Its zero set has measure zero. Uniform convergence on the fixed cube contradicts a positive lower bound for the measure of the indicated sublevel sets. This proves (4).

For distinct obstacles take a nonempty component $\Omega$ of the true exterior minus $\overline G$ or the competing exterior minus $\overline G$. It is bounded. On this same $\Omega$ the total fields of its owner corresponding to **all** matching directions give complex Dirichlet eigenfunctions at one. At native boundary points the zero condition is immediate. At any remaining boundary point one approaches from $G$ where the two fields agree, so the other obstacle gives the zero condition. Continuity and truncation of real and imaginary parts give membership in $H^1_0(\Omega)$ even for irregular $\Omega$. Any finite subfamily is independent since a linear relation continues to the owner's connected exterior, where the corresponding incident sum would decay. A finite sum of distinct plane waves cannot decay unless all coefficients are zero, by averaging its squared modulus along a line separating the frequencies.

All unit $L^2$ eigenfunctions obtained on all possible $\Omega$, extended by zero, lie in a **single precompact subset of $L^2(\mathbb R^n)$**. In fact each has squared $H^1$ norm two. On each unit cube
$$
             \int_{Q_y}|f|^2\le C_n |Q_y\setminus G|^{2/n}
                                     \int_{Q_y}(|f|^2+|\nabla f|^2)
$$
by Hölder and Sobolev since $\Omega$ misses $G$. Summing over a tiling outside a large ball gives uniformly small tails by (4). Local compactness proves the assertion. A precompact set admits only boundedly many points at pairwise distance $\sqrt2$, by a finite cover with balls of radius $1/2$. Orthonormalizing any finite family on one $\Omega$ preserves the eigenvalue and hence these bounds. This gives the claimed uniform count and proves Theorem 1.

## 4. Proof of Theorem 2

If $\lambda_2(K)>1$, take the incident to be a single plane wave in (1). At a farthest competitor point outside $B_{2M}$ the total field vanishes, which is impossible for large radius by (1). Suppose therefore $q=2$. Write
$$
        c=(d_1+d_2)/2,\qquad \tau=|d_2-d_1|/2,\qquad
        e=(d_2-d_1)/(2\tau).
$$
Select the field from Section 1 in the span of the two waves and write
$$
 P(x)=e^{ic\cdot x}h(e\cdot x),\qquad
 h(t)=A\cos(\tau t)+B\sin(\tau t)/\tau,\qquad |A|^2+|B|^2=1 .
$$
The incident norm in (1) is bounded uniformly by this normalization. Suppose there is a sequence of farthest competitor points $x_0$ with $R=|x_0|\to\infty$. Write $t_0=e\cdot x_0$. At these points $|h(t_0)|\le C/R$ by (1). The exact backwards translation of $(h(t),h'(t))$ to $(A,B)$ gives
$$
  1\le 2|h(t)|+\big(1+\min(|t|,1/\tau)\big)|h'(t)| .                \tag{5}
$$
This follows from the columns of the inverse matrix with first row $(\cos(\tau t),-\sin(\tau t)/\tau)$ and second row $(\tau\sin(\tau t),\cos(\tau t))$.

We record the support argument. Take any unit $v\perp e$ and fixed $L>0$. We will choose them so that the region
$$
           v\cdot x\ge v\cdot x_0,\qquad |e\cdot x-t_0|\le L          \tag{6}
$$
has $|x|\ge\alpha R$ with fixed $\alpha>0$. If
$$
           |h(t_0\pm L)|>C/(\alpha R)                               \tag{7}
$$
at both endpoints, neither endpoint section of (6) meets the competitor. Indeed a last contact along $v$ would contradict (1), enlarging $C$ if necessary. Maximize $v\cdot x$ over the closed competitor in the strip $|e\cdot x-t_0|\le L$. The maximizing point belongs to (6), lies strictly between its end sections and is exposed along $v$. Its small local exterior side meets $G$ and is connected in a boundary chart, far from the true obstacle. The total field therefore vanishes along this wall near the point. The vector $e$ is tangent. Applying (1) to the value and derivative at this point gives, with $t=e\cdot x$,
$$
                    |h(t)|+|h'(t)|\le C'/(\alpha R) .               \tag{8}
$$

Pass to a subsequence with $|t_0|/R$ convergent and $\tau$ convergent. If $|t_0|/R\to0$, choose $v$ in the direction of the projection of $x_0$ onto $e^\perp$. With $L=1$ we can take $\alpha=1/2$. By (5) we have $R|h'(t_0)|\to\infty$. Translation of $h$ to $t_0\pm1$ gives (7) since $\sin(\tau)/\tau\ge\sin(1)$. Now (8) contradicts (5) at $t$.

Otherwise take $\alpha>0$ with $|t_0|\ge2\alpha R$. Then (6) implies $|x|\ge\alpha R$ for any fixed $L$ and all large indices. Choose $v$ perpendicular to **both** $e$ and $c$, possible in $n\ge3$. If $\tau$ has positive limit, (5) bounds $|h'(t_0)|$ below by a positive constant. Again $L=1$ gives (7), then (8) contradicts (5).

Finally let $\tau\to0$. By (5) we have $|h'(t_0)|\ge1/(3R)$ eventually. Choose a fixed $L$ so large that $L/6-C>C/\alpha$. Since $\sin(\tau L)/\tau\ge L/2$ eventually, translation to $t_0\pm L$ gives (7). At the maximizing point (8) is impossible in dimensions $n>3$ because (1) improves its right hand side to $O(R^{-(n-1)/2})$, while (5) requires $|h'(t)|\ge1/(3R)$ using $|t|\le R$.

In dimension three the latter lower bound still holds. At the maximizing point set $\theta=x/|x|$. Use the tangential derivative in direction $e$, the value $w=-P$ and (2). They imply
$$
                h'(t)-i(e\cdot\theta)h(t)=O(R^{-2}).
$$
Hence $|h(t)|\ge1/(4R)$ eventually. The direction $\hat c=c/|c|$ is also tangent since $\hat c\perp v$. Its derivative gives
$$
                    (|c|-\hat c\cdot\theta)h(t)=O(R^{-2}).
$$
Thus $\hat c\cdot\theta\to1$ since $|c|\to1$. But $|e\cdot\theta|\ge\alpha$ by the strip and $|x|\le R$, contradicting $\hat c\perp e$. This proves the uniform enclosure.

**What worked.** Selecting a complex combination uses the real bound on one sign twice, with multiplication by $i$ linking the two applications. Translation on a fixed finite plane-wave span retains at least half of its dimensions without loss in the local norm. In the last three-dimensional case the tangential derivative in a second direction supplies the extra power of the distance that the amplitude estimate lacks.

**What remains.** The packing bound in Theorem 1 gives no small numerical value for $N$. Theorem 2 controls the extent of the competitor but does not give uniqueness inside the resulting ball. These arguments have not shown that $N=2$ or constructed two distinct obstacles with both complete patterns equal.

[Checks](check_great_circle_count.py) test the translation matrices, real dimension calculation, direction geometry and three-dimensional outgoing derivative. The uniform estimates and compactness use the proofs above.
