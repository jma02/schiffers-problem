# Two prescribed waves when the first pattern has a rotation of even order

Fix $n\ge3$, $k>0$ and two prescribed nonparallel incident directions $d_1,d_2$. Work in coordinates centered at a point $c$, in which the measured patterns are

$$
              F_D(\hat x,d)=e^{ik(\hat x-d)\cdot c}u_D^\infty(\hat x,d).
$$

Let $Q$ rotate a two-plane perpendicular to $d_1$ through $2\pi/N$, fixing its orthogonal complement. Require that the projection of $d_2$ onto that plane be nonzero. The sound-soft obstacles have $C^2$ boundaries, connected exteriors and lie in the ball of radius $R$ about the center. Their material may be disconnected. As in the [odd-order proof](odd-rotations-of-the-first-pattern.md), one can also obtain an enclosure of all candidates from the first pattern alone.

Suppose the first pattern satisfies

$$
                  F_D(Q\hat x,d_1)=F_D(\hat x,d_1)
                         \qquad(\hat x\in S^{n-1}).
\tag{1}
$$

Let $\nu=(n-2)/2$, and let $j_{\alpha,q}$ be the $q$-th positive zero of $J_\alpha$. Define

$$
    A=\sum_{l=0}^\infty {l+n-3\choose n-3}
                \#\{q\ge1:j_{\nu+l,q}<kR\},
              \qquad B=\lfloor A/3\rfloor .
\tag{2}
$$

**Theorem.** Suppose $2^{B+1}$ divides $N$, and

$$
           M=N/2^{B+1}\ge2,\qquad kR\le j_{\nu+M/2,1}.
\tag{3}
$$

Every candidate with this first pattern is invariant under $T=Q^{2^B}$, of order $2M$. The two prescribed patterns determine the obstacle uniquely. In fact it suffices at the second direction to know the single function

$$
               \frac1{2M}\sum_{h=0}^{2M-1}(-1)^h F_D(T^h\hat x,d_2).
\tag{4}
$$

The assertion concerns an inherited subgroup. It does not require that the candidate have the full order $N$.

**Corollary for arbitrary orders.** A simple sufficient condition for uniqueness from the two patterns, with no divisibility requirement, is

$$
                          N\ge 2^{B+1}\max(2,2kR).
\tag{5}
$$

Indeed, if $2^{B+1}$ divides $N$, use (3) and $j_{\nu+M/2,1}\ge M/2$. Otherwise the odd part of $N$ is at least $N/2^B$, hence at least three and at least $2kR$. Apply the [odd-order theorem](odd-rotations-of-the-first-pattern.md) to the corresponding power of $Q$. That theorem gives a much smaller threshold when the odd part is large.

**Example.** In three dimensions at $kR=10$, the numbers of radial zeros below $10$ for $l=0,\ldots,6$ are $3,2,2,1,1,1,0$. Thus $A=10$, $B=3$ and $N=192$ suffices by (3), with $M=12$. Order $256$ also works and has no nontrivial odd divisor. Every candidate in the first example inherits order $24$ and in the second inherits order $32$. The [check](check_even_rotations.py) starts at $J_{1/2}$ and computes signs of $J_{l+1/2}(10)$ by rational bounds from the alternating series after removing the positive leading factor. Successive orders have interlacing positive zeros, so the counts stay the same or decrease by one, distinguished by the signs. Indeed the first zero increases by the radial Rayleigh quotient, and Rolle's theorem applied to $x^{-\alpha}J_\alpha(x)$ and $x^{\alpha+1}J_{\alpha+1}(x)$ places exactly one zero of $J_{\alpha+1}$ between successive zeros of $J_\alpha$.

## 1. The common exterior of two consecutive rotations

Translate the center to zero. Use one candidate $D$, its exterior $E$ and first total field $u$. For $s=0,\ldots,B+1$ set

$$
 Q_s=Q^{2^s},\qquad M_s=N/2^s,\qquad
 H_s=\text{unbounded component of }\bigcap_{h=0}^{M_s-1}Q_s^h E.
$$

Each $H_s$ is invariant under $Q_s$ and lies in $H_{s+1}$ when the latter is defined. All contain the exterior of the ball. The rotated fields agree on $H_s$ by (1), rotation covariance, Rellich's lemma and unique continuation. In particular $u(Q_sx)=u(x)$ there.

We use the following facts, proved in Sections 1 and 2 of the [odd-order argument](odd-rotations-of-the-first-pattern.md). Their proofs do not use parity.

* In the unbounded common exterior of any two rotations, the two first total fields agree. A connected component of the nonzero set of one meeting this exterior lies entirely in it and is a component for both. The same holds for any finite collection. The fields vanish on every part of the common exterior boundary that is inside their domain.
* A bounded such nonzero component $C$ inside the ball satisfies $\lambda_1(C)<k^2$. The real and imaginary parts are independent Dirichlet eigenfunctions there and the first eigenvalue is simple. If $C\cap Q_s C$ were empty, every interval in its angular sections would have length at most $2\pi/M_s$, giving $\lambda_1(C)\ge j_{\nu+M_s/2,1}^2/R^2$. This contradicts (3), since $M_s\ge M$. These facts apply to every rotated candidate.

**Claim.** The unbounded common exterior $G$ of $D$ and $Q_sD$ equals $H_s$.

Indeed $H_s\subset G$. Take any nonzero component $C$ of $u$ meeting $G$. Both $C$ and $Q_s C$ are components of the nonzero set for the rotated candidate. If $C$ meets the exterior of the ball, it meets $H_s$ and is already contained in $H_s$. For a component missing $H_s$, we have $C\subset B_R$, so $C$ and $Q_s C$ cannot be disjoint. They must coincide. Then $C\subset Q_s^h E$ for all $h$. Thus every nonzero point of $G$ belongs to all the rotated exteriors.

Those points are dense in $G$ by unique continuation. Since each rotated exterior equals the interior of its closure and $G$ is open, $G$ lies in their intersection. It is connected and unbounded, so $G=H_s$ as claimed.

## 2. A failure of symmetry enlarges the common exterior

For $0\le s\le B$ we show

$$
                 Q_s D\ne D\quad\Longrightarrow\quad H_{s+1}\supsetneq H_s.
\tag{6}
$$

Suppose $H_{s+1}=H_s$. Number the rotations $Q_s^iD$ modulo $M_s\ge4$. The unbounded common exterior of any two at distance one or two is exactly $H_s$. For distance one this follows by rotating the claim of Section 1. For distance two rotate that claim at $s+1$, using $Q_s^2=Q_{s+1}$ and the assumed equality.

Cover $\partial H_s$ minimally by whole connected boundary components of these obstacles. The family is finite by compactness and the boundary charts. Each selected surface $\Gamma$ has a relatively open patch where $H_s$ occupies its exterior side. To see this, choose a point of $\partial H_s$ covered by no other selected surface. In a small chart the connected exterior side meets $H_s$ and contains no point of its boundary.

Say index $i$ owns $\Gamma$ when it is an entire boundary component of $Q_s^iD$. If it does not, its boundary meets the exposed patch in a relatively closed set with empty relative interior. Indeed a common open patch on this side would give equality of the entire components by the [boundary contact lemma in Section 2](../scratchpad/finitely-many.md). Its common-exterior hypothesis holds because $H_s$ lies in the unbounded common exterior of any two rotations.

Two indices missing $\Gamma$ cannot have cyclic distance one or two. Otherwise some point of that patch would be in both exteriors, since it avoids both boundaries and is approached from $H_s$. A small ball there would be in the unbounded common exterior of the pair, which is $H_s$, contradicting that the point is on $\partial H_s$. Thus at most $\lfloor M_s/3\rfloor$ indices miss each surface. In particular any two selected surfaces have a common owner and are disjoint if distinct.

Each selected surface meets $\partial H_s$ in a closed and relatively open subset by the same chart argument, so lies wholly in it. Their bounded insides form disjoint solids, since $H_s$ lies outside each and approaches every point of each surface. The complement of the closed solids is connected by detouring along exterior collars and is exactly $H_s$. Rotation by $Q_s$ permutes these solids.

If an index misses one of their boundaries $\Gamma$, its first field has a nonzero component $C$ immediately inside that solid, by choosing a point on the exposed patch in its fluid and moving a little inside. This component is confined there since it misses $H_s$ and is open. The solid cannot be fixed by $Q_s$, for then rotation of one owner would give all owners. Hence $Q_s C$ is in a disjoint solid, impossible by Section 1. Every selected boundary is consequently owned by every index. Then $H_s$ is open and relatively closed in every connected exterior, proving $D=Q_sD$. This establishes (6).

## 3. Three independent functions for each strict enlargement

Suppose $Q_B D\ne D$. Since $Q_B$ is a power of every preceding $Q_s$, (6) gives $B+1$ strict enlargements. Each contains an open set in $H_{s+1}\setminus\overline{H_s}$. Indeed $H_s$ equals the interior of its closure. This property passes from the smooth exteriors to a finite intersection, and then to an open connected component, since any ball in its closure lies in the intersection and meets that component.

Choose a point of that open set where $u\ne0$, and let $C_s$ be its connected component in $\{x\in E:u(x)\ne0\}$. The containment property of Section 1 gives

$$
               C_s\subset H_{s+1}\setminus\overline{H_s}
                           \subset B_R .
$$

These $B+1$ components are disjoint. On $H_{s+1}$ we have $u\circ Q_{s+1}=u$. It follows that $Q_{s+1}C_s$ is a nonzero component of the same field there. It meets $C_s$ by Section 1 and therefore equals $C_s$.

On each $C_s$ take the first Dirichlet eigenfunction (chosen positive and normalized in $L^2$), and the restrictions of $\Re u,\Im u$. The first is invariant under $Q_{s+1}$ by simplicity and positivity. The other two are invariant because they come from $H_{s+1}$. Their eigenvalue $k^2$ exceeds the first eigenvalue. Thus the three functions are independent. Extend them by zero to the ball. All belong to $H^1_0(B_R)$ and are invariant under $Q_{B+1}$. The resulting real space has dimension $3(B+1)$, and

$$
                  \int_{B_R}|\nabla f|^2\le k^2\int_{B_R}|f|^2
\tag{7}
$$

on this entire space, by eigenfunction orthogonality and disjointness of the components.

The projection onto ball Dirichlet eigenfunctions with eigenvalue **strictly below** $k^2$ is injective there. A nonzero vector in its kernel would have to give equality in (7) and be a ball eigenfunction at $k^2$. But it vanishes on the open obstacle $D$. Unique continuation excludes it.

Projection commutes with rotations. Among $Q_{B+1}$-invariant ball eigenfunctions the possible angular orders are multiples of $M$. Nonzero orders require spherical degree at least $M$, and hence eigenvalue at least $j_{\nu+M,1}^2/R^2>k^2$ by (3). Thus only the functions invariant under *all* rotations of the two-plane enter the projection.

Their dimension below $k^2$ is precisely $A$ in (2). Indeed a homogeneous harmonic polynomial of degree $l$ with this invariance is of the form

$$
     \sum_{b=0}^{\lfloor l/2\rfloor}\rho^{2b}P_{l-2b}(y),
     \qquad \rho^2=x_1^2+x_2^2,\qquad y=(x_3,\ldots,x_n),
$$

with $P_j$ homogeneous of degree $j$. Harmonicity determines the lower terms by $4(b+1)^2P_{l-2b-2}=-\Delta_yP_{l-2b}$. The free polynomial $P_l$ in $n-2$ variables has dimension $\binom{l+n-3}{n-3}$. For each such spherical harmonic the radial eigenvalues are $j_{\nu+l,q}^2/R^2$. This proves the count. Injectivity now requires $3(B+1)\le A$, contrary to (2). Hence every candidate is invariant under $T=Q_B$.

## 4. Testing the second pattern

Suppose two distinct candidates agree in (1) with the same first pattern and have identical measurements (4). Let $G$ be their unbounded common exterior. Choose one candidate whose exterior $E$ contains an open subset of the other solid, possible by regularity. Then $C=E\setminus\overline G$ is nonempty, bounded by the ball and invariant under $T$. With $U$ its total field at $d_2$, put

$$
                 V(x)=\frac1{2M}\sum_{h=0}^{2M-1}(-1)^h U(T^h x).
$$

This satisfies $V(Tx)=-V(x)$ and vanishes on the candidate's walls. Its incident term is a nonzero combination of distinct plane waves since $d_2$ has nonzero projection onto the rotating plane. Such a sum cannot decay at infinity, by averaging its squared modulus over growing balls. Thus $V$ is nonzero on $C$ by unique continuation in $E$.

The analogous field on the other candidate agrees with $V$ on $G$ by (4) and Rellich's lemma. Thus $V$ vanishes on $\partial G$ in $E$ as well. Its restriction belongs to $H^1_0(C)$ by the zero trace truncation argument of the odd-order proof, with Rayleigh quotient $k^2$. Extended by zero to the ball, it has only angular orders congruent to $M$ modulo $2M$. Consequently

$$
                    kR\ge j_{\nu+M,1}>j_{\nu+M/2,1},
$$

contradicting (3). This completes the proof. $\square$

**What worked.** When alternating indices can miss a wall, moving to the subgroup of even powers either preserves the obstacle or reveals more of the exterior. Disjoint regions revealed in this way cost three independent functions each in a space with the explicit bound (2). This bounds the number of times the symmetry order has to be halved.

**What remains.** This is a sufficient condition on the first pattern. It does not cover arbitrary patterns, two opposite directions, or dimension two. The exponential dependence on the count in (2) comes from successively halving the order. The argument gives no examples showing that such a loss is necessary.
