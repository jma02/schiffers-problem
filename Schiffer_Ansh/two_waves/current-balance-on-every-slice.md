# Current balance on every slice and repeated readings on a single line

Fix $k>0$ and two distinct prescribed incident directions $a,b$ in $\mathbb R^n$, $n\ge2$. They may be opposite. Let $D,D'$ be distinct bounded sound-soft obstacles with $C^2$ walls and connected exteriors. They may have multiple components. Assume that both full complex patterns agree. Let $E$ be the exterior of $D$, $G$ the unbounded common exterior, and $C$ any nonempty connected component of $E\setminus\overline G$. Write
$$
   f=(\Re U_a,\Im U_a,\Re U_b,\Im U_b)^T,\qquad
             j_{ij}=f_i\nabla f_j-f_j\nabla f_i\quad(i<j)
$$
using the total fields of $D$. These currents now have **all $n$ components**. Let $j$ be any real constant linear combination of them. All conclusions hold on interchanging the two obstacles and their fields. Conclusions using only $j_{12}$ require equality at the first wave alone.

## 1. Every hyperplane in any dimension

**Theorem 1.** For every unit normal $v$ and every real $s$,
$$
       \int_{C\cap\{x\cdot v=s\}} v\cdot j(x)\,dS(x)=0 .            \tag{1}
$$
Thus if $v\cdot j(x)$ is nonzero at one point of the chamber, it has the opposite sign somewhere in the chamber on the **same hyperplane** through that point. The opposing point need not belong to the same connected piece of the slice.

In particular suppose some $c>0$ satisfies
$$
                      v\cdot j(x)\ge c\qquad (|x|\gg1).
$$
Use the true obstacle alone to compute the compact set
$$
       I_{v,j}=\overline{\{v\cdot x:x\in E,\ v\cdot j(x)<0\}}
                         \ \subset\mathbb R .
$$
Then every chamber as above lies in
$$
                  \{x:\ v\cdot x\in\operatorname{int} I_{v,j}\}.    \tag{2}
$$
Keep any gaps in the projection. Taking its convex hull could weaken (2). There is no requirement that a point of the chamber have a nonzero current in (2). For example one can use $j_{12}$ for every $v$ with $v\cdot a>0$, since $j_{12}=k a+O(|x|^{-(n-1)/2})$. A choice of $n$ independent such normals already bounds the intersection. More generally one can use arbitrary real linear combinations of $j_{12},j_{34}$ whose limiting component in direction $v$ is positive.

**Proof.** The chamber is bounded since $G$ contains the exterior of a large ball. Its boundary points in $E$ lie on the other wall and the fields vanish there by agreement in $G$. They also vanish on the native boundary. The original gradients are bounded on bounded parts of the closed fluid by $C^1$ boundary regularity. Hence the extension of $\mathbf 1_C j$ by zero is continuous and compactly supported. It is divergence free in distributions, by testing the two Helmholtz equations against the other row times a smooth function and subtracting. This is valid since each real row in $C$ belongs to $H^1_0(C)$ by truncating away from the zero trace, as in the [disagreement region proof](two-prescribed-eigenspaces.md).

Use a smooth test function of $v\cdot x$ alone, inserting a cutoff equal to one near $\overline C$. The slice integral in (1) has distributional derivative zero. It is continuous by integration of the continuous zero extension over parallel translates of a fixed hyperplane. Its bounded support forces it to be zero everywhere. For (2), $v\cdot j$ is analytic in $E$ and nontrivial near infinity. Thus its nonzero points are dense in $C$, by connectedness of $E$. Their projections belong to $I_{v,j}$ by (1). The full projection of $C$ is open and contained in the closed set $I_{v,j}$, proving (2).

## 2. Two points giving the same six readings in the plane

Use $n=2$ and $J(u_1,u_2)=(-u_2,u_1)$. Extend the currents by zero in $D$ and let $\nabla S_{ij}=J j_{ij}$ on the plane as in [Section 4 of the determinant proof](fifteen-current-determinants.md). Write $\mathcal S$ for the vector of all six $C^1$ functions. They depend only on $D$ and the two waves, up to additive constants.

**Theorem 2.** There is a single vector $p_C\in\mathbb R^6$ such that **every ray** from **every point** of $C$ meets $\partial C$ at a point with
$$
                         \mathcal S=p_C,\qquad D\mathcal S=0.       \tag{3}
$$
More precisely the last point of $\overline C$ on that ray has these values. Thus for every $x\in C$ and every unit $w$ there are $t_-<0<t_+$ with $\mathcal S(x+t_-w)=\mathcal S(x+t_+w)=p_C$. In particular the two divided differences
$$
                \frac{\mathcal S(x+t_\pm w)-\mathcal S(x)}{t_\pm}
$$
have a convex combination equal to zero with strictly positive weights. This uses the same two points for all six entries, even if some entries have zero derivative along the line. The assertion uses neither a simple outer boundary assumption on $C$ nor a choice of arcs at a crossing.

**Proof.** For each of the six currents take the global stream of its zero extension from $C$, proved continuous and divergence free in Section 1. For existence, convolve the rotated field with smooth approximate identities. The resulting curl-free fields on the plane have primitives normalized to vanish at a fixed point outside a large disk. The gradients converge uniformly and the primitives converge locally uniformly by integration on segments. Thus the limiting primitive is $C^1$. It vanishes outside a large disk by connectedness there. Collect these streams as $\mathcal S_C$. On $C$ the gradient of $\mathcal S-\mathcal S_C$ is zero, so the difference is a constant $p_C$ throughout $C$ and by continuity on $\overline C$. On each ray from the last point of $\overline C$ out to infinity the gradient of $\mathcal S_C$ vanishes. Hence $\mathcal S_C$ is zero at that point. All original currents are zero there by the boundary values, proving (3). For the weights use $-t_-/(t_+-t_-)$ on the negative difference and $t_+/(t_+-t_-)$ on the positive one.

For instance, for any finite set $\mathcal W$ of unit ray directions and any point $x$ in a proposed chamber, the sets
$$
        \{\mathcal S(x+t w):t>0,\ D\mathcal S(x+t w)=0\},
                           \qquad w\in\mathcal W ,
$$
must have nonempty common intersection. The same intersection test can use several proposed points known to lie in the same chamber. The reading $p_C$ need not be the value at $x$.

## 3. Three distinct points on one line, including opposite waves

**Theorem 3.** Fix $v$ with $v\cdot a>0$, put $w=Jv$ and use the first stream $S=S_{12}$. For almost every point $x\in C$ the line $x+\mathbb R w$ contains

* another point in $C$ with the same $S$ and the opposite sign of $v\cdot j_{12}$, and
* a point in $G$ with the same $S$ and positive $v\cdot j_{12}$.

These points are distinct. In fact the signed count holds on **every** line parallel to $w$, outside a null set of scalar readings on that line. We also get the compact exclusion set
$$
 \begin{aligned}
        R(x)&=(v\cdot x,S(x)),\\
        K&=\{x:v\cdot j_{12}(x)\le0\},\\
        E\setminus\overline G&\ \subseteq\
                 E\cap\operatorname{int}\big(R^{-1}(R(K))\big) .  \tag{4}
 \end{aligned}
$$
Use the currents extended by zero in the material in this formula. The set $K$ is compact. The preimage in (4) is compact as well.

**Proof.** The proof of (1) also applies to any field $\eta(S) j_{12}$ with $\eta$ smooth. Indeed $\nabla S\cdot j_{12}=0$ and the extension from each chamber is divergence free. Testing against $C^1$ functions follows by approximation on the compact support. In coordinates $x=s v+t w$, the function $g(t)=S(s v+t w)$ has
$$
        g'(t)=v\cdot j_{12}(s v+t w)\longrightarrow k v\cdot a>0
                                  \quad (t\to\pm\infty).
$$
For each fixed $s$ and every smooth compactly supported $\eta$, (1) and the fundamental theorem of calculus on the full line give
$$
 \int_{\{t:s v+t w\in C\}}\eta(g(t))g'(t)\,dt=0,\qquad
 \int_{\mathbb R}\eta(g(t))g'(t)\,dt=\int_{\mathbb R}\eta(z)\,dz .   \tag{5}
$$
Integrating on the open intervals where $g'$ is strictly positive or strictly negative gives equality of the two counts in $C$ for almost every reading. The critical set does not contribute to these integrals. There are only countably many chambers and their integrals add absolutely on the preimage of a compact set because $g(t)$ tends to the two infinities. Points on the material or on the common exterior frontier have $g'=0$. Thus the signed count in $G$ is one for almost every reading.

The exceptional readings have null preimage where $g'\ne0$, by local inversion. The set of points with $v\cdot j_{12}=0$ in $E$ has area zero by analyticity. This proves the point assertion by slicing. For measurability, existence of any specified finite number of distinct preimages in an open spatial set with the specified strict signs is open in the parameters $(s,z)$ by the implicit function theorem.

Finally $S(x)=k Ja\cdot x+o(|x|)$ uniformly as $|x|\to\infty$, by integrating the gradient estimate from a large circle. Hence $R$ is proper since the linear part has determinant $k v\cdot a$. Almost every point of $C$ has its $R$ value attained where the derivative is strictly negative, by (5). The closed preimage $R^{-1}(R(K))$ contains the open $C$ by density. This gives (4) including all exceptional points. The signs in (5) are statements about a deterministic hypothesized chamber. No restriction to almost every incident direction is made.

The same proof works for a linear combination of the two same-wave streams whose asymptotic derivative along $w$ is positive, using the corresponding current in (4)–(5). Slightly more generally any current combination with $v\cdot j\ge c>0$ near infinity works. Its incident contribution is constant plus finitely many plane exponentials and the oscillatory terms have bounded stream primitives, as in [the determinant proof](fifteen-current-determinants.md). For opposite waves any additional zero-frequency terms are included in the constant. The linear part of the stream has positive slope along $w$, by averaging along that line.

## 4. Bounding the total volume using the reference obstacle alone

Write $\Omega=E\setminus\overline G$. We give two bounds for $|\Omega|$, the sum of the volumes of all the chambers on this side. They involve no field of $D'$. Use $r_+=\max(r,0)$.

**Theorem 4.** In every dimension, for $v\cdot a>0$ put $H_s=\{x:v\cdot x=s\}$. With $I$ running over the six pairs of indices, we have
$$
 |\Omega|\le \int_{\mathbb R}\inf_{\lambda\in\Lambda_v}
             \int_{E\cap H_s}
             \left(1-\sum_I\lambda_I v\cdot j_I(x)\right)_+
                    \,dS(x)\,ds,                                  \tag{6}
$$
where $\Lambda_v$ consists of rational six-tuples for which $\sum_I\lambda_I v\cdot j_I\ge 1+c$ near infinity for some $c>0$. Even a finite nonempty selection from $\Lambda_v$ gives a valid finite upper bound. One can also use
$$
       |\Omega|\le\int_E\left(1-\sum_I\nabla\phi_I\cdot j_I\right)_+\,dx
                                                                    \tag{7}
$$
for any six real $C^1$ functions on the ambient space. The right side is finite, for example, if $\phi_{12}=2a\cdot x/k$ and each of the other functions vanishes outside some ball.

**Proof.** Sum (1) over the countably many chambers. The integrals on each slice add absolutely since $\Omega$ is bounded and the currents are bounded there. Subtract the resulting linear combination from the slice measure of $\Omega$. Replacing the integrand by its positive part and enlarging the domain to $E\cap H_s$ gives the bound for every $\lambda$. The countable infimum is measurable and bounded above by a bounded compactly supported function of $s$, by taking just $\lambda_{12}>1/(k v\cdot a)$ rational with all other entries zero. Integrating gives (6). Testing the six zero extensions against the respective $\phi_I$, cut off beyond $\overline\Omega$, gives (7) in the same way.

**Theorem 5.** In the plane there is a second bound using the readings in (4). Let $A\subset E$ be any open set containing $\Omega$. One can take $A=E$, or intersect $E$ with finitely many of the open sets in (2) and (4), using both waves. For a regular value $z$ of $R$ list the weights
$$
       \frac{1}{|v\cdot j_{12}(x)|},\qquad x\in A,\quad R(x)=z,
$$
separately for points with positive and negative derivative $v\cdot j_{12}$. Let $m$ be the smaller of the two list lengths. Write $H_A(z)$ for the sum of the largest $m$ entries of each list, using zero for $m=0$ and at critical values. Then
$$
                           |\Omega|\le\int_{\mathbb R^2} H_A(z)\,dz
                           <\infty .                              \tag{8}
$$
When $A=E$ this simply drops the smallest positive-side weight from the sum of all weights, for almost every $z$.

**Proof.** Critical values form a null set by the area formula for the $C^1$ map $R$ on compact disks. Their preimages in $E$ form a null set as well, by local inversion and analyticity of the nontrivial determinant in $E$. At a regular value the full preimage is finite by properness, with all its points in $E$. On a neighborhood of each such value the inverse consists of finitely many continuous branches by the same properness and local inversion. Hence the rule defining $H_A$ is measurable. By (5) and Fubini, for almost every $z$ the points in $\Omega$ consist of equally many positive and negative points. Their sum of weights is at most $H_A(z)$. The integral of their sum is $|\Omega|$ by change of variables. On the entire plane the positive count exceeds the negative count by one, proving the special rule for $E$. Any nonzero $H_A$ requires a negative point. Thus its support is contained in $R(K)$ and its integral is at most the area of the compact set $R^{-1}(R(K))$, again by change of variables. This proves (8).

**Consequence.** In the plane if any of these upper bounds is at most $4\pi j_{0,1}^2/k^2$, every competitor matching both prescribed waves is contained in $D$, by the [four nodal domains theorem](four-nodal-domains.md). Here $j_{\alpha,1}$ denotes the first positive zero of the Bessel function $J_\alpha$. In any dimension one can use a bound strictly less than
$$
                      2|B_1| (j_{n/2-1,1}/k)^n,                   \tag{9}
$$
where $B_1$ is the unit ball. Indeed the [four independent real solutions](two-prescribed-eigenspaces.md) in any nonempty $C$ include a real linear combination orthogonal to the positive first eigenfunction of the connected chamber. Its positive and negative parts each have Rayleigh quotient $k^2$ by truncation in the weak equation. Apply Faber–Krahn to each sign set, using truncations supported away from zero as in Section 1. This gives (9) as a lower bound on $|C|$. Any protrusion gives a nonempty open piece of $D'$ inside $E$ and thus a nonempty chamber. Containment follows because $D$ is the interior of its closure.

**What worked.** The zero extension is continuous, so a test on the actual slice through a specified point is possible. Keeping the signed counts also lets us deduct part of the area of the enclosing set, since the common exterior must supply at least one positive point. Both tests include opposite incidence.

**What remains.** Currents can reverse on many slices. Even the optimal choice of weights at one reading need not give the optimal choice at another reading for a different stream. Also, $\Omega$ can be empty for a proper contained competitor. None of these upper bounds proves unrestricted uniqueness.

[Checks](check_current_slices.py) test the integral and the common boundary reading on explicit bounded models, the signed weights at an asymmetric cubic fold, and sharpness of the weight rule on a single line in a simple example. The models test the identities, without claiming they are scattering solutions.
