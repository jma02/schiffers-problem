# Two prescribed waves with no minimum angle

Work in the plane at a fixed wavenumber, with lengths scaled so $k=1$. Obstacles are closed sound-soft solids with $C^2$ boundary and connected exterior. Consider the full complex far field.

**Theorem 1.** Take the radii
$$
           a=164.509256044373714\ldots,\qquad
           b=189.642299360348155\ldots
$$
of the [crossing of angular orders 1 and 179](canceling-the-low-mode-with-two-prescribed-waves.md#2-the-coefficient-space-and-the-annulus). There are $\delta>0$ and $\alpha_0>0$ with the following property. Suppose $K,W,K\cup A,W\cup A$ are admissible, $A$ is disjoint from $W$ and
$$
 \overline B_{a-\delta}\subset K\subset\overline B_{a+\delta},\qquad
 \overline B_{b-\delta}\subset W\subset\overline B_{b+\delta},\qquad
                      A\subset\{b-\delta\le |X|\le b+\delta\}.       \tag{1}
$$
Then **every** pair of incident directions making an angle $0<\alpha<\alpha_0$ distinguishes $K\cup A$ from $W\cup A$. The same holds for one direction if one measures both the pattern and its first derivative in incident angle.

Both directions can be chosen before seeing either pattern. The geometric neighborhood is uniform as $\alpha\downarrow0$. It allows arbitrarily many pieces of common material with no minimum size or separation. The constants are qualitative. There is no stability bound for noisy data.

We give a general necessary condition first. It explains the role of derivatives even if only ordinary plane waves are used.

## 1. Compactness for all directions and real combinations

Let $W_*$ be any fixed solid bounded by a real analytic Jordan curve. Write $t$ for signed distance to its boundary, positive outwards. Suppose
$$
 \{t\le-\epsilon_n\}\subset W_n\subset\{t\le\epsilon_n\},\qquad
 A_n\subset\{|t|\le\epsilon_n\},\qquad A_n\cap W_n=\varnothing,
                 \qquad \epsilon_n\downarrow0.                    \tag{2}
$$
Take admissible $K_n$ converging in the same sense of inner and outer parallel inclusions to a fixed $C^2$ Jordan solid $K_*$ strictly inside $W_*$. Assume that the two configurations $K_n\cup A_n,W_n\cup A_n$ are admissible. Write $E$ for the real Dirichlet eigenspace at one in $\Omega=\operatorname{int}W_*\setminus K_*$, allowing $E=\{0\}$.

Use incident angles $\phi,\phi+\alpha$ with $0\le\alpha\le\pi$, interchanging the directions if needed. Put $d_\phi=(\cos\phi,\sin\phi)$ and use the incident functions
$$
 P_\phi(X)=e^{i d_\phi\cdot X},\qquad
 Q_{\phi,\alpha}(X)=
 \begin{cases}
   (P_{\phi+\alpha}(X)-P_\phi(X))/\alpha,&\alpha>0,\\
   i(d'_\phi\cdot X)P_\phi(X),&\alpha=0.
 \end{cases}                                                     \tag{3}
$$
They depend continuously on $(\phi,\alpha)$ in every derivative on compact sets. By linearity the two measured patterns determine both responses in (3) when $\alpha>0$. At zero the second response is the derivative of the far field. Indeed for each fixed admissible obstacle, taking a difference quotient gives convergent incident data, and the corresponding scattered fields converge on exterior compact sets and in the far field by the continuous Dirichlet solution operator and representation on a large circle.

Let $g_{\phi,\alpha}$ denote the column of the real and imaginary parts of the two total normal derivatives on $\partial W_*$ for (3), for $W_*$ alone. For a nonzero analytic scalar function on this curve let $Z$ count zeros with multiplicity. For a real function $q$ let $S(q)$ count cyclic sign changes, the supremum of the even lengths of cyclic lists of strictly alternating signs, with value zero if no such list exists. All normal derivatives below point out of $W_*$.

**Theorem 2.** The number
$$
    C(W_*)=\sup_{\phi,\ 0\le\alpha\le\pi,\ |c|=1}
                         Z(c\cdot g_{\phi,\alpha}),\qquad c\in\mathbb R^4,
                                                                    \tag{4}
$$
is finite. Suppose matches in (2) occur for angles $(\phi_n,\alpha_n)$ tending to $(\phi,\alpha)$. For **every** real linear subspace $L\subset\mathbb R^4$ there is a subspace $H\subset E$ of dimension $\dim L$ such that
$$
    S(\partial_\nu V)\le \sup_{0\ne c\in L} Z(c\cdot g_{\phi,\alpha})
                       \quad\text{for every }0\ne V\in H.          \tag{5}
$$
In particular there must be four independent gap eigenfunctions all of whose nontrivial real combinations have at most $C(W_*)$ sign changes in their derivative on the outer curve. When $\dim E=4$ this restriction holds on the entire eigenspace.

**Exterior convergence.** The total fields for $W_n\cup A_n$ converge on compact exterior sets, with all derivatives, to those of $W_*$ for the limiting incident functions. We detail the uniformity in (3), as the factor $1/\alpha_n$ alone is potentially unbounded.

Take one of the two complex total fields. Extend by zero into $W_n\cup A_n$. Let $M_n$ be the maximum of one and its supremum in a large closed disk containing $W_*$ well inside. Divide the field by $M_n$. Its outgoing part is bounded on an annulus strictly inside the disk and enclosing $W_*$. Interior estimates and representation on a circle in this annulus give compactness also at and beyond the large circle. Inside, compactness off $W_*$ follows from the same interior estimates. In a fixed short collar on $-\epsilon_n\le t\le l$, the normalized modulus is at most $C(t+\epsilon_n)$ by the quadratic comparison in [the wall estimate (6)](when-the-layer-collapses-onto-the-wall.md#1-inner-and-outer-limits). This uses only the bound on the outer edge and zero data on all material. If $M_n$ tends to infinity along a subsequence the limit has zero trace, is outgoing with zero incident part, and is nonzero since the collar estimate keeps a maximum of modulus one off the wall. Exterior uniqueness rules this out. With $M_n$ bounded the same compactness, trace and representation arguments identify the unscaled limit uniquely.

**Independence and (4).** If a real row of the two limiting fields vanishes, take the corresponding complex combination with identically zero real part. The real part of its incident term tends to zero at infinity. On a generic ray this is a finite sum of exponentials with polynomial coefficients, hence identically zero. For example, divide by the highest power of the ray parameter and take the mean square on successively longer intervals at infinity, then descend in degree. At $\alpha=0$ the incident term is $(z+w\,d'_\phi\cdot X)P_\phi(X)$ with $z,w\in\mathbb C$. On a ray with both projections nonzero, the two frequencies in its real part are distinct, forcing $z=w=0$. For $0<\alpha<\pi$ the four frequencies of the two original waves and their conjugates are generically distinct, again giving zero coefficients. At $\alpha=\pi$ the real incident part vanishes identically by the ray argument and continuity. An outgoing solution with identically zero real part is zero by radiation and Rellich's lemma. Thus the incident combination itself must vanish on the whole wall. A nontrivial combination of opposite waves has zeros only on a discrete family of parallel lines and cannot contain the Jordan curve there.

Consequently no unit row of $g_{\phi,\alpha}$ vanishes identically by boundary Cauchy uniqueness. Its entries are analytic by local analytic regularity for zero Dirichlet data. They vary continuously in every boundary derivative by the exterior convergence just proved for the fixed obstacle and the boundary estimates for the homogeneous equation with zero data. The parameter set in (4), taking $\phi$ modulo $2\pi$, is compact. Along any converging subsequence the limiting row has finitely many zeros. Near a zero of order $m$ its $m$th derivative stays nonzero, so eventually each approximant has at most $m$ zeros there with multiplicities by Rolle's theorem. Off these neighborhoods there are none. This proves (4).

**Passage to a subspace.** Take a nonzero $L$. Let $F_n$ be the column of the four real total fields for the smaller configuration, using (3). For any unit rows $c_n\in L$ converging to $c$, the exterior limit of $v_n=c_n\cdot F_n$ is the corresponding nonzero row for $W_*$, by matching, Rellich's lemma and the preceding argument. Thus the [sequential doubling estimate](planar-doubling-along-fluid-paths.md#1-counting-large-values) applies to this sequence of real solutions. No bound on the original coefficients of the difference quotients is needed.

Fix a small closed disk $B$ in the gap near the outer wall with its fourfold enlargement still in the gap. Dividing $v_n$ by $\sup_B|v_n|$ gives, after extraction, a nonzero limit in $E$, with smooth convergence on compact subsets of $\Omega$. Indeed doubling along finite chains in $\Omega$ gives the interior bounds and the normalization persists on $B$. The outer zero trace follows from the inner collar comparison at the zero wall $\partial W_n$. It is a zero wall since the smaller physical fields agree outside with the larger total fields and extend across $\partial W_n$. At the inner boundary use the quadratic comparison with distance from $\partial K_*$, extending by zero through $K_n$. The two estimates are as in [the sign comparison](arbitrary-material-at-a-four-dimensional-annulus.md#1-a-sign-comparison-across-a-moving-zero-wall) and the exterior convergence proof above. In particular the limits have zero trace and belong to the Dirichlet eigenspace by ordinary boundary regularity. The normalization may equivalently use the $L^2(B)$ norm since the extracted limit has positive norm on $B$.

For each such normalized limit $V$ the sign comparison, Theorem 2 at the last link, gives
$$
                 S(\partial_\nu V)\le Z(c\cdot g_{\phi,\alpha}).    \tag{6}
$$
Its argument requires just the compact inner convergence with the linear collar estimate at the zero wall and smooth exterior convergence before the inner normalization. Both hold for these varying rows. More explicitly, any finite cyclic list of alternating inner derivative signs forces alternating values on a fixed close exterior parallel. Taking first the exterior limit and then parallels tending to the wall, the traces divided by the parallel distance converge smoothly along a diagonal sequence. The multiplicity bound follows by Rolle's theorem.

For each large $n$ the row map on $L$ restricted to $B$ is injective. Otherwise a converging subsequence of unit kernel rows contradicts the nonzero exterior limit by unique continuation. Choose an $L^2(B)$ orthonormal basis of the image and extract limits for the finitely many basis vectors, using the previous paragraph after positively scaling their coefficient rows to unit length. The limits are still orthonormal, so their span $H$ has dimension $\dim L$. Now form **any** fixed unit linear combination of these bases. The corresponding rows in $L$, normalized in coefficient space, have a converging subsequence, possibly depending on this combination. The combination of basis functions already has $L^2(B)$ norm one and its limit is unchanged. Applying (6) proves (5) for all of $H$. This does not require the limiting coefficient rows to be independent. $\square$

## 2. A three-dimensional test at equal limiting directions

Suppose Theorem 1 fails. Take matches with the thickness and angle both tending to zero, allowing the derivative experiment at angle zero. Rotate the first incidence to $\phi=0$. Apply Theorem 2 at the two limiting disks, taking $L$ to select both real components of the first field and the real part of the second in (3). By the [annulus calculation](canceling-the-low-mode-with-two-prescribed-waves.md#2-the-coefficient-space-and-the-annulus), $E$ is the direct sum of the two-dimensional spaces of orders 1 and 179. Every three-dimensional $H$ intersects the latter nontrivially. Such a pure mode has a nonzero sinusoidal outer derivative of order 179 by radial ODE uniqueness, hence 358 strict sign changes.

Write $R+iI$ for the disk normal derivative at first incidence, omitting its positive factor $2/(\pi b)$. Thus
$$
   R(\theta)+i I(\theta)=\sum_{j\in\mathbb Z}
      \frac{i^{|j|-1}e^{-ij\theta}}{J_{|j|}(b)+iY_{|j|}(b)} .
$$
By rotation the real derivative in incident angle at zero is $-R'(\theta)$. We certify
$$
          Z(x_1R+x_2 I+x_3 R')\le355
                   \qquad ((x_1,x_2,x_3)\ne0).                    \tag{7}
$$
This contradicts (5).

## 3. Checking (7) including cancellations

The [Python certificate](check_no_minimum_angle.py) uses python-flint with assertions enabled. It includes the same radius checks as the [opposite-direction calculation](canceling-the-low-mode-with-two-prescribed-waves.md#3-certifying-all-combinations-by-rolles-theorem). Here are the changes and their justification.

Use $N=8192$, $\Delta=\pi/N$, $C=\Delta R'$, and represent a nonzero combination up to a scalar as
$$
             (1-x)(A_0+yB_0)+x\sigma C,\qquad
         x\in[0,1],\quad y\in[-1,1],\quad \sigma\in\{-1,1\},
$$
where $(A_0,B_0)$ is either $(R,I)$ or $(I,R)$. Reflecting the second half-circle to the first changes only $\sigma$ since $R,I$ are even. Thus for either sign, a full-turn bound is the **sum** of the two half-circle bounds for opposite signs on the same interval of $y$. Overcounting endpoints is harmless.

Use cells $\theta=2\pi j/N+\Delta s$, $|s|\le1$, $0\le j\le N/2$. As in the preceding calculation the Fourier cutoff is 520 and the Taylor degree is 20. Here the estimates must go through derivative order eleven in $s$ since $C$ uses one derivative. The geometric tail proof applies unchanged since $(1+1/520)^{11}<5/4$.

For each derivative keep the cubic part $m+ls+qs^2+hs^3$ of its Taylor polynomial. With $z=(1+s)/2$, this is a convex combination, with weights $\binom3j z^j(1-z)^{3-j}$ for $0\le j\le3$, of the four numbers
$$
     m-l+q-h,\quad m-(l+q)/3+h,\quad
     m+(l-q)/3-h,\quad m+l+q+h .
$$
Enlarge each by the sum of the absolute values of all higher coefficients, the Taylor error and the Fourier tail. Round outwards on the scale $2^{108}$. Crucially the weights are **the same** for all three functions in a combination, including each differentiated combination. Combine corresponding entries before testing signs.

For a fixed interval of $y$ and fixed sign each of the four resulting lower bounds is affine in $x$, and so is each upper bound. To have a zero somewhere in the cell, at least one lower bound must be nonpositive and at least one upper bound nonnegative. For each condition take the union of the admissible intervals in $x$, then intersect the two unions. The routine called keep uses integer endpoints rounded outwards, retaining $\lfloor 2^{108}x\rfloor$ for every possible zero. Each union has at most an initial interval and a terminal interval because each individual inequality is linear. Overlapping or adjacent integer intervals are merged. The intersections of disjoint lists stay disjoint.

For each retained integer count the runs of adjacent cells surviving all derivative tests through order $r$. Sum the run counts for $r=0,\ldots,9$, requiring no survival at order ten. This bounds the number of zeros with multiplicity by iterated Rolle on each run, just as in (6) of the opposite-direction calculation. For disjoint lists of intervals, the event sum there counts each cell once for each retained integer, subtracting its overlap with the previous cell. Thus it still bounds all $x$ simultaneously. Bisect the interval in $y$ whenever a test reaches order ten or the sum of the two resulting half-circle bounds is at least 358.

| $A_0$ | final intervals in $y$ | largest full-turn bound | largest dyadic denominator |
|---|---:|---:|---:|
| $R$ | 2 | 318 | 2 |
| $I$ | 46 | 355 | 131072 |

This proves (7) and Theorem 1. A second calculation with $N=16384$, Taylor degree 22, scale $2^{131}$ and working precisions 840 and 215 bits in place of 720 and 180 gave 318 and 352.

**What worked.** Divided differences preserve independence in the limit of nearby directions. Orthonormalization inside the gap preserves the dimension even when the different combinations enter the gap at very different strengths. The common cubic weights preserve cancellations in the exterior count.

**What did not suffice.** Direct interval bounds for the separate summands lost too much near a cancelling coefficient ratio. Doubling a worst semicircle estimate also wastes information when reflection reverses the derivative. The proof leaves intermediate angular separations to be checked and does not give a universal angle or a universal thickness for arbitrary obstacles.
