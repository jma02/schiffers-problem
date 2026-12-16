# Cancellation on independent lines of incidence

In $\mathbb R^N$ let $D$ be a nonempty bounded sound-soft obstacle with $C^2$ boundary and connected exterior. Fix $k>0$. Suppose $a_1,\ldots,a_m$ are linearly independent real unit vectors. In particular **any two nonparallel directions** are allowed. Both orientations on each of the lines will be needed.

Write $e_a(x)=e^{ika\cdot x}$ and $H_g(x)=\int_{S^{N-1}}e_\theta(x)g(\theta)\,dS(\theta)$. Consider the complex vector space $V$ of coefficient vectors $(A,B)\in\mathbb C^{2m}$ for which
$$
    u=\sum_{j=1}^m(A_j e_{a_j}+B_j e_{-a_j})+H_g
                         \quad\text{vanishes on }\partial D        \tag{1}
$$
for some real analytic, possibly complex, density $g$. Equivalently, the superposition in (1) has zero far field for $D$. The density is allowed to depend on the vector.

**Theorem 1.** We have $\dim_{\mathbb C} V\le1$. Every nonzero vector in $V$ can be multiplied by a scalar so that $B=\bar A$. Thus its plane-wave part must be a real sum of standing waves up to one constant phase. In this normalization the density can also be chosen to produce a real field, by taking the real part in (1).

Consequently the $2m$ far-field columns, taken modulo the range of the far-field operator on analytic densities, span at least $2m-1$ dimensions. Just the $m$ columns at the original directions are always independent modulo this range. Section 3 gives a consequence for two different obstacles.

The bound one is sharp. Start with any nonzero real sum of standing waves on the chosen lines. Multiply it by a sufficiently small nonzero real constant and add the spherical average of the plane waves. At its first positive zero the average has a nonzero radial derivative. The perturbed function therefore has a closed analytic zero surface near that sphere, as in [Section 3 of the plane-wave proof](plane-waves-plus-regular-densities.md). Its interior gives an example of (1). This construction does not match any prescribed pair of measurements between different obstacles.

## 1. Separating the two orientations

It suffices to show that every nonzero $(A,B)\in V$ is proportional to $(\bar B,\bar A)$. Indeed the map exchanging and conjugating the two halves is an antilinear involution. On each invariant line one can normalize to a fixed vector. If $v,w$ were independent fixed vectors, $v+iw$ would not be proportional to $v-iw$.

Delete lines with both coefficients zero, renumber and keep $m$ for the remaining number. The case $m=1$ follows from the [unequal-amplitude result](plane-waves-plus-regular-densities.md). Suppose $m\ge2$. Assume for contradiction that the vector is not proportional to its reflected conjugate.

Orient each line by a choice of $b_j=\pm a_j$, writing $\alpha_j,\beta_j$ for the resulting coefficients at $b_j,-b_j$. Set
$$
      P(x)=\sum_j\alpha_j e_{b_j}(x),\qquad
      Q(x)=\sum_j\beta_j e_{-b_j}(x).
$$
One can choose the signs so that the following function on real space is not identically zero.
$$
                          |P(x)|^2-|Q(x)|^2 .                      \tag{2}
$$
Indeed the average over large balls is $\sum_j(|\alpha_j|^2-|\beta_j|^2)$. If this vanishes for every orientation, flipping one sign at a time gives $|A_j|=|B_j|>0$ for every $j$. For the original signs the coefficients at frequencies $k(a_i-a_j)$, $i\ne j$, are $A_i\bar A_j-B_j\bar B_i$. All these nonzero frequencies are distinct by independence. If the coefficients also vanish then $A_i/\bar B_i=B_j/\bar A_j=A_j/\bar B_j$ for every $i\ne j$, contrary to the assumption. Fix an orientation giving (2).

There is a real unit vector $\ell$ with
$$
                    b_j\cdot\ell=\sigma,\qquad 0<\sigma<1
                                \quad(1\le j\le m).               \tag{3}
$$
Solve $b_j\cdot w=1$ in the span of the $b_j$ and normalize $w$ to length one. Equality $\sigma=1$ would make the distinct vectors coincide.

We first dispose of $m=2$ when $\alpha,\bar\beta$ are linearly dependent. In that case $Q=\lambda\overline P$ on real space, interchanging the two groups if necessary, and $|\lambda|\ne1$ by (2). The combination $u-\lambda\bar u$ has plane part $(1-|\lambda|^2)P$. This is impossible by the [two nonopposite directions theorem](plane-waves-plus-regular-densities.md), including when one term is absent. This is the only step for $m\ge2$ that needs more than integrability of the density.

## 2. Continuation of common zeros

Let $v$ be one of the signed directions with nonzero coefficient. It is not parallel to $\ell$. For real $x_0$ put
$$
 \begin{aligned}
   p(t)&=P(x_0+tv),\qquad q(t)=Q(x_0+tv),\\
   U(s,t)&=u(x_0+s\ell+tv)
         =e^{ik\sigma s}p(t)+e^{-ik\sigma s}q(t)+h(s,t),\\
   h(s,t)&=H_g(x_0+s\ell+tv).
 \end{aligned}                                                     \tag{4}
$$
All these functions extend holomorphically to complex arguments. Write $p^\#(t)=\overline{p(\bar t)}$ and similarly for the other functions, conjugating both arguments in $U^\#$.

We can and do adjust $v$ slightly, keeping it a real unit vector, so that the numbers $c_j=b_j\cdot v$ are distinct. Here is why the strip argument survives this change. At the original $v$ choose a large fixed $M>0$. On $\Im t=-M$ the absolute value of the term with direction $v$, divided by $e^{kM}$, is the absolute value of its nonzero coefficient. All other atomic contributions after division tend uniformly to zero as $M\to\infty$, for real $s,x_0$. The density contribution is bounded after division by
$$
                    \int |g(\theta)|e^{-kM(1-\theta\cdot v)}\,dS(\theta)
                              \longrightarrow0.
$$
Choose $M$ so the first term strictly dominates the sum of these bounds. With $M$ now fixed, the strict inequality persists by continuity for all sufficiently small changes of the vector multiplying $t$ in (4). Only finitely many hyperplanes must be avoided to make the $c_j$ distinct. Thus $U$ is nonzero on the bottom edge of the strip and $U^\#$ is nonzero on the top edge. Nothing is required outside this strip.

Choose $x_0$ in an open real neighborhood of a point of $\partial D$ where the normal has nonzero dot product with the adjusted $v$, for instance a maximum of $x\cdot v$. For every $x_0$ in a sufficiently small such neighborhood, the boundary graph gives common real zeros of $U,U^\#$ with $t$ bounded for all real $s$ near zero. Within this neighborhood we can require
$$
 \begin{gathered}
      T(t)=p(t)p^\#(t)-q(t)q^\#(t),\qquad T(0)\ne0,\\
      p,\ p^\#,\ q,\ q^\#\quad\text{have no simultaneous zero in }\mathbb C .
 \end{gathered}                                                     \tag{5}
$$
First restrict to an open set where (2) is nonzero, using real analyticity. Within it the numbers $\zeta_j=e^{ikb_j\cdot x_0}$ vary independently on a product of open arcs by linear independence.

* If $\alpha,\bar\beta$ are linearly independent, $p$ and $q^\#$ are the sums with these coefficients of $\zeta_j e^{ikc_jt}$. Eliminate one term with a nonzero coefficient. Fix all other phases. The resulting nontrivial exponential sum has only countably many complex zeros since the $c_j$ are distinct. At each zero at most one value of the remaining phase solves both original equations. Avoid those values.
* Otherwise $m\ge3$ by Section 1. One of $\alpha,\bar\beta$ has all entries nonzero since there are no unused lines. Call this vector $C$ and its sum $f$. To have $f=f^\#=0$ one must have
$$
        R(t)R^\#(t)=|C_1|^2,\qquad
        R(t)=\sum_{j\ne1} C_j\zeta_j e^{ikc_jt}.
$$
For fixed phases other than $\zeta_1$ the left side is nonconstant. Its highest frequency comes from the unique largest and smallest $c_j$ in the sum, which has at least two terms. Again avoid countably many values of $\zeta_1$.

On the closed strip and for real $s$ we have $h,h^\#\to0$ uniformly as $|s|+|\Re t|\to\infty$, by independence of $\ell,v$ and the spherical Fourier decay proved in [Section 1 here](plane-waves-plus-regular-densities.md). At a common zero of $U,U^\#$ put $z=e^{ik\sigma s}$. Then
$$
   T=p(p^\#+z^2q^\#)-q^\#(q+z^2p)
                      =-z p h^\#+z q^\# h .                       \tag{6}
$$
Both $p$ and $q^\#$ are bounded on the strip.

There are arbitrarily distant vertical lines in both directions on which $|T|$ is bounded below throughout the strip by one fixed positive number. Indeed choose a vertical segment crossing the strip that misses the discrete zeros of $T$. Its positive minimum modulus is preserved up to a factor of two under arbitrarily large positive and negative approximate periods of the finite exponential sum $T$. For the latter assertion take an increasing sequence of positive integers along which all frequency phases converge simultaneously, by compactness of a finite product of circles. Differences of far apart terms and their negatives give the translations. By (6) we can choose two such vertical sides enclosing the initial zeros with no common zero on either side for any real $s$.

The common-zero continuation argument in [Section 1 here](plane-waves-plus-regular-densities.md) now gives a common zero in this fixed rectangle for every real $s$. Briefly, the set of such $s$ is closed by compactness. Locally about a member it is the zero set of a holomorphic function, the product of $U^\#$ over the roots of $U$ near the finitely many common zeros, counted with multiplicity. The local product is holomorphic by contour integration and Newton's identities. Thus the interior of the set is closed, and it contains an interval.

For any unit complex number $z$ take $s\to+\infty$ with $e^{ik\sigma s}=z$ and pass to a convergent subsequence of the common zeros. At its limit $t$ we have
$$
                T(t)=0,\qquad z^2p(t)+q(t)=0,\qquad
                                    p^\#(t)+z^2q^\#(t)=0 .          \tag{7}
$$
There are only finitely many possible $t$ by (5) and compactness. At each, at least one of the two equations for $z^2$ is nontrivial by (5). This cannot accommodate every $z$, proving Theorem 1.

In particular for a vector using at least three independent lines, even an arbitrary integrable density forces its plane part to be real up to one phase. This last statement is about the **actual support** of a single vector. It does not remove analyticity from the step with two equal-amplitude nonparallel terms.

## 3. Consequences for prescribed measurements

Let $D_1,D_2$ be different obstacles as above, with far-field operators $F_1,F_2$. A match means equality of the **full complex patterns**. Set
$$
      A_0=F_1-F_2,\qquad L=A_0^*A_0-A_0 A_0^* .
$$
Use $e$ for the dimension of the coefficient vectors in (1) for which the **same** field vanishes on both boundaries. By Theorem 1, $e\le1$. It is zero if even one material component of either obstacle does not have $k^2$ as an interior Dirichlet eigenvalue. Indeed such a solution would be zero on an open set and hence everywhere, which forces all its atomic coefficients to vanish by Fourier uniqueness.

**Theorem 2.** Suppose $a_1,\ldots,a_m$ are linearly independent and all $m$ incident plane waves match. Then $L$ has at least $2m-e$ strictly positive and at least $2m-e$ strictly negative eigenvalues, counted with multiplicity.

For **two distinct nonopposite directions**, a match forces $\operatorname{rank}L\ge6$. This improves to $\operatorname{rank}L\ge8$ if $e=0$. In particular, a pair of different obstacles with $\operatorname{rank}L<6$ can never agree for two prescribed nonparallel waves. This is a restriction on the two candidate obstacles. Checking it uses their full operators.

**Proof.** Use the notation and scattering identities of [the operator rank argument](operator-rank-for-prescribed-matches.md), with $A_0$ in place of its operator $A$. Allow atoms on all $2m$ signed directions and an analytic density. Write $Z=\ker A_0$, $Z'=\ker A_0^*$ in this input space and $M$ for the subspace of $Z$ with zero atomic part. The matching space is finite dimensional by restriction to the region between the walls. The unitary operators $S_i=I+c_k F_i$ satisfy $S_1 Z=Z'$ and $Z'=JZ$ for conjugation and reversal $J$. Hence $Z$ contains
$$
            \delta_{a_j},\qquad J S_1\delta_{a_j}
                    =\delta_{-a_j}+\text{an analytic density}.
$$
These have independent atomic parts. In particular $\dim Z=2m+\dim M$ without assuming that a bare plane wave in any of the reverse directions matches.

For clarity, let $d=\dim Z-\dim(Z\cap Z')$ and $K=\ker F_1\cap\ker F_2$ in the same input space. Then $e=\dim K-\dim(K\cap M)$. On $Y=\{u\in Z:S_1u\in Z\}$ the map $S_1-I$ has kernel $K$ and image in $M$ disjoint from $K\cap M$ except at zero. The latter follows from normality of $F_1$, since $v=F_1u$ with $F_1v=0$ implies $F_1^*v=0$ and pairing with $u$ gives $\|v\|^2=0$. As $\dim Y=\dim Z-d$ this yields
$$
          \dim Z-d-\dim K\le\dim M-\dim(K\cap M),
                 \qquad d\ge2m-e.
$$
A complement of $Z\cap Z'$ in $Z$ gives $d$ strictly negative directions for the form $\|A_0u\|^2-\|A_0^*u\|^2$. Approximation of its atoms by smooth bumps preserves strict negativity on a basis and all its nonzero linear combinations, by convergence of the finite Gram matrices. The identity $JLJ=-L$ supplies the positive directions as well.

For two **opposite** waves there is only one line. The rank six conclusion does not apply. The [interior conjugation test](operator-rank-for-prescribed-matches.md) deals separately with that case.

**Corollary.** Suppose in addition that for $1\le l\le r$ the iterated patterns $F_i^l\delta_{a_j}$ agree for $i=1,2$ and every $j$. For any nonempty connected component of an individual exterior left outside the closure of the unbounded common exterior, the Dirichlet multiplicity $h$ of $k^2$ satisfies
$$
                            h\ge 2mr-e(r-1).                      \tag{8}
$$
For two nonparallel waves this gives $h\ge 3r+1$ even at interior eigenvalues. The original two measurements correspond to $r=1$ and give $h\ge4$. Higher $r$ requires extra data.

Indeed the $2mr$ signed inputs of [equation (9) here](operator-rank-for-prescribed-matches.md) all belong to $Z$. For each direction the allowed powers of $S_i$ are $0,\ldots,r-1$ or $-r,\ldots,-1$ according to sign. Filter the linear relations among these inputs by requiring each coefficient Laurent polynomial to vanish to order at least $q$ at $1$. Every relation starts at $q=1$ by its atomic parts, and the space at $q=r$ is zero since each interval has just $r$ exponents. Divide all polynomials at level $q$ by $(t-1)^q$ and evaluate at $1$. This linear map has kernel the next level. Its image has dimension at most $e$. In fact division stays within the respective intervals, so applying the quotient polynomials to the inputs gives the same measure $v$ for both obstacles. It satisfies $F_i^q v=0$ and then $F_i v=0$ by normality after the first smoothing step. Thus the evaluated coefficients are the atomic part of an element of $K$. The total dimension lost to relations is at most $e(r-1)$. The injection into the gap eigenspace proves (8).

**What worked.** The two signs of the projection in (3) give two scalar equations in a single phase. The expression $T$ eliminates that phase. Independence of the directions permits local changes of the initial phases to remove simultaneous zeros. Including the reversed inputs doubles the number of independent atomic coefficients in the matching space.

**Where the argument stops.** A common standing wave with an analytic correction really can vanish on a closed wall. The proof limits such combinations to one dimension on these lines. It gives no general upper bound on the rank of $L$ and cannot turn the original two columns into the additional data in (8).

[Checks](check_independent_lines.py) test the phase identities, sign choices and the count in (8).
