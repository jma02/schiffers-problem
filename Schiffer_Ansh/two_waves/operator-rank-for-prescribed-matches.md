# A rank obstruction for a fixed pair of obstacles

Let $D_1,D_2$ be **different** nonempty bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors in $\mathbb R^N$, $N\ge2$. Fix $k>0$. Denote the two far-field operators on $L^2(S^{N-1})$ by $F_1,F_2$, using the same outgoing normalization. They integrate each incident plane-wave column against the angular density. Thus $F_i\delta_d$ is the pattern for the single direction $d$. Put
$$
                   A=F_1-F_2,\qquad L=A^*A-AA^* .
$$
The adjoint and ranks are on complex $L^2$. Write $n_\pm(L)$ for the number of strictly positive and strictly negative eigenvalues, respectively, counted with multiplicity and allowing infinity.

**Theorem 1.** For the fixed pair the following are necessary conditions.

1. Agreement for even one prescribed direction implies $n_+(L),n_-(L)\ge1$. In particular **a normal difference of far-field operators excludes a match for every single direction**.
2. Agreement for two distinct nonopposite directions implies $n_+(L),n_-(L)\ge2$. Consequently $\operatorname{rank} L<4$ suffices to distinguish the obstacles by any such pair.
3. The same two-direction assertion holds for opposite directions $a,-a$ with just the following exception. If they match and either count is below two, there is a real entire solution
$$
      u(x)=\cos(ka\cdot x+\phi)+H_g(x),\qquad
      H_g(x)=\int_{S^{N-1}}e^{ik\theta\cdot x}g(\theta)\,dS(\theta)
                                                                    \tag{1}
$$
vanishing on **both** boundaries, with $\phi$ real and $g$ real analytic, $g(-\theta)=\overline{g(\theta)}$. In particular $k^2$ is a Dirichlet eigenvalue in every material component of both obstacles.
4. For a match at opposite directions the space of real analytic complex angular densities giving equal patterns cannot be invariant under $g(\theta)\mapsto\overline{g(-\theta)}$. This assertion has no exceptional frequencies.

These are conditions on the candidate pair. The operator $A$ uses all directions. The theorem does not claim one can compute $L$ from two measured columns. Each $F_i$ separately is normal. Normality of their difference is an additional condition.

## 1. A finite space and its image

Allow finitely many point sources in the **angular** variable, so an input is a complex linear combination of incident plane waves and $H_g$. Use the notation
$$
       S_i=I+c_k F_i,\qquad Jg(\theta)=\overline{g(-\theta)},\quad
       J\delta_d=\delta_{-d}.
$$
Here $c_k$ is the nonzero constant in Section 3 of the [plane wave and density proof](plane-waves-plus-regular-densities.md), chosen so that
$$
                 S_i^*=S_i^{-1}=J S_i J,\qquad A^*=JAJ.           \tag{2}
$$
The last identity follows from the first, using antilinearity. The $F_i$ and $F_i^*$ are smoothing with real analytic outputs, including on point sources. Thus $S_i^{\pm1}$ preserve the atomic coefficients. Products with these operators in (2) hold also for the enlarged inputs by approximation.

Let $G$ be the unbounded component of the common exterior. Denote by $h$ the complex Dirichlet multiplicity of $k^2$ on any nonempty connected component of $E_i\setminus\overline G$, where $E_i=\mathbb R^N\setminus\overline{D_i}$. Such a component exists on at least one side. As in [the matching input argument](opposite-waves-and-decaying-inputs.md), the space of all matching inputs injects into this eigenspace. Indeed their total fields vanish on its boundary, by the native zero condition and agreement in $G$ by Rellich's lemma. Restriction belongs to $H^1_0$ by truncation of the real and imaginary parts at small absolute heights. Vanishing on the component implies vanishing throughout the connected native exterior, so the entire incident field would be outgoing and hence zero. Uniqueness of Fourier transforms of finite measures gives zero input. Thus the dimension is at most $h$, finite by boundedness. No analytic boundary of the region between the walls is assumed.

Fix any finite set $B$ of $m$ distinct matching directions, allowing opposite pairs. In the vector space of inputs with atoms supported in $B$ and a real analytic density, put
$$
 \begin{aligned}
    Z&=\ker A,\qquad Z'=\ker A^*,\\
    M&=\{g\in Z:\text{all atomic coefficients vanish}\},\\
    K&=\{u\in Z:F_1u=F_2u=0\},\qquad
    e=\dim K-\dim(K\cap M).
 \end{aligned}                                                     \tag{3}
$$
Here $e$ counts the dimension of the vectors of atomic coefficients in $K$. An element of $K$ is exactly an input whose entire incident field vanishes on both boundaries, by exterior uniqueness. Since all the designated directions match, $\dim Z=m+\dim M$.

Unitarity gives
$$
                            S_1 Z=Z'.                             \tag{4}
$$
In fact $S_1u=S_2u$ implies their common image has identical inverse images under $S_1^*,S_2^*$, and conversely. All these maps preserve the allowed input class. Let $d=\dim Z-\dim(Z\cap Z')$. We claim
$$
                     n_-(L)=n_+(L)\ \ge d\ \ge m-e.              \tag{5}
$$
For the first inequality in (5) take a complement to $Z\cap Z'$ in $Z$. The quadratic form
$$
                   \|Au\|_2^2-\|A^*u\|_2^2
$$
is negative definite on the complement. Even when it contains delta functions this gives $d$ negative directions on $L^2$. Approximate the finitely many point sources by smooth bumps of integral one and shrinking support. Both images converge in $L^2$ by continuity of the kernels. Thus the strict matrix inequality persists on an approximating basis. Use the spectral theorem for the compact self-adjoint operator $L$. The sign counts are equal also directly from $JLJ=-L$.

For the second inequality set
$$
                    Y=\{u\in Z:S_1u\in Z\}.
$$
By (4) this space has dimension $\dim Z-d$. The map $S_1-I$ takes $Y$ into $M$ and its kernel there is $K$. Moreover its image intersects $K\cap M$ only in zero. Indeed if $v=F_1 u$ belongs to $\ker F_1$ then $F_1^*v=0$ by normality and $\|v\|_2^2=0$ by pairing with $u$. The pairing is valid for angular measures because $F_1^*v$ is continuous and zero everywhere. Hence
$$
                 \dim Z-d-\dim K+\dim(K\cap M)\le\dim M .
$$
This proves (5).

For one direction $e=0$ by the [noncancellation theorem](plane-waves-plus-regular-densities.md). For a nonopposite pair it likewise gives $e=0$. For opposites $e\le1$, and if $e=1$ the two coefficients must have equal nonzero absolute values. Multiply by a scalar to make the two plane terms a real cosine. Take the real part of the incident field, replacing the new density by $(g+Jg)/2$ in that normalization. This gives (1). Its incident field is nontrivial by Fourier uniqueness, so cannot vanish on any open component. This proves parts 1–3.

For $B=\{a,-a\}$, $Z'=JZ$ and $Z$ contains both point sources. If $M$ were invariant under $J$ then $Z'=Z$, contradicting $d\ge1$. More precisely for opposite incidences, whether or not $M$ is invariant,
$$
                 \dim M-\dim(M\cap JM)=d\ge2-e .                 \tag{6}
$$
The same proof works with $L^2$ densities in place of analytic ones for opposite incidences, since the unequal-weight assertion needs only integrability. This proves part 4.

## 2. A finite interior test for opposite incidences

Suppose the two obstacles have no common material component exposed to $G$. Use the interior calculation of [Section 3 of the opposite-wave proof](opposite-waves-and-decaying-inputs.md), with the open set $B_0=\mathbb R^N\setminus\overline G$ and the space $X$ of pairs of Dirichlet eigenfunctions on $B_0\cap E_i$. Denote the layer map of [the exact interior test](exact-interior-test-for-any-two-obstacles.md) by $f\mapsto L_f$ and put
$$
    R_f=(L_f-\overline{L_{\bar f}})/(2i),\qquad
    M_*=\{L_f|_{B_0}: f\in X\}\cap\{R_f|_{B_0}: f\in X\}.
$$
When $D_1\Subset D_2$ one just uses the gap eigenfunctions and
$$
          L_f(x)=\int_{\partial D_2}\Phi_k(x,y)\partial_{\nu_{D_2}} f(y)
                    \,dS_y,\qquad x\in D_2 ,
$$
with the outgoing fundamental solution for $-(\Delta+k^2)$ and exterior normal to $D_2$. The fields $R_f$ extend to the whole space as $H_g$ with analytic $g$ by the outgoing-minus-incoming kernel formula. Each member of $M_*$ therefore has a unique entire extension and it matches by the interior test. Use ordinary complex conjugation of these **fields**, acting as $J$ on densities.

**Theorem 2.** If both $a,-a$ match, then
$$
                \dim M_*-\dim(M_*\cap\overline{M_*})\ge 2-e       \tag{7}
$$
with $e$ as in (3) for this opposite pair. In particular a space $M_*$ closed under conjugation excludes every opposite pair, with no eigenvalue assumption. If either obstacle has even one component without the interior eigenvalue $k^2$, a left side at most one suffices.

To see this, take the direct sum of the plane pair and $M_*$ in the space of entire incident fields. On its subspace
$$
        Y_*=\operatorname{span}\{e_a,e_{-a}\}
                              \oplus (M_*\cap\overline{M_*})
$$
both $p$ and $\bar p$ match. The reversed total field has incident part $\bar p+q(p)$ where $q(p)$ is decaying. In angular notation $q$ acts on the input measure by $J(S_1-I)$. By equation (9) of the opposite-wave proof $q(p)=2i R_{\bar f}$ for the interior lift $f$ of $p$. Because $\bar p$ also matches, $q(p)$ matches and so belongs to $M_*$. Its scattered field vanishes only if $p$ itself has zero scattering, by equation (6) of the same proof. Indeed, if $u$ is the input measure of $p$ and $J F_1u\in\ker F_1$, then (2) gives $F_1u\in\ker F_1^*$. Pairing with $u$ as in (5) gives $\|F_1u\|_2^2=0$.

The kernel of this antilinear map on $Y_*$ has dimension at most $e$ plus the dimension of the zero-scattering subspace of $M_*$. Its image is disjoint from that subspace except at zero. Comparing dimensions in $M_*$ gives (7). For a matrix of basis fields $P$ of $M_*$, the left side is just $\operatorname{rank}[P\ \bar P]-\operatorname{rank}P$, with ranks computed for example by Gram matrices on $B_0$.

## 3. Reusing the measured patterns

This final consequence concerns **additional** illuminations. It describes how long agreement can persist when the observed pattern itself is used as the density of the next incident superposition. For a set $B$ of $m$ distinct directions suppose that
$$
                F_1^j\delta_b=F_2^j\delta_b
                         \quad(b\in B,\ 1\le j\le r).             \tag{8}
$$
The original question only assumes $r=1$. The first $r$ steps for $F_i$ can equivalently be replaced by the first $r$ steps for $S_i$, by triangular change of polynomials. We claim the following bounds for the same $h$ as before.

* For a single direction, $h\ge r+1$.
* For two nonopposite directions, $h\ge 2r+2$.
* For **any** $m$ distinct directions, including opposite pairs, $h\ge 2rm$ if there is no nonzero entire angular input with atoms in $B\cup(-B)$ and an analytic density that vanishes on both walls and has a nonzero atomic part. In particular this holds if $k^2$ is absent from the Dirichlet spectrum of any one material component.

For the first two bounds consider the common inputs $F_i^j\delta_b$, $0\le j<r$. They match by (8). They are independent for one direction or two nonopposite directions, by the iteration result of [Section 3 here](plane-waves-plus-regular-densities.md) and the atoms at $j=0$. For each starting direction add $J S_1\delta_b$, which matches by (2) and (4) or by conjugating the total field. Their new atoms are independent of the previous ones. The dimension bound gives the claims.

For the last bound use the following $2rm$ common inputs with signed powers.
$$
  S_i^j\delta_b\quad (b\in B,\ 0\le j<r),\qquad
  S_i^j\delta_b\quad (b\in -B,\ -r\le j<0).                        \tag{9}
$$
Negative powers agree by $J S_i^j=S_i^{-j}J$. Each displayed input matches since the next power agrees too. For each direction $b$ occurring here the allowed exponents form a consecutive interval $[l_b,u_b]$ of integers even when both orientations occur in $B$.

Suppose a linear relation between (9) is given by Laurent polynomials $P_b$, supported on the respective intervals, so
$$
                          \sum_b P_b(S_i)\delta_b=0 .
$$
Each atom has coefficient $P_b(1)$, hence each polynomial vanishes at 1. For a nontrivial relation remove the largest common power $(t-1)^q$, $q\ge1$, from the polynomials and denote the quotients by $Q_b$. Their exponents are still in $[l_b,u_b]$, as seen by dividing $t^{-l_b}P_b$ as an ordinary polynomial. Thus $v=\sum_b Q_b(S_i)\delta_b$ is common to the two obstacles, with an analytic density in addition to its atoms. At least one atom has nonzero coefficient $Q_b(1)$. We have $F_i^q v=0$ for each obstacle, hence $F_i v=0$ by normality, cancelling powers after the first smoothing step as in (5). The incident field of $v$ vanishes on both walls, contrary to the assumption. This proves independence and the last bound.

**What worked.** The unitary scattering operators send the common-input kernel to the adjoint kernel. Only finitely many entire inputs can match between two fixed different obstacles. The absence of cancellation by analytic densities forces these two kernels to differ in at least two independent dimensions for a nonopposite pair. Signed powers retain both incident orientations when counting further measurements.

**What remains.** Conditions on $L$ and the interior spaces have to be checked for a pair. In particular the commutator of a general pair need not have small rank. The iteration argument does not supply the extra illuminations from the two given columns.

[Checks](check_matching_rank.py) test the kernel and sign counts on finite unitary models and the support bounds in the Laurent division. The models do not represent obstacles.
