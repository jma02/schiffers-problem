# Volume and eigenvalue tests from the two far fields

Fix $n\ge2$, $k>0$ and two distinct incident directions in advance, including possibly opposite ones. The data are the two full complex far fields of a bounded sound-soft obstacle with $C^2$ boundary and connected exterior. Allow disconnected material. Use **physical coordinates** here.

We give tests on the fields computed from the measurements, without enumerating candidate walls or tracing the common zeros. The volume test and the eigenvalue test have exact limiting statements. Neither requires that a competitor have a known size.

Choose a compact $K$ with connected complement such that the two total fields determined near infinity by the data admit single-valued Helmholtz continuations $U_1,U_2$ throughout $\mathbb R^n\setminus K$. One can always take a closed ball containing the true obstacle if such an enclosure is known. One can also use a sphere of convergence of the outgoing expansions from the far fields, enclosing the possible singularities of the expansions in a closed ball. **No assertion that this ball contains the true obstacle is needed.** The fields consist of the prescribed incidences plus the outgoing solutions with the given patterns. Near infinity they are fixed by Rellich's lemma. Continuation is used with exact data.

Define
$$
             W=|U_1|^2+|U_2|^2
             \qquad\text{on }\mathbb R^n\setminus K .
$$
Choose $R$ with $K\subset B_R$ and $W>0$ for $|x|\ge R$, possible since $W\to2$ uniformly. Fix an open cube $B$ containing $\overline B_{2R}$, where $B_t$ denotes the ball of radius $t$ centered at the origin. A trial field and its divergence are
$$
           V=W X,\qquad q=\operatorname{div}V,\qquad
           X\in C^\infty_c(\mathbb R^n\setminus K;\mathbb R^n).     \tag{1}
$$
Extend by zero near $K$. The support of $X$ may extend **outside** $B$. Write $q_\pm=\max(\pm q,0)$ and let $\omega_n$ be the volume of the unit ball. Both tests below use only $q$ inside $B$.

**Theorem 1 (volume).** In three dimensions the two patterns determine the obstacle if for one trial
$$
         \int_B(1-q)_+\,dx\ \le\ 2.043\,\frac{4\pi}{3}(\pi/k)^3 .   \tag{2}
$$
In the plane the right hand side can be $4\pi j_{0,1}^2/k^2$, with $j_{0,1}$ the first positive zero of $J_0$. In every dimension the strict test with right hand side $2\omega_n(j_{n/2-1,1}/k)^n$ suffices.

**Theorem 2 (eigenvalues).** Let $\lambda_j(B,p)$ be the $j$-th Dirichlet eigenvalue of $-\Delta+p$ on $B$, counted with multiplicity. Take $j=5$ in dimensions $n\ge3$ and $j=7$ in the plane. For any trial and any $\rho>0$ put
$$
        E(q,\rho)=
        \left(\sqrt{\frac{\omega_n\rho^n}{(2\pi)^n}\int_B q_-\,dx}
             +\frac{k}{\rho}\sqrt{\|q_+\|_{L^\infty(B)}}\right)^2 .
$$
Uniqueness follows if
$$
                     \lambda_j(B,q_+)>k^2+E(q,\rho).               \tag{3}
$$
There is a finite matrix lower bound for the left hand side in Section 3.

For the exact scope of these tests let $A$ be the unbounded component of $\{x\notin K:W(x)>0\}$ and $H=\mathbb R^n\setminus A$. This compact set lies inside $B_R$. It includes the bounded pockets and the common zeros as well as $K$. Define
$$
 \Lambda_j(H)=\inf_{\substack{S\subset H^1_0(B),\ \dim S=j\\
                        f=0\ {\rm a.e.\ off}\ H\ \text{for all }f\in S}}
            \ \sup_{0\ne f\in S}\frac{\int_B|\nabla f|^2}{\int_B|f|^2} ,
$$
using $+\infty$ for an empty infimum. This definition avoids any boundary regularity assumption on $H$.

**Theorem 3 (scope).** We have
$$
             \inf_X\int_B(1-q)_+=|H| .
$$
There is a strict certificate (3) if and only if $\Lambda_j(H)>k^2$. In both assertions one may restrict $X$ to polynomials times smooth cutoffs from a fixed exhaustion of the complement of $K$, as detailed below. The tests can therefore be applied without knowing the set $H$. The equivalence is with the indicated spectral condition. A failure of this condition does not imply that a second obstacle exists.

## 1. Why a certificate suffices

Every obstacle producing the data lies in $H$, including its boundary. Indeed, follow a path in $A$ from infinity. Until a first contact with that obstacle its physical total fields agree with the continued fields by uniqueness of continuation along the path. Both fields would tend to zero at the first contact, impossible in $A$. This is the two-field version of the [reachable region argument](../scratchpad/soft-reachable-boundary-and-vortices.md).

For any trial in (1) we have
$$
                              \int_H q=0 .                          \tag{4}
$$
The vector field $V$ vanishes on $\partial H$ since there either $W=0$ or $X$ vanishes near the point. For a proof with no regularity of $\partial H$, multiply $V$ by the Lipschitz cutoff $(1-\operatorname{dist}(x,H)/s)_+$. Its integral of divergence is zero. The cutoff-gradient term is bounded by a constant times the volume of $\{0<\operatorname{dist}(x,H)<s\}$ since $|V(x)|\le\|\nabla V\|_\infty s$ there. This volume tends to zero. Dominated convergence for the other term gives (4).

Suppose two different obstacles match. Their unbounded common exterior contains $A$. Thus some nonempty connected region of disagreement $\Omega$ lies in $H$, using the components of either individual exterior minus the closure of the unbounded common exterior. Such a component exists by an open material difference. Its volume is at most $|H|\le\int_B(1-q)_+$ by (4). This contradicts the [three-dimensional bound](fourier-volume-bound-for-two-waves.md), or the [planar four-domain bound](four-nodal-domains.md), under the corresponding volume test. In general a sign-changing real Dirichlet eigenfunction at $k^2$ supplies the two ground-state volumes by restriction to its sign sets and Faber–Krahn.

Moreover $\Lambda_j(H)\le k^2$ in the presence of a match. Indeed $\Omega$ has four independent real Dirichlet eigenfunctions at $k^2$ by [the independence proof](two-prescribed-eigenspaces.md), Experiment 1. Its ground state is simple, so at least one eigenvalue is strictly lower. In the plane there are at least three lower eigenvalues by [the seven-mode deduction](a-uniform-gap-at-the-seventh-disk-eigenvalue.md), Section 1. Extend the first $j$ eigenfunctions by zero to $B$.

To see why (3) excludes $\Lambda_j(H)\le k^2$, first note that a finite infimum defining $\Lambda_j$ is attained. Take orthonormal bases along a minimizing sequence. Compactness in $L^2(B)$, weak compactness in $H^1_0(B)$ and lower semicontinuity on each fixed combination give a limiting admissible subspace with the required bound.

Take a unit vector $f$ in such a subspace with $\|\nabla f\|_2\le k$, extended by zero to all space. Split its Fourier transform into frequencies $|\xi|\le\rho$ and $|\xi|>\rho$. With the unitary Fourier transform the inverse of the first part has supremum at most $(\omega_n\rho^n/(2\pi)^n)^{1/2}$ by Cauchy–Schwarz. The inverse of the second has $L^2$ norm at most $k/\rho$ by Plancherel. On $H$ multiply by $\sqrt{q_+}$ and use the triangle inequality. By (4),
$$
                \int_H q_+=\int_H q_-\le\int_B q_- .
$$
It follows that $\int_B q_+|f|^2\le E(q,\rho)$. The min–max principle on this whole $j$-dimensional space now contradicts (3). This proves both sufficiency assertions and one direction of the spectral equivalence.

## 2. Attaining the limiting tests

For every nonnegative $p\in C^\infty_c(A)$ we can arrange
$$
                         q=p\quad\text{on }B                       \tag{5}
$$
with a trial of type (1). Choose a nonnegative smooth bump of integral one supported in $A\setminus\overline B$. Subtract it from $p$ with coefficient $\int p$, obtaining a smooth function $s$ compactly supported in $A$ with integral zero. There is a smooth compactly supported vector field $Y$ in $A$ with $\operatorname{div}Y=s$. Then take $X=Y/W$ on $A$ and zero elsewhere. The division is on compact support where $W$ is positive.

Here are details of the divergence assertion. Cover the support by finitely many axis-parallel open boxes with closure inside $A$ and connect them by finite chains of overlapping such boxes in the connected open set $A$. Split $s$ by a partition of unity. On a spanning tree of the overlap graph transfer the integral of each leaf to its parent by subtracting that multiple of a unit-integral bump in the overlap from the leaf term and adding it to the parent term. Remove the leaf and continue. All pieces now have zero integral, including the final root piece. On a box write one such piece as $s_0(x_1,x')$ and put $m(x')=\int s_0(t,x')\,dt$. Choose a smooth unit-integral bump $b$ compactly supported in the first interval. Take as first component
$$
      \int_{-\infty}^{x_1}(s_0(t,x')-b(t)m(x'))\,dt .
$$
It is compactly supported in the box. The remaining divergence $b(x_1)m(x')$ is supplied by induction on dimension since $\int m=0$. In one dimension simply integrate the zero-integral piece. Summing proves the assertion.

Take smooth cutoffs $0\le p_i\le1$ compactly supported in $A$ and equal to one on an increasing compact exhaustion of $A$. By (5) and dominated convergence $\int_B(1-q_i)_+\to |H|$. The reverse inequality was proved using (4).

For the spectral assertion use (5) with $i p_i$ instead. If $\Lambda_j(H)>k^2$ then for some $i$ we have $\lambda_j(B,i p_i)>k^2$. Otherwise the first $j$ orthonormal eigenfunctions have bounded $H^1_0(B)$ norms and squared $L^2$ mass at most $k^2/i$ on every fixed compact subset of $A\cap B$ for all sufficiently large $i$. Their limits as above give a forbidden $j$-dimensional subspace supported in $H$. With such a fixed $i$, $q_-=0$ on $B$ and $\rho$ can be chosen large enough to give (3).

The construction of $Y$ is for the proof of sharpness of the tests. To search for trials use cutoffs supported away from $K$ and equal to one on increasing compact sets exhausting its complement, for example in a fixed larger cube containing $\overline B$ and the exterior compensation bump. For a given $X$ choose a cutoff equal to one near its support in $\overline B$. Approximate $X$ in $C^1$ on the cube by a real polynomial vector and multiply by the cutoff. The approximation follows for example from the tensor Bernstein polynomials on a box: the derivative in each coordinate is the Bernstein average with that degree reduced by one of the scaled first differences, which converge uniformly to the derivative by uniform continuity. One may also approximate the coefficients by rationals. The resulting divergences converge uniformly on $B$ since the fixed cutoff stays away from $K$. This preserves strict tests, using the sup norm bound on eigenvalue changes from the min–max principle. It gives the same infimum in the volume formula. For a fixed finite polynomial basis, the objective $\int_B(1-q)_+$ is convex in the coefficients.

## 3. A finite lower bound for the eigenvalue in (3)

Use the first $m\ge j$ orthonormal Dirichlet sine modes $e_1,\ldots,e_m$ of $B$ in increasing eigenvalue order, with eigenvalues $\mu_i$. Let $\beta_j$ be the $j$-th eigenvalue of the real symmetric matrix
$$
             \left(\mu_l\delta_{lh}+\int_B q_+ e_l e_h\right)_{l,h=1}^m .
$$
A sufficient replacement for the left side of (3), for any $\eta>0$, is
$$
                 \min\{\beta_j-\eta,\quad
                       \mu_{m+1}-\|q_+\|_\infty^2/\eta\}.           \tag{6}
$$
Indeed decompose a function as $g+h$ in the retained modes and their orthogonal complement. Bound the potential cross term from below by $-\eta\|g\|_2^2-\|q_+\|_\infty^2\|h\|_2^2/\eta$. Impose orthogonality of $g$ to the first $j-1$ matrix eigenvectors and use the min–max principle. This proves (6). Under a strict test (3), choose $\eta$ smaller than its margin. The matrix eigenvalue is at least the true eigenvalue by restriction, and the second entry grows unboundedly with $m$, so some finite matrix suffices.

For example, if $K$ is a ball of radius $a$ and $W$ is strictly positive on the shell $a+s\le |x|\le\sup_{x\in B}|x|+1$, take a smooth nondecreasing radial cutoff $\chi$ equal to zero up to $a+s$ and one from $a+2s$ onwards. On $B$ take $X=\chi(|x|)x/(nW)$ where the cutoff is active, zero inside, and cut off beyond $\overline B$ while still in the shell. Then $q=\chi+r\chi'/n\ge0$, equal to one outside $B_{a+2s}$ in $B$. Thus the volume cost is at most $|B_{a+2s}|$. The polynomial tests also allow zeros in the exterior.

**What worked.** The product $W X$ vanishes on every common zero. A divergence with compensating negative part outside the test box can remove any compact part of the accessible exterior in the limit. The formula for (6) corrects the direction of the approximation error of a truncated matrix.

**What failed and what remains.** Requiring $X$ to have compact support **inside** $B$ would force $\int_B q=0$, making the volume cost at least $|B|$. Allowing support across its boundary is essential. Exact far-field continuation can be unstable, and the finite matrix still requires accurate integrals and bounds for the supplied fields. This is not a noise guarantee. A large inaccessible region can fail both tests even if the obstacle is unique.

[Checks](check_divergence_tests.py) verify the sign of the compensation, a smooth radial trial with two different weights, the Fourier error constants and the matrix lower bound in a separable example.
