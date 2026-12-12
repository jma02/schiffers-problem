# Counting one-wave obstacles from overlapping continuations

Fix a prescribed traveling plane wave of wavenumber $k>0$ and its full complex far field in dimension $n\ge2$. Allow all nonempty compact regular closed sound-soft solids with connected exterior in the variational formulation, including rough ones. Write $G$ for the interior of the compact complement of the common unbounded nonzero chamber. At $x\in G$, let $m(x)$ count the different real two-planes spanned by the quadratures of nonzero germs obtained by continuing the measured field to $x$. The sets $\{m\ge q\}$ are open. A rigorous upper bound for $m$ suffices throughout. One may instead use the count after discarding germs which cannot be native to bounded chambers. [Definitions and continuation argument](../finite-list/finite_list.tex#L539)

Two facts from the finite-list proof are essential. A candidate is determined by the set of its bounded *spatial* nonzero chambers, since their union with the common unbounded chamber is dense in its regular open exterior. Two distinct spatial chambers containing the same point require different quadrature planes there, even if they come from different obstacles. Each bounded chamber $A$ supports a Dirichlet ground state of eigenvalue strictly below $k^2$ and two independent real Dirichlet eigenfunctions of eigenvalue $k^2$. Its volume is at least $W=W_{n,k}$, and each candidate has only finitely many such chambers. [Spatial chamber labels and spectral cost](../finite-list/finite_list.tex#L601)

## A deterministic bound for the entire list

Let $\mu$ be a positive measure on $G$ with $\mu(A)\ge1$ for every possible bounded spatial chamber. For any $M\ge2$, if $M$ distinct candidates produce the datum then
$$
 \log M\ \le\ \int_G \log\min\{M,1+m(x)\}\,d\mu(x).                 \tag{1}
$$
The inequality is strict if every chamber has mass strictly larger than one and the right hand side is finite. Thus one can test a proposed list length without finding the candidates or their walls. Lebesgue measure divided by $W$ always works for the non-strict version.

For a proof, take any $M$ candidates and enumerate the finite union of their distinct bounded spatial chambers. Give the $M$ candidates equal weight and let $X_i$ record the presence of chamber $A_i$. Their full indicator vectors are distinct. With Shannon entropy in natural units, set $a_i=H(X_i\mid X_1,\dots,X_{i-1})$. The chain rule gives $\sum_i a_i=\log M$. At a point $x$, write $I_x=\{i:x\in A_i\}$. Applying the chain rule on this subset, and using that conditioning decreases entropy, gives $H((X_i)_{i\in I_x})\ge\sum_{i\in I_x}a_i$. A single candidate uses at most one of the chambers through $x$. The subvector therefore takes at most $\min(M,1+m(x))$ values. Integration counts each $a_i$ with weight $\mu(A_i)$, proving (1) and its strict form. This is a counting argument for the fixed measurement. The entropy step is the fractional-cover inequality. [Madiman and Tetali, 2010](https://arxiv.org/abs/0901.0044)

For example, with a strictly charging measure (1) gives at most two physical candidates if
$$
 (\log 2)\,\mu(\{m=1\})+(\log 3)\,\mu(\{m\ge2\})\ \le\ \log 3 .
$$
At $M=2$ the corresponding uniqueness test is $\mu(\{m\ge1\})\le1$. For excluding a third candidate the following direct test is sharper.
$$
           \int_G \min(2,m(x))\,d\mu(x)\le2
                 \quad\Longrightarrow\quad L\le2 .
$$
Indeed three distinct physical solids need at least two distinct spatial chamber labels. Those two chambers would use more than two units of mass, and their combined indicator is at most $\min(2,m)$. The entropy estimate is useful for larger lists where many different labels can be present at a point but a candidate can select only one.

## Spectral measures and regions with many continuation branches

Take a bounded smooth enclosure $\Omega\supset\overline G$, let $K_\Omega(t;x,x)$ be its Dirichlet heat kernel on the diagonal and fix $t>0$. Then $d\mu=e^{tk^2}K_\Omega(t;x,x)\,dx/3$ strictly charges each bounded chamber above one. Domain monotonicity bounds $K_\Omega$ below by $K_A$ on $A$. The three orthonormal chamber modes contribute at least three to $e^{tk^2}\int_A K_A(t;x,x)dx$, strictly more because of the ground state. Diagonal inequalities suffice almost everywhere. [Heat-kernel bound for chamber modes](../finite-list/finite_list.tex#L5415)

One can discard a specified measurable region $B\subset G$ even when the continuation there has arbitrarily many branches. Let $\delta_3(B)$ be the minimum of $\sum_{i=1}^3\int_{\Omega\setminus B}|f_i|^2$ over all real $L^2$-orthonormal triples in $H^1_0(\Omega)$ satisfying
$$
 \left\|\nabla\sum_i c_i f_i\right\|_2^2\le k^2\sum_i c_i^2
 \qquad(c\in\mathbb R^3).
$$
If there is no such triple, no bounded native chamber exists and the attained datum has a unique candidate. Otherwise the minimum is attained by compactness into $L^2$ and weak lower semicontinuity. It is positive exactly when $B$ cannot support such a triple up to sets of Lebesgue measure zero.

If $\delta_3(B)>0$, the following measure still strictly charges every chamber:
$$
 d\mu_{t,B}(x)=
 \frac{e^{tk^2}}{\delta_3(B)}\,\mathbf1_{G\setminus B}(x)
                          K_\Omega(t;x,x)\,dx .                       \tag{2}
$$
Indeed, take the normalized ground state and two orthonormal physical modes of $A$. At each point of $A$ their sum of squares is bounded above by $e^{tk^2}K_A(t;x,x)$. Their integral outside $B$ is at least $\delta_3(B)$. This part of $A$ has positive measure, and its positive ground state has strictly larger coefficient in the heat-kernel estimate. For any $q$ distinct spatial chambers the same argument gives the separate estimate
$$
 q\delta_3(B)\le e^{tk^2}\int_{G\setminus B}
              \min(q,m(x)) K_\Omega(t;x,x)\,dx .
$$
For example one can take $B=\{m\ge q_0\}$. Formula (1) with (2) is then explicit once the enclosure spectral concentration and the mass of the low-branch region are bounded. It counts physical fillings including several candidates with the same filled join.

A standard Dirichlet eigenvalue calculation provides a certificate for the denominator of (2). For $s>0$ write $\lambda_j(s,B)$ for the eigenvalues of $-\Delta_\Omega^D+s\mathbf1_{\Omega\setminus B}$. Then
$$
 \delta_3(B)\ \ge\ \frac1s\sum_{j=1}^3(\lambda_j(s,B)-k^2)_+ .       \tag{3}
$$
On any admissible three-dimensional span, compress multiplication by $\mathbf1_{\Omega\setminus B}$ to a real symmetric matrix with eigenvalues $\beta_1\le\beta_2\le\beta_3$. Its first $j$ eigendirections have penalized Rayleigh quotient at most $k^2+s\beta_j$. Min–max gives (3) by summing, since $\sum_j\beta_j$ is the leakage of the triple. Moreover $\delta_3(B)>0$ if and only if $\lambda_3(s,B)>k^2$ for some finite $s$. For the reverse implication needed for this equivalence, suppose the third penalized eigenvalue stays at most $k^2$ as $s\to\infty$. The first three penalized modes then form an admissible span and have total leakage at most $3k^2/s$. This forces $\delta_3(B)=0$.

## What an infinite rough list would force

Set $Z=\{x\in G:m(x)=\infty\}$. An infinite list forces $Z$ to support three orthonormal $H^1_0(\Omega)$ functions whose entire span has Rayleigh quotient at most $k^2$. In fact take **any sequence of distinct bounded spatial chambers**. After passage to a subsequence one can choose the three functions to vanish quasi-everywhere off the limsup of that subsequence. Here quasi-everywhere refers to Sobolev capacity.

Indeed take the above orthonormal triple on each chamber and extend it by zero to $\Omega$. The triples are bounded in the product $H^1_0$ space. Pass to a weakly convergent subsequence with strong $L^2$ convergence. This preserves orthonormality, and lower semicontinuity gives the spanwise Rayleigh bound. Strongly convergent convex combinations of successive weak tails exist by Mazur's lemma. A subsequence of the combinations converges quasi-everywhere in all three entries. Outside the limsup the tails vanish eventually at each point after deleting the union of the exceptional capacity-zero sets of the extensions. The limit has the claimed vanishing property. The limsup lies in $Z$ by the distinct-planes property. An infinite list supplies infinitely many distinct chambers because each candidate is determined by a finite subset. This strengthens the earlier volume obstruction $|Z|\ge W$. [Earlier infinite-list obstruction](../finite-list/finite_list.tex#L647)

In particular the rough list is finite if $Z$ cannot carry the triple. An open enclosure of $Z$ with third Dirichlet eigenvalue strictly greater than $k^2$ suffices, by the quasi-everywhere conclusion and the zero-extension characterization of $H^1_0$. For another example, suppose that on almost every line parallel to one fixed direction the complement of $Z$ has positive length in every open interval. An $H^1$ function vanishing almost everywhere off $Z$ must vanish. Its line restriction is absolutely continuous, and a nonzero value would give an interval with the function bounded away from zero. Thus even positive-volume sets with these sections cannot host infinite ambiguity. There is a finite branch threshold whenever $\delta_3(Z)>0$. Choose $s$ as in (3). For $B_q=\{m\ge q\}$ decreasing to $Z$, the eigenvalues $\lambda_3(s,B_q)$ increase to $\lambda_3(s,Z)$. This follows from min–max and compactness of the first three normalized eigenfunctions, since the potentials are bounded and increase pointwise. Thus some finite $q$ also passes the strict penalized test. Equations (1)–(3) then bound the full list using only multiplicities below this $q$.

The ordinary measure criterion $\delta_3(B)>0$ and the stronger quasi-everywhere conclusion use different notions of support. Neither argument asserts the existence of a repeated eigenvalue for the ordinary Laplacian on $Z$.

## Many different chambers must share nearly a chamber's worth of volume

The concentration conclusion also concerns the *same collection of chambers* across many spatial points. For every $\varepsilon>0$, an infinite family of distinct bounded spatial chambers has an infinite subfamily whose **common intersection** has volume at least $W-\varepsilon$.

Take the strongly $L^2$ convergent frames from the preceding proof and pass to a subsequence converging pointwise almost everywhere in all entries. At every such point where a limiting entry is nonzero, every sufficiently late chamber contains the point. Let $E$ be the union of the nonzero sets of the three limiting quasicontinuous representatives. It is quasi-open. Their zero extensions belong to $H^1_0(E)$ by the capacity characterization, so $\lambda_3(E)\le k^2$ and $|E|\ge W$ by the quasi-open variational definition of $W$. Up to a null set, $E$ lies in the liminf of the chosen open chambers. The intersections of the successive tails increase to that liminf. One tail therefore has common volume at least $W-\varepsilon$. The assertion is about volume and does not require an open ball common to all the chambers.

There is an effective finite version for every integer $r\ge2$. Put $V=|\Omega|$, take $0<\eta<1/\sqrt{3V}$, and define
$$
 W_\eta=W\left(\frac{1-\sqrt3\,\eta\sqrt V}
                        {1+\sqrt{3\eta\sqrt V}}\right)^n .
$$
Each actual chamber $A$ has an orthonormal eigenframe $F=(f_1,f_2,f_3)$ as above. Its set $E_\eta=\{\max_i|f_i|>\eta\}\subset A$ has volume at least $W_\eta$. Indeed truncate each $f_i$ by subtracting its signed clipping to $[-\eta,\eta]$. The error has $L^2$ norm at most $\eta\sqrt V$. Testing the eigenvalue equation with the clipped function bounds the squared gradient error by $k^2\eta\sqrt V$. Every unit coefficient combination of the three truncated functions therefore has $L^2$ norm at least $1-\sqrt3\eta\sqrt V$ and gradient norm at most $k(1+\sqrt{3\eta\sqrt V})$. They belong to $H^1_0(E_\eta)$ by zero extension, and min–max and scaling of the third-eigenvalue volume bound give the claim.

Use the first $N$ eigenfunctions of the fixed enclosure, and take $a>0$. Put
$$
 P=\left\lceil(1+2\sqrt3/a)^{3N}\right\rceil,\qquad
 d_N=2a+2\sqrt3\,k/\sqrt{\lambda_{N+1}(\Omega)} .
$$
If there are more than $(r-1)P$ distinct spatial chambers, some $r$ of them have common intersection of volume at least
$$
                   W_\eta-(r-1)d_N^2/\eta^2.                          \tag{4}
$$
The projected triples lie in a Euclidean ball of radius $\sqrt3$ in dimension $3N$, covered by $P$ balls of radius $a$ by the disjoint-ball volume argument. The norm of each projection tail is at most $\sqrt3 k/\sqrt{\lambda_{N+1}}$. Pick $r$ frames in the same ball and compare them to the first. Outside any one of their chambers the corresponding frame is zero almost everywhere, while the first frame has norm above $\eta$ on its own $E_\eta$. Their squared $L^2$ distance is at most $d_N^2$. That chamber thus misses at most $d_N^2/\eta^2$ of the first $E_\eta$. Sum over the other $r-1$ chambers to obtain (4). For fixed $r$ the bound can be brought arbitrarily close to $W$ by choosing $\eta$ small, then $a$ small and $N$ large.

Consequently an upper bound below (4) on the common volume of every $r$ distinct retained spatial chambers limits the whole catalog of realized chambers to $M=(r-1)P$. The full list then has at most $\sum_{j=0}^{\min(b,M)}\binom Mj$ members, with $b=\lceil |G|/W\rceil-1$. The test still applies if different collections of branches are numerous on different parts of $G$. It uses one full far field throughout.
