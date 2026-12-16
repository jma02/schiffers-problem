# When repeated changes cost four eigenfunctions per copy

This note considers an attempt to match two prescribed sound-soft plane waves by making the same change at several locations. It allows opposite incidences and treats repeated spacings between the locations. The new constraint is a simultaneous one on the gap, the smaller solid and the larger solid.

Fix $k>0$ in $\mathbb R^N$, $N\ge2$. Take nonempty bounded open $K,W$ with $C^2$ boundaries and connected exteriors, $\overline K\subset W$, with $W$ and $C=W\setminus\overline K$ connected. Write $T$ for a finite set of $m\ge2$ translation vectors. The copies $\overline W+s$ for $s\in T$ are pairwise disjoint. Compare
$$
 D_K=A\cup\bigcup_{s\in T}(K+s),\qquad
 D_W=A\cup\bigcup_{s\in T}(W+s).                                  \tag{1}
$$
Here $A$ is empty or an additional bounded sound-soft obstacle separated from all the closed larger copies, with $C^2$ boundary and connected exterior. Require both obstacles in (1) to have connected exteriors.

Let $E$ be the exterior of $D_K$. We use the following separation and access conditions with $\Delta=T-T$.

* The sets $\overline K+v$ for distinct $v\in\Delta$ are pairwise disjoint and disjoint from $\bigcup_{s\in T}(\overline A-s)$.
* The unbounded component of $\bigcap_{s\in T}(E-s)$ contains $C$ and a thin exterior collar of every $\overline K+v$, $v\in\Delta$.

For $A=\varnothing$ the first condition implies the second by detouring around excluded components in thin exterior collars. Each copy with nonzero shift $s-t$ misses $\overline W$ because $\overline W+s$ and $\overline W+t$ are disjoint. No disjointness of the translated background sets from each other is needed. For example, with no background the hypotheses hold for any prescribed finite shape of the set of centers after sufficiently large dilation.

Set
$$
 r=\max_{v\ne0}\#\{s\in T:s+v\in T\},\qquad 1\le r\le m-1.
$$
For any open set $B$ below let $h_B$ denote the real Dirichlet multiplicity of $k^2$ in $B$, zero if it is not an eigenvalue. Use
$$
             h_*=\min\{h_B:B=W\text{ or }B\text{ is a connected component of }K\}.
$$

**Theorem.** Suppose two distinct directions $d_1,d_2$ give equal full complex far fields for the two obstacles in (1). Then
$$
              h_C\ge 4m-2r,\qquad
              h_C<4m\quad\Longrightarrow\quad h_*\ge 4(m-r).       \tag{2}
$$
More precisely either the $2m$ translated patterns in (3) below are independent, in which case $h_C\ge4m$, or there are at least $4(m-r)$ independent real Helmholtz solutions on a neighborhood of $\overline W$ vanishing on both $\partial K$ and $\partial W$. The **same** solutions work in all the interiors in the definition of $h_*$. In this latter case there are at most $r$ independent complex far fields radiated by the individual smaller copies, after translating each back to the reference position.

The bounds for several arrangements follow directly.

| Locations | Necessary $h_C$ | Necessary $h_C$ when $h_*<4(m-r)$ |
|---|---:|---:|
| Two distinct locations | $6$ | $8$ |
| Three noncollinear locations | $10$ | $12$ |
| No repeated nonzero directed difference | $4m-2$ | $4m$ |
| Equally spaced locations on a line | $2m+2$ | $4m$ |

Thus a row of many copies cannot exploit repeated spacings to save even one gap eigenfunction when, for example, one component of $K$ has multiplicity at most three. Neither incident direction is chosen from data.

## 1. The global and local patterns

Let $U_j=e^{ik d_j\cdot x}+w_j$ be the two total fields of $D_K$, with scattered far fields $F_j$. By the boundary condition and Rellich's lemma, each $U_j$ vanishes on $\partial(K+s)$ and $\partial(W+s)$ for every $s$. Let
$$
     e_s(\theta)=e^{ik\theta\cdot s},\qquad
     b=\dim_{\mathbb C}\operatorname{span}
          \{ e_s F_j:s\in T,\ j=1,2\}.                              \tag{3}
$$
These are precisely the scattered far fields of $U_j(x+s)$, with no normalization of their incident phases.

Write $w_{j,t}$ for the part of the outgoing correction radiated from the smaller copy at $t$, translated back to the origin. Concretely, using the fundamental solution for $-(\Delta+k^2)$ and normals pointing out of the material, this is
$$
    w_{j,t}(x)=-\int_{\partial K}\Phi_k(x,y)
                          \partial_\nu U_j(y+t)\,dS_y.
$$
Denote its far field by $G_{j,t}$. Including the analogous layer $w_{j,A}$ on the background, we have
$$
 U_j(x+s)=e^{ikd_j\cdot(x+s)}+w_{j,A}(x+s)
                  +\sum_{t\in T} w_{j,t}(x-(t-s)).                 \tag{4}
$$
This follows by extending $U_j$ by zero in the material and applying the Helmholtz operator distributionally, then using outgoing uniqueness. Put
$$
            l=\dim_{\mathbb C}\operatorname{span}
                          \{G_{j,t}:t\in T,\ j=1,2\}.
$$

Choose $b$ of the translated totals with independent scattered patterns. The $2b$ real and imaginary parts are independent in $C$. Indeed a real relation is the real part of a complex combination. It continues to infinity by the access assumption. Its real incident sum tends to zero and is identically zero by averaging the squared modulus over expanding balls. A purely imaginary outgoing correction is also incoming and hence zero, contradicting independence. Therefore $h_C\ge2b$.

Among the $b$ selected totals take the kernel of the map sending each one to its central radiation $G_{j,s}$ in (4). This has complex dimension at least $b-l$. Its elements extend as Helmholtz solutions across $\overline K$ to a neighborhood of $\overline W$. In fact the terms at $t=s$ sum to an outgoing solution of zero far field, zero everywhere outside $\overline K$ by connectedness. Delete them. All remaining sources in (4) are separated from $\overline W$ by the original geometry in (1). The resulting functions vanish on both walls by continuity. The real and imaginary parts of a complex basis are independent in $C$ by the same argument with the selected patterns. Their restrictions remain independent in **each** component of $K$ and in $W$ by unique continuation through the connected $W$. Consequently
$$
                        h_C\ge 2b,\qquad h_*\ge 2(b-l).             \tag{5}
$$

## 2. Why a global relation bounds the local radiation

We need two finite counts,
$$
             b\ge2m-r,\qquad b<2m\quad\Longrightarrow\quad l\le r.  \tag{6}
$$
The first is the [translated copies bound](repeated-regions-and-rigid-motions.md). The new point is the second. A single relation of the measured patterns gives a relation at **each displacement separately**. Counting how many linearly independent coefficient lists can solve these local equations gives an upper bound on $l$.

Take any nonzero relation
$$
        P F_1+Q F_2=0,\qquad
        P=\sum_{s\in T}p_s e_s,\quad Q=\sum_{s\in T}q_s e_s.          \tag{7}
$$
Here $F_1,F_2$ are independent. Indeed by Rellich a nontrivial incident combination would vanish on the whole boundary of $D_K$, impossible by dividing by one plane wave and following lines perpendicular to $d_1-d_2$ to the boundary. Hence $P,Q$ are both nonzero and not proportional, using also analyticity of the far fields.

The corresponding sum of **scattered** fields in (4) vanishes on the unbounded aligned exterior by Rellich. At each $v\in\Delta$ the part supported at $\overline K+v$, after translating back, is
$$
       W_v(x)=\sum_{\substack{s,t\in T\\t-s=v}}
                       \big(p_s w_{1,t}(x)+q_s w_{2,t}(x)\big).
$$
It agrees on an exterior collar of $\overline K$ with the negative of the translated sum of all remaining terms. This latter expression is a free solution on a neighborhood of $\overline K$ by separation. Gluing to $W_v$ outside gives an entire outgoing solution, hence zero. Its far field therefore gives
$$
       \sum_{t-s=v}\big(p_s G_{1,t}(\theta)+q_s G_{2,t}(\theta)\big)=0
                  \qquad(v\in\Delta,\ \theta\in S^{N-1}).           \tag{8}
$$
No separation of the radiation of the different translated backgrounds from each other is used.

Here is the finite count in detail. Use formal symbols $X^s$ for translation vectors, with $X^s X^t=X^{s+t}$. Finite sums can be identified with functions on the sphere by $X^s\mapsto e_s$. Indeed take a unit vector $a$ separating all the exponents by their dot products and a perpendicular unit vector $a'$. A linear identity on the sphere continues along $\theta=a'\cos z+a\sin z$. At $z=-iy$, as $y\to+\infty$, the term with largest dot product with $a$ dominates. Removing it and repeating gives all coefficients zero.

Consider the space of pairs $H,L$ of formal sums supported on $T$ or, for a separate application, both on $-T$, satisfying
$$
                         P H+Q L=0 .                              \tag{9}
$$
For this equation interpret $P,Q$ as formal sums. Order vectors by a generic real linear functional, injective on the additive group generated by $T$. Such a choice exists by avoiding countably many hyperplanes, or just separate the finitely many vectors needed for the products. The leading exponent $\lambda$ of a product is the sum of the two leading exponents. In particular there are no zero divisors. Choose a scalar $c$ so that $\lambda(P-cQ)\ne\lambda(Q)$, canceling the leading term if necessary, and taking $c=0$ if they already differ. Since $P,Q$ are not proportional, $P-cQ$ is nonzero. By (9),
$$
         (P-cQ)H=-Q(L+cH),\qquad
         \lambda(L+cH)=\lambda(H)+\lambda(P-cQ)-\lambda(Q)
$$
for every nonzero solution. Projection onto $H$ is injective. Row reduction gives a basis with distinct $\lambda(H)$, all translated by the same nonzero vector into the same support set. There are at most $r$ of these. This proves the dimension bound $r$ for (9).

For fixed $\theta$, (8) is exactly (9) with
$$
           H=\sum_t G_{1,t}(\theta)X^{-t},\qquad
           L=\sum_t G_{2,t}(\theta)X^{-t}.
$$
Indeed the coefficient at $-v$ in the product sum is the left side of (8). The dimension of the span of these coefficient lists over all $\theta$ is $l$. Their annihilator consists precisely of the relations among the $2m$ angular functions. This proves $l\le r$.

For completeness, if $P'F_1+Q'F_2=0$ is any other relation, eliminating the patterns gives $PQ'-QP'=0$ on the sphere by analyticity, hence as a formal identity. Apply (9) with $H=Q'$, $L=-P'$ and support $T$. The space of global relations has dimension at most $r$, giving $b\ge2m-r$. This proves (6). Combining (5) and (6) gives (2) and its assertion about common interior solutions.

**What worked.** The same translation equation bounds the space of global relations and the space of local radiation. A dependence gives a large subspace of combinations of the translated total fields with zero radiation from the central copy. Those combinations solve the free equation across the smaller copy, so independence in the gap now has an interior cost as well.

**Where this stops.** If the displaced obstacles overlap or screen the collars from infinity, (8) need not follow by this argument. The bounds do not rule out a gap with sufficiently many eigenfunctions. For a single changed location they give no improvement.

[Checks](check_repeated_copies.py) build the displacement equations with exact integer entries, including repeated and nonrepeated differences.
