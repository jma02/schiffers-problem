# Changing the frequency and the incident waves simultaneously

Fix distinct sound-soft obstacles $D_1,D_2$ in $\mathbb R^n$, $n\ge2$, with bounded $C^2$ walls and connected exteriors. Fix $k>0$ and any open ball $B_0$ of finite positive radius. Use the norm $\|\cdot\|_0$ of $L^2(B_0)$. For
$$
       p(x)=\sum_{j=1}^m b_j e^{ik d_j\cdot x},\qquad d_j\in S^{n-1},
$$
write $F_\kappa(p)$ for the difference of the two full complex far fields at wavenumber $\kappa$ with incident field $p(\kappa x/k)$. Thus the coefficients and directions refer to the actual experiment at $\kappa$. The input norm and distances below are all measured at the fixed $k$.

**Theorem 1.** Let $\mathcal N$ be the space of all matching Helmholtz inputs at $k$ that are finite sums of polynomials times real-frequency plane waves. For each fixed finite $m$, uniformly in all coefficients and incident directions,
$$
   \|F_\kappa(p)\|\ \asymp\
           \operatorname{dist}_0(p,\mathcal N)+|\kappa-k|\,\|p\|_0              \tag{1}
$$
for $\kappa$ sufficiently close to $k$. The constants can depend on the pair, $k,m,B_0$. No separation is imposed, and the coefficients may grow without bound as directions coalesce. One may use the full $L^2$ observation norm, that norm on any fixed nonempty open patch of the sphere, or the maximum at **finitely many observation directions** selected in that patch for the pair, $k$ and $m$.

Let $G$ be the unbounded joint exterior and let $h$ be the real Dirichlet multiplicity of $k^2$ in any one nonempty connected component of $E_i\setminus\overline G$, where $E_i$ is either physical exterior. For nested obstacles one may take a component of the gap.

**Theorem 2.** Suppose that two distinct prescribed waves $e_a,e_b$ at $k$ give equal patterns for the two obstacles, allowing $b=-a$. In (1) the comparison space can be replaced by the explicit space
$$
                         S=\operatorname{span}_{\mathbb C}\{e_a,e_b\}
$$
for every finite $m$ if $h=4$, and for
$$
                              m\le 2n-1
$$
if $h=5$. In particular in three dimensions this gives five terms, even in a limit in which some of the five approach the same direction. For $h\le3$ the two-wave equality is impossible. The [fixed-frequency proof](how-fast-two-matching-directions-separate.md) gave three terms in the case $h=5$.

For example, at $h\le5$ in the two-wave case and for $d$ near $a$, $d'$ near $b$,
$$
  \|F_\kappa(ze_d+z'e_{d'})\|\ \asymp\
       |z|\,|d-a|+|z'|\,|d'-b|+(|z|+|z'|)|\kappa-k| .                          \tag{2}
$$
The constants are uniform in both complex amplitudes. Thus moving the directions and phase cannot cancel a frequency change to first order. Here $e_d(x)=e^{ikd\cdot x}$ as in the definition of $p$.

## 1. The frequency derivative cannot be canceled by changing the input

Extend $F_\kappa$ by the same scaling to all entire Helmholtz inputs at $k$ and let $\dot F_k$ be its derivative at $k$. For a matched input $s$ and any entire Helmholtz correction $r$ at $k$,
$$
                      \dot F_k(s)+F_k(r)=0\quad\Longrightarrow\quad s=0.       \tag{3}
$$
This is the argument of [frequency separation for a plane wave](../scratchpad/frequency-separation-any-direction.md) with the entire incident term scaled as above. We include the proof for sound-soft walls.

Let $U_i$ be the total for $s$, and $V_i$ its frequency derivative plus the total for $r$. The exterior solutions depend differentiably on positive frequency. For instance one can solve on a fixed enclosing ball using the outgoing boundary map on its sphere, as in the linked proof. Only fixed smooth entire inputs are differentiated here. Then
$$
      (\Delta+k^2)V_i=-2kU_i,\qquad U_i=V_i=0\ \text{on }\partial D_i .
$$
The matched $U_i$ agree in $G$. The difference of the $V_i$ solves the homogeneous equation there and is outgoing. Indeed on differentiating the outgoing representation outside a fixed sphere the derivative of the kernel multiplies zero undifferentiated difference data on that sphere. The incident derivatives cancel. The zero far field in (3) therefore gives $V_1=V_2$ in $G$.

In any nonempty component $C$ of $E_i\setminus\overline G$ both $U_i$ and $V_i$ belong to $H^1_0(C)$. On its boundary in $E_i$ take limits from $G$ on the other wall, and on the native wall use the boundary condition directly. Truncation of each continuous real component away from zero gives the zero trace even for an irregular $C$. Test the two equations against one another using complex conjugation. This gives $2k\int_C |U_i|^2=0$. By unique continuation $U_i=0$ in $E_i$. The entire incident field $s$ would then be outgoing and hence zero. Distinct solids ensure at least one such component exists. This proves (3).

## 2. A compact family of normalized errors

The [fixed-frequency argument, Sections 1–3](how-fast-two-matching-directions-separate.md) proves that $\mathcal N$ is finite-dimensional. Indeed the matching inputs inject through their total fields into the complexified eigenspace on $C$. It also proves the following compactness statement. For a fixed bound on the number of frequencies and on the degrees of their polynomial factors, inputs of norm one have subsequences converging with all derivatives on compact sets to a polynomial times plane-wave sum of norm one. The limiting degree may increase. The proof uses the monic constant-coefficient ordinary differential equations along the coordinate axes.

Project $p$ orthogonally onto $\mathcal N$ in $L^2(B_0)$, writing the projection as $s$ and the remainder as $r$. The normalized nonzero remainders $r/\|r\|_0$ have compact closure in this topology by the preceding observation, since one fixed finite basis suffices for $s$. No member of the closure matches. It would belong to $\mathcal N$ and be orthogonal to $\mathcal N$.

Set $T=\|r\|_0+|\kappa-k|\,\|s\|_0$, comparable to the right hand side of (1) for $|\kappa-k|\le1$. When $T>0$ consider
$$
           \frac{F_\kappa(p)}{T}
          =F_\kappa(r/T)+\frac{F_\kappa-F_k}{\kappa-k}
                                      \left(\frac{(\kappa-k)s}{T}\right),     \tag{4}
$$
using the derivative at equality. As $\kappa\to k$ the possible limits have the form $F_k(r_*)+\dot F_k(s_*)$, where $s_*\in\mathcal N$ and $\|r_*\|_0+\|s_*\|_0=1$. If nonzero, $r_*$ is a multiple of a normalized limiting remainder. This uses continuity of scattering on smoothly converging incident data near the walls and differentiation only on the fixed finite-dimensional space $\mathcal N$. The convergence of far fields is uniform in observation direction.

The limit family using these compact sets is compact, and none of its elements is zero by (3) and the remainder property. The same is true on every nonempty open observation patch by real analyticity. The observation norms thus have positive lower and finite upper bounds. For the finite version cover this compact family by the open sets of patterns nonzero at a chosen observation point of the patch and take a finite subcover. The maximum at those points has positive minimum. The bounds persist near $k$ by the subsequence argument (4). When $T=0$ both sides vanish. This proves (1).

## 3. How many coalescing waves can give a real field with a closed zero wall?

**Lemma.** A nonzero real limit of sums of at most $2n+1$ plane waves at $k$, with convergence on compact sets with all derivatives, cannot vanish on the whole boundary of a nonempty bounded $C^2$ solid.

**Proof.** Allow complex coefficients before passing to the limit. Group the frequencies $\xi_j=kd_j$ of the sequence according to their limits $\xi$, passing to a subsequence first. Let $m_\xi$ count the slots in a group, including repeats. For each group take orthonormal bases in $L^2(B_0)$ for the span of its exponentials, passing to fixed dimensions and then to convergent bases by the compactness in Section 2. Every limiting basis element has form $e^{i\xi\cdot x}P(x)$ with $P$ a polynomial. Indeed for any real vector $v$ the group satisfies the equation with operator $\prod_j(v\cdot\nabla-i v\cdot\xi_j)$ over its slots. On passage to the limit this says that every directional derivative of order $m_\xi$ of the demodulated function vanishes. The limiting bases for distinct $\xi$ are independent by independence of polynomial exponentials, for instance by restriction to generic lines. Their combined Gram matrices thus have uniformly bounded inverses. The limit of the given sums lies in the span of the limiting bases.

For one group let $V_\xi$ be the complex polynomial space after removing the exponential, with $d=\dim V_\xi\le m_\xi$. This space contains the constants, is closed under all partial derivatives and is invariant under
$$
                                P(x)\mapsto\overline{P(-x)} .                  \tag{5}
$$
Indeed differentiation and conjugation combined with reversal of $x$ preserve each original span. Limits of converging elements lie in the limiting span by orthonormality and convergence of the bases. After removing the exponential the derivative differs only by a scalar multiple of the identity. Differentiating a nonzero polynomial to its top degree supplies the constants.

The following dimension count uses (5) to keep the directions **real**. For a derivative-invariant subspace $V$ with (5), the complex span of the gradients $\nabla P(0)$ for $P\in V$ is conjugation invariant and hence is the complexification of a real subspace $L$. If $V$ contains the constants then $\dim_{\mathbb R}L\le\dim_{\mathbb C}V-1$. Whenever $v\perp L$, the derivative $\partial_v P$ vanishes identically for every $P\in V$, since all its derivatives at zero vanish by applying the same statement at zero to derivatives of $P$.

For $V=V_\xi$ with $d\ge2$ also consider the span $V'$ of all first partial derivatives of its elements. This space has (5), is derivative invariant, contains constants and has dimension at most $d-1$ because the maximal degree drops. Its corresponding real gradient space $L'$ has dimension at most $d-2$. For $v\perp L'$ every $\partial_v P$ for $P\in V_\xi$ is constant, since its gradient is zero.

Now consider the actual real limit. Its nonzero frequencies occur in opposite pairs, with conjugate polynomial factors. From each used pair choose the side with fewer slots. Let the counts on those sides be $m_1,\ldots,m_l$. Then
$$
                         m_1+\cdots+m_l\le n.                                 \tag{6}
$$
For each chosen side, the corresponding pair depends only on the projection onto the span of its frequency and its $L$, of dimension at most $d\le m_j$. If some chosen space has $d\ge2$, use $L'$ instead for that one side. The total dimension of all these spans is at most $n-1$. Along a nonzero real direction orthogonal to all of them the entire real sum is affine. The other pairs are constant on such lines, and for the selected pair its polynomial is affine there and its exponential constant. An affine function on every such line that vanishes on the whole wall vanishes inside the solid by using the two endpoints of each material interval. Analyticity gives a contradiction.

It remains that all chosen spaces have dimension one, so all polynomial factors are constant. If the frequency representatives fail to span $\mathbb R^n$, a line of constancy gives the same contradiction. Otherwise (6) leaves exactly $n$ independent representatives. An invertible affine change of variables gives the sum
$$
                        \sum_{j=1}^n A_j\cos y_j,\qquad A_j>0 .
$$
If the smallest amplitude is strictly less than the sum of the others, every point of positive value can be joined in the positive set to infinity. Move the coordinates successively to nearest maxima, then let one coordinate of smallest amplitude run freely. The same holds for the negative set by using minima. A nonzero interior point of the solid cannot have such a path because its boundary is zero. The only remaining case is two equal amplitudes in dimension two. Factoring the cosine sum gives two locally finite families of straight lines. A compact smooth boundary component cannot be contained in them, since its tangent line would have only two possible directions and by continuity would be constant. This proves the lemma.

**Corollary for one obstacle.** For a single fixed obstacle in the same class, the norm of the scattered far field from any real-valued sum of at most $2n+1$ plane waves at $k$ is bounded below by a positive constant times $\|p\|_0$. The complex coefficients need not be bounded. Otherwise normalize the inputs to norm one. Compactness gives a nonzero real limit with zero far field. Rellich's lemma and the boundary condition give a zero wall for that limit, contradicting the lemma. The finite-observation argument of Section 2 applies as well. This concerns zero scattering by one obstacle. Equality of two nonzero scattered fields is a separate condition.

## 4. Application to the two prescribed waves

For $h=4$ the [real dimension count, Section 2](how-fast-two-matching-directions-separate.md) gives $\mathcal N=S$. When $h=5$ the only possible larger space is $S$ plus one complex dimension generated by a real field vanishing on both entire walls. In brief, if $r=\dim_{\mathbb C}\mathcal N$ and $r_0$ is the dimension of its subspace giving zero scattering at both solids, then $2r-r_0\le h$ by real independence modulo fields with zero scattering. Also $r-r_0\ge2$ by independence of the two scattered fields. Equality $r=3$ therefore requires $r_0=1$, and conjugation preserves this zero-scattering subspace.

Repeat Section 2 projecting onto $S$. A normalized remainder is now a limit candidate built from at most $m+2$ plane waves, with the slots $a,b$ always present, even if their coefficients are zero. If a limit matched, it would be a unit vector orthogonal to $S$ in the larger space just described. Subtracting a fixed element of $S$ and multiplying by a nonzero constant gives a nonzero real field vanishing on the walls. These operations can be performed on the approximating sums using the same two reserved slots. Since $m+2\le2n+1$, this contradicts the lemma. Thus the compact family of remainders again contains no match, proving Theorem 2.

Finally the distance of $ze_d+z'e_{d'}$ to $S$ is comparable to $|z||d-a|+|z'||d'-b|$ locally by the first variations $ik(v\cdot x)e_a$, $ik(w\cdot x)e_b$, independent modulo $S$ for the two tangent spaces. This is [equation (8) and its proof](how-fast-two-matching-directions-separate.md). The input norm is comparable to $|z|+|z'|$ there by independence at the two distinct directions. This proves (2).

**What worked.** Counting the directions on which each limiting polynomial can depend saves one real dimension when a higher-order term occurs. This keeps the estimate uniform even under collisions of incident directions. The inhomogeneous wave equation then separates a frequency change from every incident correction.

**Where this stops.** These are local estimates in frequency for a fixed pair. Neither the observation set nor the constants are uniform over all obstacle pairs. The argument does not exclude equality for the two original directions at $k$.

[Checks](check_simultaneous_changes.py) test colliding directions, real gradient dimensions and the cosine argument in several dimensions.
