# A boundary flux bound for forced planar nodal components

Let $\Omega=B_c\setminus K$ be a bounded planar fluid region with Dirichlet boundary, and let a real $w\in H^1_0(\Omega)\cap C(\overline\Omega)$ solve
\[
                 (-\Delta-k^2)w=g,\qquad g\in L^2(\Omega).
\]
Assume its continuous representative is zero on every boundary point. Suppose $w$ is $C^1$ up to the outer circle in a material-free collar. Write $q=\partial_\nu w$ there, with $\nu$ directed out of $B_c$. No regularity of an interior nodal set is required.

## The unsigned wall flux of one component

For each connected component $A$ of $\{w\ne0\}$, let $s_A$ be its sign. Extend $f_A=s_Aw\,1_A$ by zero to the whole plane. Then $f_A\in H^1_0(\Omega)$ and
\[
              \mu_A=\Delta f_A+(k^2|w|+s_Ag)1_A
\]
is a nonnegative Radon measure supported in $\overline\Omega$. Its exact mass is
\[
                     \mu_A(\mathbb R^2)=\int_A(k^2|w|+s_Ag).
\]

Indeed the positive superlevels $\{f_A\ge t\}$ for $t>0$ are compactly contained in $A$. Continuity, the zero boundary trace and the fact that the interior boundary of $A$ lies in $\{w=0\}$ prove compact containment. The truncations $(f_A-t)_+$ extend by zero with gradient $s_A1_{\{f_A>t\}}\nabla w$ and converge in $H^1$ to $f_A$. For any smooth compactly supported $\zeta\ge0$, test the weak equation for $s_Aw$ with $\zeta\min(f_A/\epsilon,1)$. The truncation derivative contributes a nonnegative gradient-square term. Dropping it and passing to the limit gives
\[
         \int\nabla f_A\cdot\nabla\zeta\le\int_A(k^2|w|+s_Ag)\zeta.
\]
A positive distribution is a Radon measure. Testing with a function equal to one on a neighborhood of $\overline B_c$ gives the asserted mass.

At any rim point where $q\ne0$, a short connected inner collar has one nonzero sign. It belongs to a unique component $A$. On that open rim arc, integration by parts gives $\mu_A=|q|\,ds$ on the rim. The other components contribute zero there. The set where $q=0$ has zero $|q|\,ds$ measure. Consequently, for any family $\mathcal I$ of components, the unsigned rim flux on the arcs belonging to that family satisfies
\[
 \int_{\mathrm{arcs}(\mathcal I)}|q|\,ds\le
       \sum_{A\in\mathcal I}\int_A(k^2|w|+|g|).
\]

Fix $\delta>0$. Call $A$ inactive when $\|w\|_{L^2(A)}\le\delta^{-1}\|g\|_{L^2(A)}$. Disjointness and Cauchy–Schwarz bound the inactive rim flux by
\[
                   |B_c|^{1/2}(k^2/\delta+1)\|g\|_{L^2(\Omega)}.
\]
Each active zero extension has Rayleigh quotient at most $k^2+\delta$ by testing with $s_A f_A$. The active extensions have disjoint supports and orthogonal gradients, so their number is at most $M=N_{\le k^2+\delta}(B_c)$.

## Active signs and Fourier moments

Ignore inactive arcs and read the active component labels cyclically wherever $q\ne0$. Two distinct active labels cannot alternate in four positions. Disjoint paths in the two components would otherwise join alternating boundary points in the planar disk. The paths can be completed to their boundary endpoints in the sign-preserving collars, regardless of the holes in the fluid. A linear word on $l$ labels without adjacent repeats or alternating $ABAB$ has length at most $2l-1$. For a proof, split at the occurrences of its first label. The nonempty intervening blocks have disjoint alphabets, including the final block; induction gives the bound. In a reduced cyclic word on $l>1$ labels, splitting at one label gives nonempty disjoint-alphabet gaps and the sharper bound $2l-2$. One label gives no sign changes. Applying this to every finite sample shows that the signed active measure has at most $\max(0,2M-2)$ sign changes around the circle.

For any real signed active measure $\sigma$ with $2h$ sign changes, let $m_j=\int z^j\,d\sigma$, $z=e^{i\theta}$. When $h=0$, $|m_n|\le |m_0|$. Otherwise take sign dividers $\xi_l\in S^1$ in cyclic order and put $\Pi(z)=\prod_{l=1}^{2h}(z-\xi_l)$. A unit complex multiple of $z^{-h}\Pi(z)$ is real on $S^1$ and has the sign of $\sigma$ on its support. Thus
\[
           \int|\Pi|\,d|\sigma|\le 2^{2h}\max_{|j|\le h}|m_j|.
\]
Polynomial division $z^n=\Pi Q_n+R_n$ at $n\ge 2h$ gives $\deg R_n<2h$. The quotient coefficients are complete homogeneous symmetric polynomials in the $2h$ unit roots. Their absolute sum is at most $\binom{n}{2h}$, by the coefficients of $(1-t)^{-2h}$ and the hockey-stick identity. The coefficient sum for $R_n$ is at most $1+2^{2h}\binom{n}{2h}$. Hence
\[
        |m_n|\le\left(1+2^{2h+1}\binom{n}{2h}\right)
                              \max_{|j|<2h}|m_j|.
\]
Conjugation covers negative orders. The constants are independent of the separation between sign dividers. Adding the inactive measure costs at most its total variation at every order, including the low moments used on the right. This gives a geometry-independent polynomial tail for the conormal of the forced Dirichlet correction in terms of its low modes and $\|g\|_2$.

## Constants for a circular cutoff

Scale to $k=1$. Take $A=\max(1,kR)$, $c=64A$, $M=\lceil c^2\rceil$, $N=16M$, $m=4N$, and $t=N/A$. The real nodal count with $\delta=1$ is at most $M$: the disk is contained in the square of side $2c$, whose Dirichlet modes below or at two have positive integer labels with $p^2+q^2\le8c^2/\pi^2<c^2$. For unnormalized $L^2$ area norms, division of the inactive rim flux by $2\pi c$ bounds the inactive real angular moments by $\|g\|_2/\sqrt{\pi}$. Apply the moment estimate to each real quadrature. When the conormal of the complex correction has vanishing moments at every signed order $|j|\le N$, this gives the convenient bound $|q_n|\le 2^{2M+|n|+4}\|g\|_2$.

To arrange those vanishing moments, use the exact incident field and the exact scattered modes through $N$ in the exterior lift, and extend every higher scattered rim value regularly by $J_n(r)/J_n(c)$. Only the latter orders require a nonzero denominator. They are positive at $c$ by the alternating series since $n>16c^2$. The cutoff suppresses all singular modes near the material. For standard complex Fourier coefficients of the unscaled rim derivative, the Wronskian gives $b_n/J_{|n|}(c)=\pi c q_n/(2i)$ for $|n|>N$, with outgoing expansion in $H_{|n|}^{(1)}$. Here $b_n$ denotes the corresponding scattered coefficient.

For $n>16c^2$, let $T=(2/c)^n(n-1)!$. The Schläfli integral for $Y_n(c)$ gives $|H_n^{(1)}(c)|\le5 T$. In its positive-exponential term set $y=e^s$ and split at $y=c$. The part below $c$ is at most $c^n/n$, whose ratio to $T$ is at most $(e/32)^n$. On $y\ge c$ use $\exp(c/(2y))\le e^{1/2}$ and the gamma integral to bound the remaining part by $e^{1/2}T$. The negative-exponential term contributes at most $1/n$ and the angular integral at most $\pi$ before its normalization. Here $T\ge1$, and $|J_n(c)|\le1$ by the integer-order angular integral. The alternating $J_n$ series and $J'_n=nJ_n/r-J_{n+1}$ consequently give
\[
 |H_n(c)J_n(r)|\le 5(r/c)^n/n,\qquad
 |H_n(c)J'_n(r)|\le 5(r/c)^n\left(\frac1r+\frac{r}{2n(n+1)}\right)
\]
for $2A\le r\le3A$. [Schläfli integral](https://dlmf.nist.gov/10.9.E7) · [Integer-order angular integral](https://dlmf.nist.gov/10.9.E2)

For the cutoff $3s^2-2s^3$ on $s=(r-2A)/A\in[0,1]$, joined to constants on both sides, $|\chi'|\le1.5/A$, $|\Delta\chi|\le7/A^2$, and the square root of the transition area is below $4A$. Each signed high lifted mode and its radial derivative are bounded by $10c\,|q_n|(r/c)^{|n|}/|n|$ and $20c\,|q_n|(r/c)^{|n|}/r$ respectively. Its forced $L^2$ contribution is at most $25{,}600\,|q_n|(3/64)^{|n|}$. The high sum is thus bounded by
\[
      2^{20}2^{2M}\sum_{n>N}(3/32)^n\|g\|_2<\tfrac12\|g\|_2 .
\]
Both signs and the factor $2^4$ from the rim moment estimate are included.

Write $S^2=\sum_n|b_n|^2$. For low scattered orders the recurrence bounds $|H_j(r)|$ by $\max(|H_0(r)|,|H_1(r)|)$ times $\prod_{l=1}^{j-1}(1+l/A)\le t^N$. The product estimate is the arithmetic-geometric mean bound and $t\ge2^{16}$. The two initial moduli are below one for $r\ge2$ by Nicholson monotonicity or their certified values at $2$. The recurrence with the *previous* order gives $|H'_j(r)|\le(1+N/(2A))t^N$ through $N$, including $j=0$ via $H'_0=-H_1$. Cauchy–Schwarz over the $2N+1$ coefficients bounds the incident and low forcing by
\[
      [40+(40+6N/A)\sqrt{2N+1}\,S]t^N
              \le 2^{10}N^2(1+S)t^N .
\]

Absorb the high contribution, apply the rim moment bound and the alternating-series estimate $J_n(c)\le(c/2)^n/n!$. This gives
\[
 |b_{\pm n}|\le 2^{16}c N^2 2^{2M} t^N \frac{c^n}{n!}(1+S),\qquad n>N .
\]
At $n=m+1$, the product $t^N c^n/n!$ is bounded by $t^N(48/t)^{4N}\le2^{-24N}$. Also $2^{2M}=2^{N/8}$ and $2^{16}cN^2<2^N$. The first high envelope beyond $m$ is therefore at most $(1+S)/8$ per sign. The bare envelope ratio is at most $c/(m+1)$. The optical identity now gives $S^2\le\sqrt{2m+1}\,S+(1+S)/2$ and $S\le\sqrt{2m+1}+2$.

For $r\ge64(m+1)^2$, $\sqrt r\,|H_j(r)|<1.1$ through order $m+1$. Indeed $r|H_0(r)|^2\le2/\pi$, while $r|H_1(r)|^2$ decreases and $|H_1(1)|<1$. These follow from the Nicholson formula and the convergent series at one. The recurrence increases the bound by at most $\prod_{l=1}^m(1+2l/r)\le\exp(m(m+1)/r)$. Beyond $m+1$ each Hankel-weighted envelope ratio is at most $c/(m+1)+2c/r\le2c/(m+1)$ by the recurrence and monotonicity in order. The low and high sums then give $|u^s(r,\theta)|\le4(m+1)/\sqrt{r}$, which is at most $1/2$ in this whole region. Finally $64(m+1)^2\le 64(262209)^2 A^4<5\cdot10^{12}A^4$. [Monotonicity and tail estimates](162-trace.py)
