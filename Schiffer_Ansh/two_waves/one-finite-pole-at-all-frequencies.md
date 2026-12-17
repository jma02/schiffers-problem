# One finite pole at every frequency

Use the planar setting of [the theorem without a derivative test](two-nonparallel-waves-without-a-derivative-test.md). Thus $G$ is the exterior of $m\ge2$ disjoint closed disks, $f$ is rational and regular and one-to-one on the closed exterior, with $f(z)=az+O(1)$ at infinity, $a\ne0$. The finite poles of $f,f^\#$ are simple, lie inside open reflected tiles and have pairwise distinct projections to the double $Z$ away from its two infinities. Let $D$ have exterior $f(G)$ with infinity omitted.

**Theorem.** Suppose $f$ has **one finite pole**. For any fixed $k>0$ and any two prescribed nonparallel directions $d_1,d_2$,
$$
 u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
                 \quad(\hat x\in S^1,\ j=1,2)
 \quad\Longrightarrow\quad D=D'
$$
against every bounded sound-soft $C^2$ competitor with connected exterior. More generally allow any finite number of poles provided at most **two** of their projections, counting the conjugate map too, pass the necessary neighbor tests (1)–(2) and the extra sine condition when applicable in the linked theorem.

The problem with an intermediate pole is that it can produce growth of order $\exp(C\sqrt{|X|})$ even with a bounded final argument. We keep precisely this half power. One extra order at finitely many possible ordinary translations then gives enough independent functions on $Z\times Z$ to deal with two auxiliary punctures. For the resulting compact curve we show separately that **no number** of auxiliary punctures can occur opposite an ordinary infinity.

## 1. The height bound

Suppose an off-wall common zero arc exists as in Section 1 of the linked theorem. Use its notation and the same four signed fields, projections $P,Q$ and path cost $M$. Take any two lifts where the first reaches a reflected ordinary end with large coordinate $T$, the second an auxiliary end with large coordinate $X$ but bounded final argument. Set $h=\log|T|,\ j=\log|X|$. Uniformly in these lifts on their simultaneous deep parts,
$$
                         h\le j/2+C\log(2+M).                              \tag{1}
$$
This bound can be obtained directly from the integral equations. On the auxiliary radial segments each edge in (1)–(2) of [the intermediate pole lemma](passing-through-one-intermediate-pole.md) has at most one large coordinate, namely $X$. By Section 2 of [the rational image theorem](rational-images-of-several-disks.md) the finite coordinates are uniformly bounded with radial derivatives at most $C/r^2$ for $r=|X|$ above a fixed cutoff. The compact sources have log bound $\mathcal P(M)+C\sqrt r$, with polynomial $\mathcal P$ and fixed constants.

Here are details making the dependence on the length of the walk explicit. Use a radial supremum norm with factor $e^{-K\sqrt r}$, $K\ge K_0$. For a bounded differentiated coordinate the integral kernel has upper bound
$$
              C r s^{-2}\exp(C\sqrt{(r-s)/s}), \qquad r\ge s\ge r_0 .
$$
For $s\le r/2$ the weighted bound integrates to at most $C r e^{-c K\sqrt r}/r_0$ for large fixed cutoffs. On $s\ge r/2$ use $C/r$ for the unweighted kernel and $\sqrt r-\sqrt s\ge(r-s)/(2\sqrt r)$. The weighted integral is $O(1/(K\sqrt r))$. For a large differentiated coordinate compose on the right with the inverse constant convolution at the limiting other argument. The remaining integral kernel is $O(1/r)$ by (1) of the intermediate pole lemma, since the other argument now has size $O(1/r)$. It has the same small norm. Thus these reduced operators and their inverses are uniformly bounded after increasing $r_0,K_0$.

For a constant convolution or its inverse the unweighted kernel is at most $C\exp(C\sqrt{r-s})$ by the kernel series. It maps the norm at $K$ to the norm at $K+C'$ with uniformly bounded operator norm, by choosing $C'>C$ and using $\sqrt{r-s}\le\sqrt r$. This allows for the integral length $r$. Consequently after $O(M)$ transfers the final trace has positive log bounded by
$$
                         \mathcal P(M)+C(1+M)\sqrt{|X|}.
$$
The bound also applies to its contribution in the final characteristic formula because both actual arguments are bounded. Choose a signed wave growing at rate at least $c|T|$ on the first side and use (3) in the linked theorem. This proves (1). For an auxiliary projection failing the tests we have the stronger $h\le C\log(2+M)$ by Sections 1–2 there.

## 2. An obstruction on compact curves

For this section allow **arbitrarily many** auxiliary projections passing the tests. Suppose the projected germ lies on a compact analytic curve in $Z\times Z$, and work on its compact normalization. At any point $q$ where $P$ has an ordinary puncture value, $Q$ must reach a puncture too, by the change of paths and (4) in the linked theorem. We exclude an auxiliary value for $Q$.

Write $r,s$ for the pole orders of $T,X$ at $q$ in a local parameter. Arrange paths so that the first list is nonempty and the second ends at a finite vertex. Section 2 of the linked theorem applies here with $q$ there (the height ratio) replaced by $r/s$. In fact no measure selection is needed. In a local coordinate $u$ with $X=u^{-s}$ we have
$$
                  T=a_* u^{-r}(1+O(u)),\qquad a_*\ne0 .
$$
On a fixed access take $v=\log X$ with $u=e^{-v/s}$ by choice of branch. Every point of a sufficiently far right half-plane is available by analytic continuation around the puncture, with $\log T=(r/s)v+\text{constant}+O(e^{-\Re v/s})$. This supplies the centers and all scales of that section with bounded initial angles. Its proof gives $r/s=1/2$, and for any one incident coefficient $A$ on the starting half of $T$,
$$
                  b_C-b_B=-\frac{A^2}{4p}\lim_{q}\frac{T^2}{X}             \tag{2}
$$
for some neighbor $B$ of the auxiliary pole. Here $C$ is the first neighbor on the simple path from the pole vertex to the final vertex. The limit is the same nonzero number for every change of access. This follows also directly from (14) of the rational image theorem, since $T/\sqrt X$ tends to a square root of that limit. Signs and windings disappear on squaring.

Every neighbor $C$ is possible in (2). To justify this, stop close to $q$ before the terminal approach, on the chosen starting halves. First make the $P$ list long. Now change the $Q$ path by a high power of a loop whose reduced word, **read from the end**, begins with a prescribed finite reduced string. If $C$ points away from the root use the string from the root to the pole vertex and then to $C$. If $C$ points back take a first edge different from the one to the pole. The tree definition of the exit then gives the required $C$ in either case. For $m\ge3$ extend the string to an even cyclically reduced word by adding letters different from the previous letter and finishing with a letter also different from the first. For $m=2$ use the alternating word of even length. Realize this word in reverse order on the double by crossing the indicated seams and joining across each half, avoiding the finitely many extra forbidden and branch values. A positive power lifts to a closed loop on the normalization by finiteness of $Q$. Additional powers leave an arbitrarily long prescribed initial part of the repeated word when read from the end, since cancellation against the old path is bounded by its length. Under $P$ this same loop has empty reduction or has even nontrivial reduction with powers of unbounded length. In the first case the nonempty list is unchanged and in the second it is nonempty for high powers. The short terminal segments can be chosen without seam crossings.

But (2) now says subtraction of a fixed nonzero number sends the finite nonempty set of neighbor values into itself, impossible by iteration. This excludes every auxiliary value opposite an ordinary one. The argument also works with $P,Q$ reversed. Consequently the ordinary fibers coincide. The last comparison of Section 4 of the linked proof gives $P=Q$ and contradicts the choice of the real arc. We have proved the compact curve obstruction.

## 3. Counting conditions at two types of pairs

Take the means at height $H$ of Section 3 of the linked theorem. In particular (6)–(7) there hold. Remove sets of mass $o(1)$ there so $M\le H^5$ and at any height at least $H^{3/4}$ both types of ends have lists longer than every pole depth. At remaining points with $\max(L_P,L_Q)\ge2H^{3/4}$ we have the following possibilities.

* On two ordinary ends the proof of (8) there applies without change. They have the same puncture value. In $s=1/T,\ t=1/S$,
$$
          t-s=O(s^2),\qquad
          t-s+C_*s^2=O(\mathcal P(H)|s|^3)
                    \quad\text{for some }C_*\in\mathcal C.                 \tag{3}
$$
The finite set $\mathcal C$ is independent of $H$ since the two real equations determine the shift from two first targets. Enlarge it to include zero.
* Otherwise by (4) in the linked theorem the opposite end is auxiliary at height at least $H^{3/4}$. It must pass the tests by Section 1. With $s=1/T$ on the ordinary side and $t=1/X$ on the auxiliary side, in either order,
$$
                         |t|\le \mathcal P(H)|s|^2                         \tag{4}
$$
by (1). There are at most eight ordered pairs, from two ordinary and at most two auxiliary punctures.

Use the space of meromorphic functions on $Z\times Z$ spanned by products with poles of order at most $N$ at the two ordinary punctures in each variable, of dimension $(2N+1-g)^2$ for large $N$ where $g$ is the genus. Put $n=|\mathcal C|$. Choose $w>1$ so close to one that
$$
                     \left(\frac{4n}{2n+1}+2\right) w^2<4 .              \tag{5}
$$

At each of the two ordinary diagonal pairs clear the poles by $(st)^N$. Write $y=t-s$ and $R(s,y)=\prod_{c\in\mathcal C}(y+c s^2)$. As in [the branching proof, Section 6](one-wave-three-or-more-disks.md), kill the coefficients of
$$
                 s^i y^j R(s,y)^l,\qquad 0\le j<n,\quad
                         i+2j+(2n+1)l<\lfloor 2wN\rfloor .
$$
Truncate the Taylor expansion before total degree $\lfloor 2wN\rfloor$ and use successive monic division in $y$. The cost per pair is at most
$$
                  \frac{n(2wN)^2}{2(2n+1)}+O_n(N).
$$
On (3) the product $R$ has size $O(\mathcal P(H)|s|^{2n+1})$, so the cleared function is bounded by $\mathcal P_N(H)|s|^{\lfloor 2wN\rfloor}$ there.

At each ordered mixed pair clear just the ordinary pole by $s^N$ and kill the coefficients $s^i t^j$ with $i+2j<\lfloor wN\rfloor$. This costs at most $(wN)^2/4+O(N)$ conditions per pair. By (4) the cleared function is bounded by $\mathcal P_N(H)|s|^{\lfloor wN\rfloor}$. Thus the total leading cost is at most the left side of (5) times $N^2$, strictly less than the available dimension for large $N$. Fix such an $N$ with $(w-1)N>2$ and choose a nonzero function $F$ meeting all conditions.

Undoing both types of denominators, on the specified points
$$
                 \log|F(P,Q)|\le -c_N(L_P+L_Q)+O_N(\log H)
$$
for some $c_N>0$. On the other points the bound $N(L_P+L_Q)+O_N(1)$ contributes at most $o(H)$ to the upper mean. Since $\langle L_P+L_Q\rangle\ge c_0 H$, the pullback must vanish by the same mean inequality as in Section 4 of the linked proof. This contradicts Section 2 above. Hence no off-wall arc exists and the obstacle conclusion follows by the real-wall argument there.

**What worked.** The half power at the intermediate pole makes a mixed pair cost only one quarter of the square of its required order. The finite set of ordinary translations buys the strict gain in (5). On a compact curve the ratio in (2) is fixed while the exit can be varied freely. [Finite checks](check_one_finite_pole.py) test the two counts, the translation gain and the choice of exit words.

**Limits.** The eight mixed pairs are a real constraint of this count. More possible auxiliary projections need further control. The result requires nonparallel waves and a rational parametrization of the true exterior.
