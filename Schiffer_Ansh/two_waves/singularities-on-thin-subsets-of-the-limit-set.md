# Singularities on thin subsets of the reflection limit set

Let $G$ be the exterior of $m\ge3$ disjoint closed round disks, with infinity included. Write $\Lambda$ for the reflection limit set. A depth $n$ disk is one of the nested disks obtained from a reduced string of $n$ circle labels. Write $N_n(E)$ for the number of these disks meeting $E\subset\Lambda$.

**Theorem.** There are $h,\tau>0$ depending only on the parameter circles with the following property. Let $E$ be a nonempty compact subset of $\Lambda$ satisfying
$$
                              N_n(E)\le C e^{hn}.                          \tag{1}
$$
Suppose $f$ is single valued and holomorphic on $\mathbb C\setminus E$, regular and one-to-one on the closed exterior, with $f(z)=az+O(1)$ at infinity, $a\ne0$. Suppose near $E$,
$$
               \log^+ |f(z)|\le C(1+\operatorname{dist}(z,E)^{-\tau}).
                                                                            \tag{2}
$$
Let $D$ have exterior $f(G)$ with infinity omitted. At every $k>0$, any two distinct prescribed incident directions determine $D$ among all bounded sound-soft obstacles with $C^2$ boundary and connected exterior.

In particular there is no rationality assumption. The same pair of exponents works for all maps on the given parameter geometry. This includes [the rational case](the-area-identity-at-critical-centers.md) by taking $E$ finite, adding any one point of $\Lambda$ if $f$ has no finite poles.

## 1. Choice of exponents and ordinary ends

We specify constants by the geometric estimates used below. Take $0<q<1$ large enough to work in all of the following bounds.

* Equation (2) of [the limit set proof](poles-on-the-reflection-limit-set.md) bounds the mass for a specified string of $n$ letters to occur along a geodesic of length at most $R$ by $C(1+R)^2q^n$. Occurrence includes reduction of any subwalk.
* Equation (2) of [the reflected list proof](reflected-lists-at-an-ordinary-infinity.md) bounds the mass of a specified block of $n$ letters at a given position in the ordinary list, with distance at most $KH$, by $C(K+1)q^n$. The terminal nesting estimate of Section 3 there costs $Cq^n$.

Here the masses are the Dirichlet means on a common zero curve used in those proofs. The rates $q$ come from the fixed return barrier of the tile tree, with only the two ordinary punctures deleted. They are independent of the map, initial point and incident directions. The prefactors need not be uniform. Use $0<\eta<1$ from the lower Lipschitz estimate of Section 2 of the limit set proof. A first disagreement within $n$ nesting letters gives distance at least $c\eta^{n+2}$. This holds for the whole nested disk if its address has at least $n$ letters. A shorter **tile** satisfies the same lower bound by the separation from the next two generations, as proved there. A depth $j$ nested disk has diameter at most $C\rho^j$ for fixed $\rho<1$.

Take
$$
  0<h<\min\{-\log q,\log(m-1)\},\qquad
  K_0(-\log q-h)>6,\qquad 0<\tau K_0|\log\eta|<1/2 .                     \tag{3}
$$
Consider a reached off-wall common zero arc for the two prescribed waves. The fixed-path continuations of Section 2 of the limit set proof apply, since every compact path sees only finitely many tiles and $E$ meets none of them. Use the same letters for the conjugate plane and the conjugate exceptional set.

We check the two changes needed in the growth estimates. Use forbidden prefixes of $E$ of length $n=\lceil K_0\log H\rceil$, and their reverses. The estimate (4) in that proof, even with $R=H^2$, now costs at most
$$
                      C(1+H^2)^2(e^h q)^n=o(1).                          \tag{4}
$$
On the remaining tiles the positive logarithm of each bounded-chart value is at most $C(1+\eta^{-\tau(n+2)})=o(H)$ by (2)–(3). This gives (5) of that proof for every intermediate coordinate, also on the enlarged charts for the derivative estimates. One additional tile on crossing a seam costs at most a fixed factor in the distance bound, since a long word keeps the first disagreement on adding a letter, and a previously short word gains at most one level before the short tile estimate applies. Removing a letter either preserves the disagreement or gives a short tile. Thus for nonparallel waves Section 3 of the limit set proof applies unchanged with no auxiliary points, proving the assertion in this case.

For opposite waves apply [the positive fraction proof](a-positive-fraction-of-bounded-shifts.md), including the seam cuts. It uses the same two estimates (4) and the $o(H)$ bound for positive logarithms, now up to the first excluded seam. The ordinary charts and the compact-curve implication there have not changed. Hence on a part of mass tending to one there is a common sector graph
$$
                         S=T+C_*+O(1/T).
$$
If the projected germ is not contained in a compact analytic curve, the shifts $C_*$ escape every bounded set in these means. We rule this out.

## 2. Decay of derivatives on the lists

Use the limiting list measures of Section 1 of the reflected list proof. Their positivity on all cylinders and their comparisons when changing finite prefixes use only the geometry and the ordinary heights. They hold here because the removed mass tends to zero. Write the first list's finite arguments as
$$
                   X_j(T)=u_j+v_j/T+w_j/T^2+d_j^*/T^3+\cdots.
$$
For $j$ sufficiently large put $n_j=\lceil K_0\log j\rceil\le j$. In the nesting order at step $j$ discard agreement through $n_j$ with any address of $E$. These are prescribed blocks ending at position $j$ in the list, with the letters in reverse order. Over all $j\ge j_0$ the total loss is at most
$$
                 C/K+o(1)+C(K+1)\sum_{j\ge j_0}(e^h q)^{n_j}.
$$
The first term discards large distances once. The sum converges by (3). Thus we can make the loss arbitrarily small by taking $K$ and then $j_0$ large. For the infinite lists the separation holds eventually almost everywhere, by passing first to finite unions of cylinders, then increasing their number, sending $j_0$ to infinity and then $K$ to infinity.

On a remaining depth $j$ disk the distance to $E$ is at least $\delta_j=c\eta^{n_j+2}$. On its $\delta_j/2$ neighborhood the log bound in (2) is $O(1+j^{\tau K_0|\log\eta|})=o(j)$, including a bounded part away from $E$. Cauchy's estimate gives a derivative bound $\exp(o(j))$ there on the disk itself, since $\log(1/\delta_j)=O(\log j)$. Thus the oscillation on the **whole disk** is at most
$$
                              C\rho^j\exp(o(j)).                          \tag{5}
$$
For finitely many smaller $j$ the fixed ordinary germs are holomorphic since they use points in open tiles. Apply Cauchy's estimate to the differences on a fixed reciprocal disk at infinity. This gives (4) of the reflected list proof, including the bound on $d_j^*$, except for the separate terminal bound. For that bound discard terminal tiles with a nesting prefix of $E$ of large fixed length $s$ as viewed from the original tile. Their cost is at most $C(e^h q)^s$. All remaining terminals are separated from $E$, including the finitely many shorter tiles. This also applies to the second list.

If even one center has $f'(c_i)\ne0$, Section 4 of the reflected list proof now contradicts escape of the shifts. Indeed that proof uses only the fixed first germs, the bounds just proved and the positive mass of lists starting with this letter. If all centers are critical, Sections 1–2 of [the area identity proof](the-area-identity-at-critical-centers.md) give for almost every infinite list on each half
$$
                 3w_1+\sum_{j\ge1}(u_jv_{j+1}-u_{j+1}v_j)=0 .              \tag{6}
$$
The fixed-list logarithmic comparison used there requires just holomorphy on the relevant finite tiles, and (5) gives the summable tails in passing to (6). By the prefix comparisons we can require both the eventual separation and (6) after all admissible finite changes of prefix and passage to any tail.

## 3. Choosing an accumulation point for the zeros

Let $F_0$ be $f$ or its conjugate map. For a list $\mathbf i$ as above let $F_j$ be the physical map after its first $j$ substitutions, as a function of the starting parameter. Form
$$
             \Omega_{\mathbf i}=\sum_{j\ge0}
                    (F_j\,dF_{j+1}-F_{j+1}\,dF_j).
$$
Off the closed disk of the first letter, all sufficiently late terms are holomorphic, with normally converging sum there by (5). Indeed the image of this whole region after $j$ substitutions lies in the depth $j$ nested disk tested in Section 2. The bound for $F_j$ is $\exp(o(j))$ there, and on compact subsets its derivative is bounded by a constant times (5). The finitely many initial terms can have singularities on inverse images of $E$ or its conjugate, as well as the prescribed pole at infinity. In the open original exterior all finite terms are holomorphic away from infinity. By (6) and vanishing of the first coefficients, in $x=1/F_0$ at infinity
$$
                  \Omega_{\mathbf i}=(u_1/x^2+O(x))\,dx .
$$

For two such lists $\mathbf i,\mathbf j$ in the same half choose a letter $b$ different from both first letters. For every reduced even prefix $u$ ending in $b$, (11) of the area identity proof still gives
$$
          \Omega_{u\mathbf i}-\Omega_{u\mathbf j}
                  =R_u^*(\Omega_{\mathbf i}-\Omega_{\mathbf j})
$$
near infinity. Here $R_u$ is the corresponding substitution. Hence $\Omega_{\mathbf i}-\Omega_{\mathbf j}$ vanishes at $R_u(\infty)$, a point of an open tile inside disk $b$. These points are not in the singular sets, since the concatenated words are reduced.

We must arrange an accumulation **away** from the possible singularities of these two series. In the part of $\Lambda$ inside disk $b$, each inverse image of an exceptional set from a finite initial term has empty relative interior. Indeed the relevant substitution on that part of $\Lambda$ simply prepends a fixed string in nesting order, without cancellation because the first letter of the list differs from $b$. Every cylinder is thus mapped onto a cylinder. Neither $E$ nor its conjugate contains a cylinder, since a cylinder of length $s$ meets $(m-1)^{n-s}$ disks at level $n\ge s$, contradicting (1) and (3). The excluded subsets are closed, and only finitely many need be excluded by normal convergence of the two tails.

Choose a remaining point $\xi$ of $\Lambda$ in disk $b$. The two differentials are holomorphic in a neighborhood of $\xi$. For the prefixes $u$ take the reversals of successively longer even beginnings of its nesting address. Then $R_u(\infty)\to\xi$ by the diameter estimates, and the points are distinct by disjointness of the open tiles. The differential difference vanishes in this neighborhood by the identity theorem. It vanishes also on the open original exterior. To see the continuation explicitly, start in one of those open tiles in the neighborhood. Follow its finite chain of parent tiles to the original exterior, crossing the last seam at circle $b$. Along that chain the parameters are off $\Lambda$, as are all their images under the substitutions, and the chain avoids the closed disks of the two first letters. The two series therefore continue throughout the chain.

We have obtained the list independence needed for Section 4 of the area identity proof. The series from a different first letter extends across each seam, and the integral of the seam differences gives $-4i|D|=0$, impossible. Thus the projected germ must lie on a compact analytic curve. Applying the physical conclusion of the positive fraction proof gives the theorem.

## 4. An example with uncountably many singularities

Choose an even integer $L\ge2$ with $\log 2/L<h$. Use just labels $1,2,3$. Begin each block of length $L$ with $1$, put either $2$ or $3$ next, then repeat $1,2$ to complete the block. Take all infinite concatenations. Their nested disks give a compact uncountable set $E$, and $N_n(E)\le 2^{1+n/L}$, since only the second letter in each block is free. Enumerate as $t_j$, $j\ge1$, the points whose choices are eventually always $2$. These are dense in $E$, since every fixed beginning occurs. The measure $\mu=\sum_{j\ge1}2^{-j}\delta_{t_j}$ therefore has full support on $E$.

Let $\Delta_0=\operatorname{dist}(E,\overline G)>0$ in the finite plane. For $0<\epsilon<\Delta_0^2$ use
$$
                      f(z)=z+\epsilon\int_E\frac{d\mu(t)}{z-t}.
$$
The perturbation has exterior Lipschitz constant at most $\epsilon/\Delta_0^2$ by subtraction of fractions, so $f$ is regular and injective there. Its leading coefficient is one. Its growth near $E$ satisfies (2) for every $\tau>0$ by the bound $1/\operatorname{dist}(z,E)$ for the integral.

For completeness, this map has no holomorphic extension across any point of $E$ agreeing on the complement. The set $E$ has area zero by the disjoint disk covering with diameter $C\rho^n$, increasing $L$ if necessary so $2^{1/L}\rho^2<1$. The integral defines a locally integrable function on the plane by local integrability of $1/|z|$ and Fubini's theorem. Its distributional $\partial_{\bar z}$ equals $\pi\mu$ by the Cauchy kernel identity. Thus a holomorphic extension to any neighborhood of a point of $E$ would agree almost everywhere there and force zero mass in that neighborhood, contradicting full support. In particular this is not a rational map.

**What worked.** The forbidden words can grow in number at a small exponential rate. A logarithmic number of nesting letters then controls the derivatives, and the exceptional sets of the finitely many early terms cannot cover a cylinder. [Checks](check_thin_limit_sets.py) test the simultaneous exponent inequalities, the example's disk count and the prefix construction.

**Limits.** The proof uses at least three disks and single-valued continuation off a thin subset of $\Lambda$. It does not apply to a general analytic boundary or give uniqueness for a single prescribed direction.
