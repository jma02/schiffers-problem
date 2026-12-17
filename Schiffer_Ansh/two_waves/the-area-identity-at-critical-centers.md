# The area identity at critical centers

**Theorem.** Let $G$ be the exterior of $m\ge3$ disjoint closed disks in the plane, including infinity. Suppose $f$ is rational, regular and injective on the closed exterior with $f(z)=az+O(1)$, $a\ne0$, and **all its finite poles lie on the reflection limit set** $\Lambda$ of the disks. Let $D$ be the bounded solid with exterior $f(G)$, omitting infinity. For every $k>0$ and any two distinct directions prescribed in advance,
$$
             u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
                   \quad(\hat x\in S^1,\ j=1,2)
                      \quad\Longrightarrow\quad D=D'
$$
for any bounded sound-soft $C^2$ competitor with connected exterior.

This includes opposite directions without any test at the centers. For nonparallel directions use [the limit set theorem](poles-on-the-reflection-limit-set.md). For opposite directions, if even one center has $f'(c_i)\ne0$, use [the reflected list theorem](reflected-lists-at-an-ordinary-infinity.md). Assume henceforth
$$
                            f'(c_i)=0\qquad(1\le i\le m).                 \tag{1}
$$
Rotate the physical coordinates to make the directions $1,-1$. We keep the notation of the reflected list theorem, with $p=k^2/4,\ \alpha=\pm ik/2$. We give the next translation comparison and then show why its coefficient cannot almost everywhere be zero. The measures used below come from the common zero curve for the given incident waves. There is no exceptional set of illuminations.

## 1. Translation when the first coefficients vanish

On the part of (1) of [the positive fraction proof](a-positive-fraction-of-bounded-shifts.md) we have a sector graph $S=T+C_*+O(1/T)$ with two nonempty lists of lengths $l,l'$. Fix the lists and histories for now. On the first side write
$$
                 X_j(T)=u_j+v_j/T+w_j/T^2+d_j^*/T^3+O(T^{-4}),
                             \qquad 1\le j\le l.
$$
The other side uses $Y_j(S)$ and primed coefficients. By (1), $v_1=v'_1=0$. For the neighboring values in the following formulas set $u_0=v_0=0$ and $u_{l+1}=u'_{l'},\ v_{l+1}=v'_{l'}$. Use the analogous conventions on the other list. Define
$$
\begin{aligned}
 B &=3w_1-\sum_{j=1}^l v_j(u_{j+1}-u_{j-1}),\\
 J &=12d_1^* -6\sum_{j=1}^l w_j(u_{j+1}-u_{j-1})
                       -2\sum_{j=1}^l v_j(v_{j+1}-v_{j-1}).
\end{aligned}                                                            \tag{2}
$$
Use $B',J'$ on the other side. We claim
$$
                         B=B',\qquad J-J'+6B C_*=0 .                     \tag{3}
$$

By [Section 1 of the opposite-wave comparison](opposite-waves-at-two-reflected-ends.md), the expansions of the signed zero equations agree on the same graph through every fixed order. We detail the needed terms. For one differentiated coordinate write $M_j(y)$ for the ratio of the output of its integral operator with frozen opposite argument $y$ to its input trace at the endpoint. As in (14) of [the segment calculation](one-direct-and-one-reflected-end-for-opposite-waves.md), the contribution from the first list is
$$
             (-1)^l e^{\alpha(T+X_1(T))}
                        \prod_{j=1}^l
                   \frac{M_j(X_{j+1})}{M_j(X_{j-1})},                    \tag{4}
$$
up to exponentially small relative error in a growing sector. Here $X_0=T,\ X_{l+1}=Y_{l'}(S)$, **only** $u_0,v_0$ were set to zero in (2). As in the comparison proof the segment approximants have the same power expansions on the entire scaled annulus. The two expressions (4) from the two sides are added in the zero equation.

Use a real physical anchor $b$ and $x=1/T$. For a finite $y=U+Vx+O(x^2)$ the coefficient at $x^2$ in $\log M_j(y)$ is $-\alpha v_j(U-b)$. Its part even under replacement of $\alpha$ by $-\alpha$ with arguments held fixed is
$$
        -2v_j(U-b)x^3-\big(6w_j(U-b)+2v_j V\big)x^4+O(x^5).               \tag{5}
$$
For the single large argument $\log M_1(T)$ the coefficient at $x^2$ is $-2\alpha w_1$ and its even part is
$$
                          -6w_1 x^3-(12d_1^*-6b w_1)x^4+O(x^5).          \tag{6}
$$

Here is a verification. At backward displacement $h$ the kernel times the differentiated coordinate factor is
$$
 \left(-p(y-b)+\tfrac12 p^2(y-b)^2
             (X_j(T)-X_j(T-h))+\cdots\right) X_j'(T-h).
$$
For finite $y$ the derivative starts at order two. For $y=T$ it starts at order three by (1), so in either case the displayed terms start at orders two and four, respectively, and the next term at order at least six. The ratio of the earlier normalized trace to its endpoint is $1+O((1+|h|)x^3)$ for bounded displacements, with the same estimate using $|x|^3$ on the last part of a sufficiently short segment. Indeed the first plane multiplier has no $x$ term and the first inverse and all subsequent normalized integrals start at order two. The normalized traces have a constant plus a constant times $x^2$ with remainder $O(|x|^3)$ on the final half, by the segment argument in the opposite-wave comparison. Thus only the moments of $e^{-\alpha h}$ are needed through order four. Replace $h^n$ by $n!/\alpha^{n+1}$ for $n\ge0$. In particular
$$
 X_j'(T-h)=-v_j x^2-(2v_j h+2w_j)x^3
                  -(3v_j h^2+6w_j h+3d_j^*)x^4+O_h(x^5).
$$
For $j=1$ also use the order five term $-(12w_1h^2+12d_1^*h+4e_1)x^5$, where $e_1$ is the fourth coefficient of $X_1$. Remainders times the exponential are integrable uniformly after extraction of the indicated power, by Taylor expansion on the short segment as in the cited proof. The second kernel term contributes $\alpha^2 v_j^2(U-b)^2 x^4/2$ or $2\alpha^2 w_1^2 x^4$, respectively. These cancel the quadratic log term. The first kernel term gives (5) and (6).

Consequently the order two term in the logarithm of (4) after removing its leading term is $\alpha B x^2$. The even part through order four is
$$
                              2B x^3+J x^4 .
$$
In fact the anchor terms cancel between (5) and (6), with $V=v'_{l'}$ at the final operation since $S=T+C_*+O(1/T)$. The same graph coefficients are used for both signs, so terms odd in $\alpha$ cancel on adding the two logarithmic identities after their leading constants have been removed. Comparing $2B/T^3+J/T^4$ with $2B'/S^3+J'/S^4$ gives exactly (3).

## 2. Passing to infinite lists

Suppose the projected germ is not contained in a compact analytic curve. Then $|C_*|$ escapes every fixed bound in the means $\mu_H$ by the positive fraction proof. By (4) of the reflected list theorem, for each fixed $\delta>0$ both $J,J'$ are bounded outside mass less than $\delta$ for large $H$. The terms in (2) are bounded by convergent geometric sums there, including the last terms using the separate bound on the actual final values. Thus (3) implies
$$
        \mu_H\{\,|B|\ge\epsilon\,\}\longrightarrow0
                               \quad\text{for every }\epsilon>0           \tag{7}
$$
on the part under consideration.

Take the two limiting first-projection measures of Section 1 of the reflected list theorem along a subsequence. On almost every infinite list in either measure, for all sufficiently large $j$ the nesting prefix of length $\lfloor\gamma j\rfloor$ at step $j$ avoids every pole address, with any one sufficiently small fixed $\gamma>0$. Indeed the sum of the bounds for $j\ge j_0$ in Section 3 there is $C/K+C(K+1)\sum_{j\ge j_0} q^{\lfloor\gamma j\rfloor}$ in the upper limit. The same estimate holds for the limiting measures by first taking finite unions of cylinders and then increasing their number. Send $j_0$ and then $K$ to infinity. In particular the coefficients on such lists satisfy the first two bounds in (4) there, with constants depending on the list.

For an infinite list $\mathbf i$ on either half define
$$
                 B_\infty(\mathbf i)=
                       3w_1+\sum_{j\ge1}
                             (u_j v_{j+1}-u_{j+1}v_j).                   \tag{8}
$$
The series converges absolutely on the indicated full-measure sets. For finite lists (2) is the truncation of (8) at $j=l-1$ with the extra term $-v_l u'_{l'}$. We claim $B_\infty=0$ almost everywhere for **both** starting halves. To see this, fix a tolerance and an arbitrarily small mass loss. Impose the tail separation above starting at one fixed index, with this loss both on the limiting measures and on the finite means. Impose also the terminal bound of the reflected list theorem for the finite means. Then beyond a sufficiently long fixed prefix the tail of (8), the finite omitted sum and $|v_l u'_{l'}|$ are all below the tolerance, disregarding bounded lengths whose mass tends to zero. The truncated sum depends only on a finite string. Apply convergence of cylinder masses and (7), then let the loss and tolerance decrease to zero. This proves the claim.

## 3. A differential independent of the list

Write $z$ for the starting parameter in either half for the moment, and $F_0$ for its physical map, either $f$ or $f^\#$. Given an infinite list $\mathbf i$ let $F_j$ be the physical map in the reached plane after $j$ substitutions, viewed as a function of $z$. Near infinity these are the germs $X_j(T)$ with $T=F_0(z)$. Use the differential
$$
            \Omega_{\mathbf i}
                =\sum_{j\ge0}\left(F_j\,dF_{j+1}-F_{j+1}\,dF_j\right).      \tag{9}
$$
We use lists satisfying the separation from pole addresses in Section 2. For a list with first letter $a_0$, (9) is meromorphic on the complement of the closed disk of that letter in the sphere of the starting parameter. In particular it is meromorphic across all the other disks.

For detail, the first substitution sends this complement into the disk of that letter in the opposite plane. Each further image lies in the corresponding nested disk of diameter at most $C\rho^j$, with $0<\rho<1$. For all sufficiently large $j$ the **whole** nested disk is separated from the poles by $c\eta^{\gamma j+2}$ as in the proof of (4) of the reflected list theorem. Thus $F_j$ there has supremum bounded by $C e^{C'\gamma j}$, and oscillation bounded by $C\rho^j e^{C'\gamma j}$, by the rational difference estimate. Cauchy's inequality on compact subsets bounds the derivatives by the latter estimate with a changed constant. Choose $\gamma$ small enough that $\rho e^{2C'\gamma}<1$. This proves normal convergence of the tail of (9). The finitely many initial terms are rational. In the open original exterior there are no poles except possibly infinity, since the images lie in open tiles disjoint from $\Lambda$. In the reciprocal coordinate $x=1/T$ at infinity,
$$
          \Omega_{\mathbf i}=
              \left(\frac{u_1}{x^2}+B_\infty(\mathbf i)+O(x)\right)dx.      \tag{10}
$$
Indeed $T\,dX_1-X_1\,dT=(u_1/x^2+3w_1+O(x))dx$ by (1). In particular the residue vanishes.

Restrict to lists for which the separation and the vanishing in (8) hold also after **every admissible finite prefix**. These are still full-measure sets by the null-set comparison of Section 1 of the reflected list theorem, in both parities. We may require the same statements for every tail and its prefixes by countability and the same comparison. Call these lists admissible for (9).

For each starting half, all the resulting differentials coincide on the open original exterior. To prove this let $\mathbf i,\mathbf j$ be any two such lists there, and choose a letter $b$ different from both first letters, possible since $m\ge3$. Prepend to both lists the same reduced string $u$ of even length ending in $b$. Write $R_u$ for its composition of parameter substitutions. Splitting (9) at the last vertex of the prefix gives
$$
               \Omega_{u\mathbf i}-\Omega_{u\mathbf j}
                    =R_u^*(\Omega_{\mathbf i}-\Omega_{\mathbf j}).         \tag{11}
$$
At infinity the left side has zero constant coefficient by (8)–(10) and its double pole terms cancel because the first step is common. The point $R_u(\infty)$ is in the open tile of the reversed prefix in disk $b$. No finite term on the right has a pole there, since the concatenations are reduced and all subsequent images of this point are finite parameters in open tiles. The derivative of $R_u$ in the reciprocal coordinate is nonzero since it is a Möbius map and $F_0$ has a simple pole. Hence the differential difference vanishes at $R_u(\infty)$.

Take even prefixes of increasing lengths ending with the same two distinct letters. These points are distinct by disjointness of the tiles, and lie in one fixed compact subdisk of the open disk $b$. Both differentials are meromorphic throughout that disk, and in the connected common domain joining it to the exterior, since $b$ differs from both first letters. The identity theorem now gives the asserted independence.

## 4. Integrating around the disks

Denote the common differentials by $\Omega_z,\Omega_w$ in the respective planes. Each extends holomorphically across every original seam. Indeed choose an admissible list beginning with a **different** letter, possible by positive mass of each cylinder. Every finite image of the seam by such a word lies off the limit set and is finite. The convergence proof of Section 3 applies in a neighborhood of this seam.

For circle $i$ in the first plane denote its substitution by $R_i(z)=\bar c_i+r_i^2/(z-c_i)$. Use an admissible list beginning with $i$ and split off the first term of (9). The remaining list begins with a different letter. Near the seam this gives
$$
                  \Omega_z-R_i^*\Omega_w
                        = f\,d(f^\#\circ R_i)-(f^\#\circ R_i)\,df .        \tag{12}
$$
Indeed the tail differential in the other plane extends across that seam by its actual series, and (12) holds on the original side of a collar by splitting the convergent sum. On the circle $R_i(z)=\bar z$, so the right side along it is $f\,d\bar f-\bar f\,df$.

Orient every original circle counterclockwise. Summing the integrals on the left of (12) gives zero. Each differential is holomorphic on its finite exterior and has zero residue at infinity by (10), and $R_i$ takes the first circle to its conjugate circle with reversed orientation. In contrast the sum on the right is
$$
                 \sum_i\int_{\partial K_i}
                     (f\,d\bar f-\bar f\,df)=-4i\,|D|\ne0 ,
$$
where $K_i$ are the parameter disks. This is Green's area formula. Each image circle is oriented counterclockwise about the bounded component since $f$ is conformal on the exterior collar and takes the unbounded exterior to the unbounded exterior. The components are disjoint and have positive area. This contradiction proves that the assumed noncompact germ cannot exist.

Every required off-wall arc therefore gives a compact projected curve. Section 1 of [the compact-curve argument](several-poles-over-the-same-point.md) and the physical conclusion of the positive fraction proof give $D'=D$.

**What worked.** When every first coefficient vanishes, the fourth-order even term recovers a translation bound from a second coefficient. If that coefficient also failed on the limiting lists, the differential (9) would be independent of the list. Its jump across the seams would integrate to the nonzero area of the obstacle. [Symbolic checks](check_critical_area.py) verify the even coefficients, the shift sign, telescoping and the area sign.

**Limits.** The argument uses three or more parameter disks, rationality with poles confined to $\Lambda$, and the opposite incident wave in the half-turn comparison. It does not cover arbitrary sound-soft obstacles or establish the analogous one-wave conclusion.
