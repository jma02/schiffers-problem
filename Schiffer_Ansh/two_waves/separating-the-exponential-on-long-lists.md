# Separating the exponential on long lists

Let $G$ be the exterior of $m\ge3$ disjoint closed round disks in the plane, including infinity. Let $\Lambda$ be their reflection limit set. Suppose $f$ is regular and injective on the closed exterior, with $f(z)=az+O(1)$ at infinity, $a\ne0$, single valued and holomorphic on $\mathbb C\setminus\Lambda$. Suppose it extends continuously to $\Lambda$ and on bounded parts of the plane satisfies, for every $b>0$,
$$
              |f(z)-f(z')|\le C_b(1+|\log |z-z'||)^{-b}
                          \quad(0<|z-z'|<1/2).                            \tag{1}
$$
Every positive Hölder exponent suffices. We use the exterior $f(G)$ with infinity omitted, one sound-soft plane wave at $k>0$, and rotate so its direction is $1$. Put $A=ik/2$.

Use the compact double $Z$ of $G$ with ordinary infinities $p_z,p_w$, and the continued zero arcs of [the curved array proof](one-wave-for-curved-images-of-disk-arrays.md). Specifically take an off-seam real zero arc in the exterior or reached on a first reflected determination, in a regular inverse chart. Continue its complexification, using both real components of the total field, on the product of disk covers of the twice-punctured double. Use $P,Q$ for its projections to $Z$, and $T,S$ for the two unfolded large physical coordinates near ordinary punctures. Let $\omega$ on $Z$ have principal parts $d(AT)$ in the two ordinary charts, no other singularities and purely imaginary periods.

**Proposition.** Suppose the projected germ is not contained in any compact analytic curve in $Z\times Z$. Then there are finite connected branched covers $Z_1,Z_2$ of $Z$ with meromorphic differentials
$$
                       \eta_i=(\omega-d\log a_i)/A,                      \tag{2}
$$
using the pullback of $\omega$. Here $a_i$ is a nonzero meromorphic section in flat frames with the unitary character of $\exp\int\omega$, so its logarithmic derivative is single valued. The differentials have real periods. There are fixed ordinary charts above a pair of ordinary punctures, unramified with $a_i$ finite and nonzero there. In these charts write primitives of $\eta_i$ as
$$
                   t=T+O(1/T),\qquad s=S+O(1/S).
$$
On infinitely many reached common zero graphs, with both lists nonempty,
$$
                   s=t+C,\qquad |\Re C|\longrightarrow\infty,\qquad
                                     |\Im C|=O(1).                         \tag{3}
$$
The identity is exact. The graphs need only be reached as germs at large coordinates, possibly on different histories.

The proof has two uses for an exponential polynomial. Its restrictions to the two axes in reciprocal coordinates first give finite choices for the limiting expansions. These choices then approximate the actual expansions so closely that the polynomial forces exact equality on a subsequence. No test at a disk center is needed.

## 1. Graphs, a polynomial and the distribution of lists

Here are the inputs from the earlier arguments and the details of their combination. The map is bounded near $\Lambda$, so the growth hypothesis of [the double comparison](comparing-the-two-projections-on-the-double.md) holds with $N=0$. Apply Section 2 there through (8) using only the first planar incident field and its physical conjugate, and Sections 3–5 of [the branching argument](one-wave-three-or-more-disks.md). These use successive Dirichlet means $\mu_j$ at log heights $H=H_j$ tending to infinity. A retained part $\nu_j$ has mass tending to $\beta\ge1/2$. Mass stopped earlier stays fixed. For each sufficiently small fixed angular margin $\epsilon>0$, outside mass at most $C\epsilon^{J_0}+o(1)$ in $\nu_j$, for a fixed $J_0>0$, we have
$$
 \begin{gathered}
      |T|,|S|\asymp e^H,\qquad l,l'\ge H^{1/4},\qquad |S-T|\le C(1+H)^b,\\
      S-T=C+O_\epsilon((1+H)^b e^{-H}),\qquad
                    B=e^{-AC}\in\mathcal B\subset\mathbb C^*              \tag{4}
 \end{gathered}
$$
for a fixed finite set $\mathcal B$ and fixed power $b$. The lengths $l,l'$ are those of the reduced ordinary lists read from the large variables toward the two field anchors. Each good point lies on a graph with $S=T+C+O(1/T)$ on a sector, now with the lists and access paths fixed. In (4) the letters $C,B$ in the second line are graph constants. Bounds denoted by $O$ can depend on the map and wave.

In detail, the double comparison gives the estimates (7)–(8) there with the moment of $|\Phi|^2$ bounded, where $\Phi=\int^P\omega-\int^Q\omega$. The discarded mass bound uses the smoothed tip estimate of Section 4 of the branching argument. The Rouché comparison needs just one sign in a growing cone. The other sign continues by the identity theorem. Its polynomial input is
$$
                  \sum_{r=0}^{M} Q_r(P,Q)e^{r\Phi}=0                      \tag{5}
$$
on the whole germ. Indeed use Section 4 of the branching argument with the finitely many leading values in (4). Each $Q_r$ is a finite sum of products of meromorphic sections on the two factors, with characters respectively the inverse $r$th power and the $r$th power of that of $\exp\int\omega$. They have poles only at ordinary punctures and are not all zero. The characters cancel in every summand. The vanishing order $6L$ there still works for pole allowance $L$, since a fixed power of $H$ in the errors costs $O(\log H)$ in log modulus. The resulting relation on the whole germ is independent of which margin is used subsequently for (4).

In any pair of ordinary charts write $x=1/T,\ y=1/S$ and $\exp\int\omega=e^{AT}b_1(x)$ or $e^{AS}b_2(y)$ with holomorphic units in fixed determinations. In (5) replace $e^\Phi$ by $U b_1(x)/b_2(y)$ and clear poles. Remove all common powers of $x$ and $y$ from the coefficients. This gives a nonzero holomorphic-coefficient polynomial
$$
                        R(x,y,U),\qquad U=e^{A(T-S)},                     \tag{6}
$$
which is zero on the graphs. Neither $R(x,0,U)$ nor $R(0,y,U)$ is the zero polynomial as a germ. Reference determinations at these ends work for every path by character cancellation. For each fixed graph, substituting $y=x/(1+x(S-T))$ into (6) gives the finite-root continuation in Section 5 of the branching argument. In particular the graph has the same expansion on its two growing sectors, even if its initial sector used the negative sign. We use the expansion on the positive one below.

Under the noncompactness assumption, for every fixed margin and every fixed bound, the good points with $|C|$ below that bound have mass tending to zero. To see this, use Section 3 of [the positive fraction argument](a-positive-fraction-of-bounded-shifts.md). If there is positive mass $\rho$, the shifts on that fraction form a fixed finite set by (4). The two orders of vanishing in (6) there give a strict mean saving of order $H$ on the retained part. For precision one uses a still smaller fixed margin so the mass it loses times the crude log bound $2LH+O(1)$ is smaller than half the saving, where $L$ is the pole allowance in that argument. The gain on the specified fraction remains, and the baseline estimate holds on the rest of the good part for the new margin. Indeed both use $|y-x|\le e^{-2H+O_\epsilon(\log H)}$, improved by the indicated factor at the bounded shifts. The retained mass may be smaller than one, which only decreases the cost of its baseline deficit. All stopped mass together costs $o(H)$ in the upper log mean. This follows by summing its pole heights, since the losses at the successive levels are summable and each fixed level contributes a bounded amount as $j\to\infty$. This would give a compact equation.

For each projection, after extraction, the lists on $\nu_j$ have cylinder limits on infinite reduced lists in the two halves. Every finite admissible beginning has positive mass. We explain why [Section 1 of the reflected list proof](reflected-lists-at-an-ordinary-infinity.md) applies to these successive means. In place of the Green occupation measure of one domain sum the Green occupation measures of all averaging steps, each integrated over its starting distribution. These are nonnegative, and Green's formula telescopes to the same difference of final mean and initial value. Thus the same boundedness on compact target charts follows from the hyperbolic distance mean $O(H)$ and the same harmonic-density argument works. Stopped mass contributes $o(H)$ to the height means as just shown. On $\nu_j$ the ordinary log heights divided by $H$ tend to one in mean, by (4) with arbitrarily small fixed margins and the global height upper bound. The untagged density is now $\beta/(4\pi)$. The relation between each cylinder mass and its density at the filled puncture, and the Harnack comparisons across seams, are unchanged. The length bound excludes finite lists in the limit. This proves the positivity assertion and applies to either projection.

Consequently any given infinite list in either starting half on either side can be approached, in the sense of agreeing on increasingly long beginnings, by good graphs with
$$
             |C|\to\infty,\qquad |C|\le (1+H)^{b+1},\qquad
                                 \min(l,l')\ge H^{1/4}.                  \tag{7}
$$
For a prescribed beginning choose the margin loss smaller than half its limiting mass, then take $H$ large, excluding any prescribed bounded set of shifts. The harmless extra power in (7) absorbs constants even on a diagonal choice of margins.

## 2. Expansions depending on just one infinite list

For a fixed graph use the positive sign $A$ on its growing sector. After the constant signs and exponentials have been divided out of the two contributions, write their formal expansions as
$$
                   G_l(x,Y_{l'}(S)),\qquad G'_{l'}(y,X_l(T)).
$$
Here $X_i(T)$ is the successive physical coordinate after $i$ substitutions on the first list and $Y_i(S)$ on the second. For instance the first full contribution has the prefactor $(-1)^l e^{A(T+X_1(\infty))}$. The second argument of $G_l$ is a frozen last opposite argument. Both series start at one. In the formal series ring in $x,y$ put
$$
              U_j(x,y)= B\,G'_{l'}(y,X_l(T))/G_l(x,Y_{l'}(S)),             \tag{8}
$$
using $j$ to index the selected graphs. On the graph the expansion of $e^{A(T-S)}$ equals (8) to every order by the signed zero equation. Indeed Section 1 of [the two reflected ends comparison](opposite-waves-at-two-reflected-ends.md) justifies the short-segment calculations to every fixed order for finite lists. Only the growing-sector calculation there is needed. The continuation obtained from (5) replaces the half-turn argument, so no opposite incident wave is involved. The identity
$$
        y=\frac{x}{1+x(C+g_j(x,y))},\qquad
                  g_j=-A^{-1}\log(U_j/B)                                 \tag{9}
$$
holds formally, with the zero-constant logarithm. This equation determines an ordinary power series by recursion even if the graph was first written in a root of $x$. In particular $R(x,y,U_j(x,y))$ vanishes after the substitution (9).

Here and below a bound on formal coefficients means a bound through each fixed degree, with constants allowed to depend on that degree. For an infinite list $\mathbf i$ there is a formal unit $G_{\mathbf i}(x)$ with constant one. For **any** prolongations $\mathbf i,\mathbf i'$ of the finite lists, for every $d>0$,
$$
          U_j(x,y)=B\,G_{\mathbf i'}(y)/G_{\mathbf i}(x)
                             +O_d((1+\min(l,l'))^{-d})                   \tag{10}
$$
coefficientwise. The one-variable series depend continuously on their lists in each coefficient, and all coefficients of fixed order in (8)–(10) are uniformly bounded, except for the explicit shift $C$ in (9).

To verify this use the fixed-segment operators (7) of [the segment proof](one-direct-and-one-reflected-end-for-opposite-waves.md). A fixed reciprocal disk at infinity is mapped after $i$ steps into a nested disk of diameter at most $C_0\rho^i$, $\rho<1$, in the parameter plane. Thus all the constant terms of $X_i$ are bounded and every positive-order coefficient is $O_d((1+i)^{-d})$ for all $d$, by (1) and Cauchy's estimate on differences. The same holds on the other list. In a truncation through degree $n$, after removing the incident exponential, the integral part of each transfer raises degree by at least two, except for the first inverse with opposite argument $T$, where it raises it by at least one. Each finite-argument integral matrix has entries bounded by $C_{n,d}(1+i)^{-d}$, also with arbitrary bounded frozen argument. Indeed every term contains a differentiated $X_i$, and displacement moments cost fixed constants at fixed order, as detailed in the matrix calculation following (11) of [the deep opposite-wave proof](two-prescribed-waves-for-deep-poles.md). This reasoning does not require vanishing of the first derivative. Inversion uses a finite geometric series. The sign-normalized transfers between successive steps therefore differ from the identity by matrices with summable norms and tails smaller than every inverse power. The final operation differs from the identity by such a bound at its own index, also after inserting any of the opposite endpoints here. The products converge in each truncation with the asserted rate, uniformly in the continuation of the list. The starting plane factor is common on each fixed first letter. This proves (10).

## 3. Restricting to the axes

We record the formal argument. Let $D_j(x,y)$ and $g_j(x,y)$ have uniformly bounded coefficients through each fixed order. Suppose $D_j$ vanishes along (9) with $|C|\to\infty$. Then every coefficient of $D_j(x,0)$ and $D_j(0,y)$ tends to zero.

In fact put $\lambda=1/C$ and $x=\lambda z$. Equation (9) becomes
$$
                 y=\frac{\lambda z}{1+z+\lambda z g_j(\lambda z,y)} .
$$
Treat $\lambda$ momentarily as an independent indeterminate while keeping the coefficients for this $j$ fixed. In the expansion in $\lambda$, the coefficient of $\lambda^r$ in $y$ for $r\ge1$ is rational in $z$, with its only possible finite pole at $-1$, and grows at most as $z^{r-1}$ at infinity. This follows inductively by expanding the inverse around $1+z$, using boundedness of $z/(1+z)$ at infinity. Through any fixed order the denominators and numerator degrees have bounds independent of $j$.

For a fixed $n$ truncate $D_j(\lambda z,y)$ through $\lambda^n$ and restore the actual $\lambda=1/C$. The rational truncation has denominator dividing $(1+z)^M$ and numerator degree at most $M+n$ for fixed $M=M(n)$. At infinity its coefficient of $z^n$ is exactly
$$
                         \lambda^n[x^n]D_j(x,0),
$$
since every term using $y$ grows at least one power more slowly at its corresponding order. At zero each of its first $M+n+1$ Taylor coefficients is $O(|\lambda|^{n+1})$. Indeed for each fixed Taylor degree in $z$ the untruncated substitution is a polynomial in $\lambda$ with bounded coefficients and bounded degree by recursion, and it vanishes at the actual $\lambda$. Multiplying by the common denominator gives the same bound for every numerator coefficient. It follows that $[x^n]D_j(x,0)=O(|\lambda|)$. Interchanging the variables replaces $C,g_j$ by their negatives and proves the other assertion. No convergence uniform in the order of truncation is required.

Apply this to $D_j=R(x,y,U_j(x,y))$ on a sequence (7), fixing the two charts and $B$ after extraction. If the lists tend to $\mathbf i,\mathbf i'$, we get
$$
                  R(x,0,B/G_{\mathbf i}(x))=0,\qquad
                  R(0,y,BG_{\mathbf i'}(y))=0.                            \tag{11}
$$
Both axis polynomials are nonzero. Their formal roots are convergent by the local plane-curve theorem (remove a common parameter power, then use preparation and convergent Puiseux expansions). Each polynomial has only finitely many roots in the formal Laurent series field. Since the pair of charts and $B$ have only finitely many possibilities, and (7) is available for **every** infinite list on either side, all the units in (10) belong to a fixed finite set of convergent germs.

## 4. Exact equality

Choose a sequence as in (7), pass to fixed charts and $B$, and choose any infinite prolongations. By finiteness, after extraction their two units are fixed convergent series $G_1,G_2$. By (7) and (10), in each fixed degree
$$
                    U_j(x,y)-U_*(x,y)=O_N(|C|^{-N})\quad\text{for all }N,
                   \qquad U_*=B\,G_2(y)/G_1(x).                          \tag{12}
$$
We claim that on all sufficiently late graphs in the sequence $U=U_*$ exactly.

Divide $R$ by the largest power of the monic linear polynomial $U-U_*$ dividing it in the holomorphic coefficient ring, allowing power zero. Write $R_0$ for the quotient. Then $D=R_0(x,y,U_*)$ is a nonzero holomorphic germ. If on infinitely many graphs $U\ne U_*$ as germs, the integral domain property gives $R_0(x,y,U_j)=0$ after (9) on those graphs. Here the graphs are convergent in a finite root, so an identity of full expansions would already imply equality of germs. By (12), $D$ after (9) has coefficients smaller than every inverse power of $|C|$, since the coefficients of the graph through any fixed order are polynomially bounded in $|C|$ by (9). But write
$$
                  D(x,x+x^2 z)=x^r p(z)+\text{higher powers of }x,
$$
with a nonzero polynomial $p$, taking the first nonzero coefficient. Such a coefficient exists since the substitution is invertible away from $x=0$. On the graph $z=-C+O(x)$, so the coefficient of $x^r$ is $p(-C)$. It cannot tend to zero. This contradiction proves the claim. In particular (6) really has the separated factor near these charts.

For the global interpretation of (11), its first equation after cancellation of the common powers is a polynomial equation for $a_1=b_1/G_1$. Indeed its coefficients apart from the powers of $b_1$ are the leading Laurent coefficients in the **second** variable of (5), using its fixed frame there and dividing out the common order. They are meromorphic sections on the whole first surface, with inverse character powers. Any common clearing factor in the first variable can be removed. The second axis gives the same statement for $a_2=b_2/G_2$ using inverse powers of $a_2$ instead. The constants $B$ and the fixed nonzero end values of the other units do not affect the characters. The equations can also be divided by powers of a meromorphic section of the appropriate flat bundle to give ordinary algebraic equations over the meromorphic function field. Such a section exists by Riemann–Roch with a sufficiently large pole allowance. Normalizing the component of the chosen root gives the finite cover and the indicated meromorphic section on it. A single-valued convergent root germ is unramified at the chosen point on this normalization, even if other roots agree in value there.

Now $\eta_1$ has local primitive $T+A^{-1}\log G_1(x)$, and similarly for $\eta_2$ on the second chart. All periods are real since each section multiplier has modulus one and $\omega$ has purely imaginary periods. The exact identity $e^{A(T-S)}=U_*$ gives (3) with the original constant shift by taking the limit at infinity. Bounded imaginary parts follow from $e^{-AC}\in\mathcal B$. This proves the proposition.

**What worked.** The restrictions (11) use rational functions of a rescaled variable at each finite order. They require no common analytic radius for the different zero graphs. Once the two limiting series have finitely many choices, the first nonzero polynomial $p(-C)$ detects any remaining error. [Checks](check_exponential_separation.py) verify the axis calculation and the final coefficient test.

**Limits.** The argument uses the continuation surface of the reflected disks and rapid decay of the coordinate oscillations in (10). It does not by itself exclude a separated graph or apply to arbitrary exterior maps.
