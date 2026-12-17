# Two parameter disks and a period relation

**Theorem.** Let $G$ be the exterior of two disjoint closed disks in the plane, including infinity. Let $f$ be rational, one-to-one and regular on the closed exterior, with $f(z)=az+O(1)$ at infinity, $a\ne0$. Assume that the finite poles of $f$ and $f^\#(w)=\overline{f(\bar w)}$ are simple, lie in open reflected tiles and project to pairwise distinct points of the double $Z$ away from the two ordinary infinities. Let $D$ be the bounded solid with exterior $f(G)$, omitting infinity.

For any $k>0$, **any two distinct prescribed directions** $d_1,d_2\in S^1$, and any bounded sound-soft $C^2$ solid $D'$ with connected exterior,
$$
      u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
                \quad(\hat x\in S^1,\ j=1,2)\qquad\Longrightarrow\qquad D=D'.
$$

No test on the derivatives or on the two neighbor values at a pole is required. Together with [the result for three or more disks](all-directions-for-rational-arrays-with-separated-poles.md), this handles every number of at least two disks under the simple separated pole and distinct neighbor value hypotheses.

For nonparallel directions use [the nonparallel theorem](two-nonparallel-waves-without-a-derivative-test.md). Take opposite directions and rotate to $1,-1$. Put $A=ik/2$ and $p=k^2/4$. Use the two waves and their physical conjugates. Work on the parameter disk of any common off-wall zero arc reached on the exterior or a first reflected determination, with projections $P,Q$ to $Z^o$, the double with ordinary infinities and auxiliary pole projections deleted. Use the notation of [the compact projection estimate](opposite-waves-when-one-projection-stays-compact.md), including its cylindrical path size $M$.

With two disks, an infinite reduced list of reflections has no freedom after its first letter. We replace variation of the tail by two facts. The coefficients at the end of a long finite list are analytic functions of a geometric sequence. A linear relation between the two list lengths on enough of the averaging boundary gives a compact analytic equation for the projections.

## 1. Analytic dependence on the length

Fix the starting plane, the first letter and the parity of the length $l=2n+e$, $e=0,1$. Near an ordinary infinity let $T$ be the large physical coordinate. Write
$$
     X_i(T)=u_i+v_i/T+w_i/T^2+\cdots,\qquad 1\le i\le l,\qquad v=v_1 .
$$
A step is the circle substitution in Section 1 of [the rational image theorem](rational-images-of-several-disks.md), followed for evaluation by the physical map in the appropriate plane. There is a single real number $0<q<1$ such that the terminal coordinate for all large $n$ is of the form
$$
                     X_l(T)=F(q^n z(T)),\qquad
             z(T)=z_0+z_1/T+O(T^{-2}),\quad z_0 z_1\ne0 .                \tag{1}
$$
Here $F$ is rational and holomorphic at zero. The same statement holds starting at a finite pole in the variable $X$ given by its physical value, with the length now measured along the simple path away from that pole.

Indeed two successive different substitutions give a Möbius transformation. After a rigid change of parameter putting the centers at $0,d$ with $d>r_1+r_2$, the composition for the order $1,2$ is
$$
                      z\mapsto d+\frac{r_2^2 z}{r_1^2-dz}.
$$
Its matrix has determinant $r_1^2r_2^2$ and trace $r_1^2+r_2^2-d^2<-2r_1r_2$. It has two finite distinct fixed points, one in each disk by nesting for the map and its inverse. The other order gives the inverse and the opposite starting plane gives the conjugates. In a Möbius coordinate with attracting point zero and repelling point infinity, iteration is multiplication by the same $q$ for all choices, the ratio of smaller to larger absolute eigenvalue. Compose this coordinate with the starting local inverse to get $z(T)$. Neither starting point is one of the fixed points since the fixed points belong to the limit set. A last step for odd length can be incorporated in $F$. The attracting limit, also after a last step, is regular for the physical map since it is on the limit set. In addition $F$ has a pole at a **finite nonzero** argument, the preimage of parameter infinity under the final Möbius map, since both fixed points and their images after the last step are finite. In particular $F$ is not a constant plus a monomial.

With $s=q^n$ define $u(s)=u_l$ and $b(s)=v_l$. The latter notation here concerns the terminal derivative, not the first coefficient $v$. Then
$$
                     u(s)=F(sz_0),\qquad b(s)=s z_1 F'(sz_0).             \tag{2}
$$
Both are nonconstant. The functions $1,u,b$ are linearly independent over $\mathbb C$. Otherwise $s u'(s)$ would be a constant multiple of $u(s)-u(0)$, forcing a single nonconstant Taylor term by coefficient comparison. Also $b^2$ is not in the span of $1,u$, since $b$ and $u-u(0)$ vanish to the same finite positive order.

We need the same analytic dependence on $s$ for coefficients propagated through the list. Divide out the leading exponential and the constant reflection signs. Work through degree four in the reciprocal large variable, using $1/S$ on the pole side with $S^2=X$. On an ordinary list let $O_\sigma(T;y)$ be the logarithm of the normalized contribution with a **constant** final opposite argument $y$. Use the transfers and moments of (3) in [the fourth order comparison](fourth-order-comparison-at-two-different-ends.md). Write
$$
 \frac{O_+(T;y)+O_-(T;y)}2
       =\frac{2v}{T^2}+\frac{H_3(s;y)}{T^3}+\frac{J(s;y)}{T^4}
                         +O(T^{-5}).
$$
Then, with functions holomorphic near $s=0$,
$$
             H_3(s;y)=H_0(s)-2b(s)y,\qquad
                       J(s;y)=J_0(s)+J_1(s)y .                            \tag{3}
$$

To verify the dependence on $y$, only the final operator is relevant. Its integral kernel at backward displacement $h$ is
$$
 \left(-p(y-b_0)+\tfrac12 p^2(y-b_0)^2(X_l(T)-X_l(T-h))+\cdots\right)
                                  X_l'(T-h)
$$
with physical anchor $b_0$. Integrate after multiplying by the normalized earlier-to-final input ratio, replacing each $h^j$ by $j!/(\sigma A)^{j+1}$. The ratio starts with $1+O(T^{-2})$, independently of $y$. The even term at degree three is $-2b(s)(y-b_0)$. At degree four the only quadratic term is $p^2 b(s)^2(y-b_0)^2/(2A^2)$, canceled by half the square of the degree two multiplier on taking the logarithm. This proves the claimed affine dependence even when $v\ne0$.

On the pole side we use only the case of a single leading neighbor with power zero and the same normalized odd series for both signs, as justified in Section 3 below. The leading exponential has rate $\sigma\gamma$ in $S$. For fixed leading and exit neighbors and fixed square root, denote the normalized logarithms with constant final opposite argument $z$ by $V_\sigma(S;z)$. Let $t=q^{n'}$ for length $2n'+e'$ from the pole. The average is even in $S$, and
$$
      \frac{V_+(S;z)+V_-(S;z)}2
              =\frac{c_2}{S^2}+\frac{K_0(t)+K_1(t)z}{S^4}+O(S^{-6}).     \tag{4}
$$
The coefficient $c_2$ is independent of length since all finite transfers after the first inverse start at order three. The last derivative is $O(S^{-3})$, and the first term quadratic in $z$ starts at degree six. This gives the stated form.

Here is a verification of analyticity in (3)–(4) for long lists. Act on truncated normalized series by the finite operators and inverses following the initial part. The segment moment rule gives triangular matrices with identity diagonal. A forward operator is identity plus a strictly order-raising matrix, polynomial in the coordinate coefficients and containing a derivative of the distinguished coordinate in each nonconstant entry. Its inverse is a finite sum. After grouping in pairs of steps on fixed parity, a sufficiently late pair has matrix $L(q^j)$ for its pair index $j$, where $L$ is holomorphic near zero and $L(0)=1$ (identity). This follows from (1) for the coordinates of both parities and their neighbors. To allow an index offset use $q^{j+c}=q^c q^j$ for a fixed integer $c$. The initial input and first inverse are fixed. The infinite forward product converges, since the errors are $O(q^j)$. Starting instead at the variable $s$ the missing tail
$$
                    \lim_{N\to\infty} L(q^Ns)\cdots L(qs)L(s)
$$
is holomorphic near zero by local uniform convergence and invertible there. Undo this tail on the infinite product to recover the partial product as a holomorphic function of $s$. A final single step and the final frozen operation preserve this dependence. The same holds for normalized logarithms, which are polynomial operations at fixed truncation. The asymptotic remainders themselves need not be uniform over the histories.

## 2. An integer restriction for ordinary pairs

We will use the following elementary fact. For any nonzero holomorphic germ $G(s,t)$ at $(0,0)$, all sufficiently large positive integers $n,n'$ with
$$
                           G(q^n,q^{n'})=0
$$
lie on a finite union of lines $a_1 n+a_2 n'=a_3$ with integers $a_i$ and $a_1 a_2\ne0$. Indeed take the coordinatewise minimal exponent pairs of the nonzero Taylor series. There are finitely many, since after ordering by increasing first coordinate the second ones strictly decrease. Every exponent dominates a minimal pair. Assign each term to one such pair and factor that monomial from each group, giving a finite sum of monomials times holomorphic units. Their absolute multipliers are bounded above and away from zero on a smaller bidisk. At a zero, two different minimal pairs must have weights $i n+j n'$ within a bounded difference of each other, by domination of a single smallest weight otherwise. The differences are integers and both coordinate differences of the pairs are nonzero. This proves the fact, including the case of a single minimal term where there are no such zeros.

Consider two long nonempty ordinary lists at a point where the common curve extends on the given histories as a sector graph
$$
                          S=T+C_*+o(1).
$$
There are only finitely many choices of first letters, parities and starting planes. For the second list indicate the analogues of (2)–(3) with bars over the names in the following calculation, **without** complex conjugation. Its length parameter is $t=q^{n'}$. Section 1 of [the comparison at reflected ends](opposite-waves-at-two-reflected-ends.md) gives agreement of the signed expansions on the same graph and equality of first coefficients $v=\bar v$. In particular the even coefficients at degree three give
$$
        H_0(s)-2b(s)\bar u(t)=
                    \bar H_0(t)-2\bar b(t)u(s)-4v C_* .                  \tag{5}
$$
Here only the constants of the final opposite arguments enter, since the even contribution of the last operation starts at degree three. If $v=0$ the shift drops out. Otherwise it is bounded by (5), and takes only finitely many values by the exponential relation (3) in that comparison. Both assertions refer to fixed geometric data and $k$.

For each relevant choice (5) is a nontrivial holomorphic equation. Indeed its mixed derivative, up to a fixed factor, is
$$
                     b'(s)\bar u'(t)-u'(s)\bar b'(t),
$$
which cannot vanish identically by (2) and the independence of $1,u,b$. Thus with $l,l'$ the depths of the two terminal tiles, (5) implies one of finitely many relations
$$
                    a_1 l+a_2 l'=a_3,\qquad
                        a_i\in\mathbb Z,\quad a_1a_2\ne0 .               \tag{6}
$$
This holds as soon as both lengths exceed one fixed threshold. In particular, fixing a sufficiently long first list allows only a bounded number of large second lengths, uniformly in the first list.

The use of bars for the second list ends here.

## 3. The same restriction when one end is auxiliary

We first extend the compact projection estimate to the chain of tiles without the lower bound on the two coefficients there. For $Q$ in a fixed compact region of $Z^o$, $P$ at a reflected ordinary end and $l$ sufficiently large,
$$
                         \log|AT|\le C\log(2+M).                          \tag{7}
$$
Suppose otherwise. We can take $l\to\infty$ at centers with $h=\log|AT|\to\infty$ and $\log(2+M)=o(h)$. Use exactly the recentered domains of Sections 2–3 of the compact projection proof. The first coordinate stays on its fixed list with log size between $(1-\epsilon)h$ and $(1+\epsilon)h$, and the ordinary cuts for $Q$ have log size $(1-2\epsilon)h$ up to bounded errors. The only use of its coefficient test (2) was to exclude regular ordinary $Q$ cuts after producing the graph in its Section 1. The signed estimates, the small inverse angular margin and construction of the sector graph there require no such test. Thus on these cuts we have (6), unless the second list is short.

We check that the union of the resulting cuts costs $o(1)$ in the recentered harmonic measure. A fixed depth on this chain corresponds to at most two tile indices. For **any** specified index $m_0$, use the proof in Section 2 of the compact projection estimate for empty lists, translating the convex function to $\psi(I-m_0)$. Here $I$ is the harmonic index on the integer cover advancing across the first seam only, within a bounded distance of the tile index. The derivative bound of the translated convex function is unchanged. The initial height on the indicated tile is bounded since $Q$ starts in a compact set. Hence the mean of the ordinary height restricted to any one index is $O(1+\sqrt h)$, uniformly in that index and the central lift. A fixed number of indices on the ordinary cuts costs $o(1)$. This covers the short lists as well as the bounded number allowed by (6). The contradiction between ordinary and auxiliary height means in Section 3 of the compact projection proof now proves (7).

Section 4 of that proof applies with (7). On a simultaneous deep ordinary and auxiliary pair of lifts with $l$ sufficiently large, either $\log|AT|\le C\log(2+M)$ or the two harmonic lift heights have common singular part. In the latter case take a long second list too, so that the actual final argument there is finite. We show that (6) holds again.

Use Section 1 of [the result for three or more disks](all-directions-for-rational-arrays-with-separated-poles.md). That **fixed pair** calculation uses no branching or number of labels. There are just two neighbors at the pole. Its exit $C$ and the required different incoming value leave exactly one possible incoming member. If the values coincide, the required different value does not exist. Thus whenever the comparison proceeds the unique exceptional member and half-turn calculation apply. In particular (2)–(5) there hold, including the same normalized odd series for both signs. Write
$$
      T=a_* S+o(|S|),\quad S^2=X,\quad
                 \gamma=Aa_*,\quad \gamma^2=-4p(b_C-b_B).
$$
There are finitely many choices for the nonzero $a_*$. The comparison is made at the same continued graph points for both signs.

Use $s=q^n$ for the ordinary list and $t=q^{n'}$ for the length of the simple path from the pole to the final auxiliary vertex. This last length differs from $l'$ by a fixed integer for sufficiently long lists on each side of the chain, since the marked vertex is fixed. Write $Y(t)$ for the limit of the final coordinate at $X=\infty$. It is a nonconstant holomorphic function of $t$ by (1). If $v=0$, the third coefficient of the averaged logarithms in (5) of the cited comparison requires
$$
                       H_0(s)-2b(s)Y(t)=0 .
$$
The equation is nontrivial by (2). If $v\ne0$, the same comparison bounds the constant shift on the selected scales. Pass to a fixed period subsequence there. We have
$$
         T=a_* S+D+L_1/S+O(S^{-2}),\qquad
                    4vD=H_0(s)-2b(s)Y(t).                               \tag{8}
$$
The first displacement $L_1$ ranges over a finite set. In fact the order one terms in (6) of the fourth order comparison depend only on the first ordinary step, the two pole neighbors and $a_*$. All operations with two bounded coordinates begin later.

Average the logarithms through degree four. We may use (3) at $y=Y(t)$, because the true opposite argument differs by $O(S^{-2})$ and the even dependence starts at degree three. Likewise (4) is evaluated at $z=u(s)$ since its even dependence starts at degree four. No sign-dependent displacement is made in this comparison. Inserting (8) gives
$$
   J_0(s)+J_1(s)Y(t)-\frac{3}{8v}\big(H_0(s)-2b(s)Y(t)\big)^2
        -4v a_* L_1=a_*^4\big(K_0(t)+K_1(t)u(s)\big).                   \tag{9}
$$
Indeed the translation terms before eliminating $D$ are $-3D H_3+6vD^2-4v a_*L_1$.

If (9) were an identity, choose three small $t$ with distinct values $Y(t)$. A linear combination of the three equations killing $1,Y(t)$ and retaining $Y(t)^2$ would put $b(s)^2$ in the span of $1,u(s)$. This contradicts (2). Thus (9) is nontrivial. The integer restriction in Section 2 proves (6) also for all these mixed pairs.

## 4. A period on the torus

Use the fixed-origin boundary means of Section 2 of the result for three or more disks. At both ordinary punctures of either projection cut at log size $h$, and at the auxiliary punctures at log height $h^{5/4}$. The auxiliary cuts and artificial circle have mass $o(1)$ by the $O(h)$ height means and the radius argument. Outside a further mass $o(1)$ one has $M\le h^5$, and a triggering ordinary coordinate $T$ has $|\Re(AT)|\ge e^h/h$ by the angular harmonic estimate. At heights above $h^{3/4}$ lists of length at most $\lfloor h^{1/8}\rfloor$ may be discarded by the short-list estimate. These facts do not use the limiting distribution of infinite lists.

The partner cannot be compact. An auxiliary partner has height at least $c h$ by the polynomial growth estimate (7) of the compact projection proof, allowing the inverse margin $h$. Both lists are thus long. The logarithmic bound before the common singular alternative in Section 3 is impossible since $h\gg\log h$. This gives (6) by that section. For an ordinary partner, comparison of signed rates at the same margin puts its size above $c e^h/h$. The growing cone construction of Section 1 of the compact projection proof gives the sector graph, so Section 2 again gives (6). This reasoning applies in either order.

Select a subsequence with a fixed positive mass of one relation (6), fixing the punctures, parities and the two sides of the tile chains. Let $m_P,m_Q$ denote the integer indices of these tiles. Crossing the first seam from the first half to the other raises the index by one, the reverse lowers it by one and the second seam leaves it unchanged. On each chosen side and parity $m_P=\pm l/2+\text{constant}$ and likewise for $m_Q$. The relation becomes
$$
                        r m_P+s m_Q=N,\qquad r,s,N\in\mathbb Z,
                                    \quad rs\ne0 .                         \tag{10}
$$

For clarity the compact double has genus one. The signed seam count defines a primitive integral homomorphism on its first homology, since a loop crossing out through the first seam and back through the second has count one. Choose a lattice basis $\omega_1,\omega_2$ in a uniformization $Z=\mathbb C/(\mathbb Z\omega_1+\mathbb Z\omega_2)$ corresponding to counts one and zero. Let $z_P,z_Q$ be the holomorphic lifts of the two projections to this plane. The count of a path from a fixed base to a specified puncture neighborhood determines the coefficient of $\omega_1$ in its period up to a fixed additive integer, by comparison with one reference path. Loops around the deleted points contribute neither seam counts nor periods on the filled torus. Thus on the selected boundary subset,
$$
     r z_P+s z_Q=z_*+n\omega_2+O(e^{-c' h}),\qquad n\in\mathbb Z,         \tag{11}
$$
where $z_*$ is fixed, by (10) and the exponential closeness to the two punctures in reciprocal coordinates. The constant absorbs both reference paths. We use no bound on $n$ here.

On the full averaging boundary,
$$
               \langle |z_P|^2+|z_Q|^2\rangle=O(1+h).
$$
Indeed the lifted differentials are smooth on the compact surface, so their hyperbolic norms on $Z^o$ are bounded. The Laplacian of each squared modulus is at most a constant times the square of the corresponding pulled back hyperbolic density. The $O(h)$ hyperbolic distance mean gives the estimate by Green's formula. Apply the submean inequality to the logarithm of the modulus of the holomorphic function
$$
               \sin\left(\pi\,\frac{r z_P+s z_Q-z_*}{\omega_2}\right).
$$
Its positive log mean is $O(\sqrt{1+h})$ by the second moment. On the positive fraction in (11) the log is at most $-c'h+O(1)$. Hence the function vanishes identically, removing a possible finite order zero at the origin as in the earlier mean arguments. The lifted linear combination is constant. Because $r,s$ are integers, the projected germ lies on the compact analytic curve given by $rP+sQ=\text{constant}$ in the group law of the torus.

Every required off-wall germ has this property. There is only one marked vertex over each auxiliary projection and the branch of the chain in the other direction avoids it. Section 1 of [the shared projection argument](several-poles-over-the-same-point.md) therefore gives $D'=D$. This proves the theorem.

**What worked.** A long alternating list is evaluated at a power of one common contraction factor. A nontrivial analytic equation on the two powers gives a finite set of possible integer relations on the lengths. The remaining period on the torus disappears inside a sine. The positive logarithm costs only the square root of the cutoff height. [Checks](check_two_disk_periods.py) cover the multiplier, the analytic independence test, the translated fourth coefficient, the integer restrictions and the seam counts.

**Limits.** This argument uses the two-disk parameter exterior and its genus-one double. It requires the finite poles to be simple and separately projected. The physical competitor has no corresponding rational parametrization requirement.
