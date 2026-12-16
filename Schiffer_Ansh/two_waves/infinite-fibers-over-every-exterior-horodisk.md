# Infinite fibers on every component over an exterior horodisk

Assume the [paired cusp hypotheses](paired-cusps-of-a-common-zero-curve.md) for a planar rational exterior with distinct simple nonzero interior poles and two prescribed nonparallel incident directions. Use $P,Q:S\to\mathbb D$ for the projections of the normalized common zero curve of an off-rim arc, as in the [global fiber theorem](infinite-fibers-on-the-normalized-curve.md). The two target disks are universal covers of the punctured parameter spheres, with parameters $t,u$.

**Theorem.** Fix any lift of $t=0$ and any sufficiently small horodisk $D$ there. For **each connected component** $V$ of $P^{-1}(D)$, outside a set of logarithmic capacity zero in $D$, fixing $P=w$ leaves infinitely many distinct $Q$ values in $V$. The same holds with $P,Q$ exchanged at each lift of $u=\infty$.

A horodisk here is a disk internally tangent at the specified boundary point, contained in the lifted puncture chart. In particular every local continuation above that disk must have infinitely many sheets, even if an unlimited number of branch points is allowed. The global fiber theorem alone permits different returns from outside the disk to account for all its infinite valence. We will work entirely within one component.

## 1. Reduction to finitely many logarithms

Assume some component $V$ fails the conclusion. The projection to $D$, normalized to the unit disk and composed with a universal disk cover of $V$, is inner. Indeed the cover lifts to the universal disk of $S$. The first projection stays in one lifted horodisk, so both disk distance functions have bounded circular means by Section 2 of the paired cusp proof. Thus both projections have interior radial limits almost everywhere in their **original** disks. The pair is proper with finite fibers on $S$. A radial path along which the pair has interior limits therefore converges in $S$, since the tail cluster set is connected and contained in a finite fiber. Its limit must project to $\partial D$. Otherwise it lies in $V$ and the covering path lifts to an interior limit in the parameter disk, an impossibility.

Now apply Section 1 of the global fiber proof with the first disk rescaled to $D$. The second disk remains unchanged and only its unconditional Jensen inequality is needed. A finite fiber outside the exceptional set implies that $P:V\to D$ is proper. Indeed if a sequence escapes in $V$ over a compact subset of $D$, it escapes in $S$ as well, so its $Q$ values approach the unit circle. A finite set of $Q$ values gives a finite fiber because the normalization is finite over each pair. Write $n$ for the degree of this proper projection.

Identify $D$ with the right half-plane $\Re Z>0$ by a translated logarithmic cusp coordinate. In terms of the translated physical variables
$$
           X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)},
$$
we have $z=\log X=Z+O(1)$ on the terminal half-plane. The difference is a constant plus a holomorphic function of $e^{-Z}$ vanishing at zero, since $X$ has a simple pole. Thus $z$ is also a valid independent variable on a smaller terminal half-plane, by inversion at zero. All asymptotic estimates below may be restricted to closed subsectors of the right half-plane about the positive axis. In such sectors write $H=\Re Z$.

Here are two facts about the finite projection.

1. For any holomorphic $g:V\to\{\Re w>0\}$, the multiset of $g/Z$ over $Z$ converges to a fixed multiset of finite nonnegative real numbers on these subsectors. To bound $g$, take its $n$ values $g_j$ over a regular point $Z_0$. For every point of $V$ we have
$$
        \prod_{j=1}^n\left|\frac{g-g_j}{g+\bar g_j}\right|
                        \le\left|\frac{Z-Z_0}{Z+\bar Z_0}\right| .          \tag{1}
$$
Indeed divide the holomorphic product by the base factor, use removability at the regular fiber and the maximum principle on the proper preimages of concentric subdisks in the base coordinate on the right. At least one factor on the left is bounded by the $n$th root of the right side. Since $1-| (Z-Z_0)/(Z+\bar Z_0)|\ge c/H$, this gives $|g|\le C H$ on the subsectors.

For $r>0$ use the holomorphic functions with positive real part
$$
                      F_r(Z)=\sum_{P=Z}\frac{1}{g+r Z} .
$$
Here $P=Z$ denotes the rescaled projection and symmetric sums are holomorphic across branching by local boundedness. We claim $Z F_r(Z)$ has a finite nonnegative limit. On the real ray $0<H\Re F_r(H)\le n/r$. In the right half-plane Poisson formula, obtained by transferring the disk formula, this bounds the increasing integrals of $H^2/(H^2+y^2)$ against the positive representing measure and rules out a linear term. The measure is finite. Thus $F_r$ is its Cauchy integral with kernel $1/(Z-iy)$, plus an imaginary constant which is zero since $|F_r(H)|\le n/(rH)$. Dominated convergence gives the claimed limit on every closed subsector.

For every subsequential limit multiset $\{b_j\}$ of $g/Z$ these limits equal $\sum_j(r+b_j)^{-1}$, so the multiset is unique by partial fractions. No denominator can vanish for $r>0$ by $\Re g>0$ in a closed subsector. The multiset is the same along every ray of argument $|\theta|<\pi/2$, so every $b_j$ satisfies $\Re(e^{i\theta}b_j)\ge0$ for all such $\theta$. This proves the assertion.

2. Applied in disk coordinates to $Q$, (1) gives $1-|Q|\ge c/H$ and hence $\log(1/(1-|Q|^2))=O(\log H)$. The same distance bound holds for the first disk. The two Poisson error terms in (2) of the paired cusp proof are $O(\log H)$ here. Indeed their boundary densities have exponential tails, so by Jensen each extension is bounded by a constant times $1+\log(1/(1-|Q|^2))$ or the corresponding first-coordinate expression, using the maximum of the Poisson kernel to bound the exponential moment.

It follows from (2) there that $u$ must approach a puncture with logarithmic height at least $H-O(\log H)$. The end $u=0$ is impossible by the reflected inequality there, since $t$ stays away from all extra punctures. On the preimage of a sufficiently late cone the second projection therefore lies in disjoint lifted end disks. There are at most $n$ connected components over the cone, since each maps properly onto it. Thus only finitely many fixed lifts occur. For each such lift use fact 1 with $g$ the half-plane coordinate of that lift composed with $Q$ on all of $V$. Its real part is the lifted cusp height. The corresponding physical logarithm differs from $g$ by a bounded holomorphic term on that end. Consequently, over a narrower cone in $z$, the sheets split into nonempty groups with
$$
 \begin{array}{ll}
       v=\log Y=b z+o(|z|),&u\to\infty\ \text{or}\ u\to r_j=\bar p_j,\\
       v=-\log(Y-y_0)=b z+o(|z|),&u\to s_j=1/p_j,\quad y_0=B(s_j).
 \end{array}                                                               \tag{2}
$$
Here $B(u)=\overline{f(\bar u)-f(1)}$ and $B'(s_j)\ne0$. Each group has a single fixed lift and $1\le b<\infty$. Indeed the possible slopes are separated, so the groups are open and closed over a late cone and the lower bound on height gives $b\ge1$. All little-oh estimates are uniform over the group. A group need not consist of single-valued functions of $z$.

We record three elementary details used below.

* On a group one may replace the base variable $z$ by $v$ or by $h=(z+v)/2+\mathrm{const}$ over a narrower terminal cone, retaining a finite proper projection of the same degree. For a target $w$ the new function is $l z+o(|z|)$ with $l>0$. Every preimage in the original cone lies in $|z-w/l|<\epsilon|w|$ for a small fixed $\epsilon>0$ and large $w$. Truncate the original cone sufficiently far inside the domain of the estimates. On the boundary of this disk apply Rouché on the base to the product, over the sheets, of the new function minus $w$, comparing with $(l z-w)^m$ for group degree $m$. This gives precisely $m$ roots with multiplicities, also over ramification by the local power coordinate. Compact preimages follow from properness in $z$.
* With any of these base variables, the remaining logarithmic coordinate, or any invertible affine replacement with the base fixed, gives the roots of a monic polynomial with holomorphic coefficients by symmetry. Its discriminant is not identically zero, since the two chosen logarithms determine the point of the product of covering disks on the specified lifts. The normalization is generically one-to-one there. The coefficients and discriminant have at most polynomial growth in the cone by (2). The number of zeros of the discriminant in each block $H\le\Re z\le 2H$ in a narrower cone is bounded by $C H^M$ for some finite $M$, and likewise with the other base variables. Indeed divide by a large power of the base to obtain a bounded nonzero holomorphic function. A translated sector inside the given cone can be mapped to a half-plane by a fixed power and then to a disk. Zeros of the block in a smaller sector have distance at least $c H^{-M}$ from the disk boundary. Jensen's formula bounds the sum of these distances. This also works for degree one, with constant discriminant.
* On a fixed-radius base disk with all values of a holomorphic quantity bounded by $L$, its values over a displacement $r$ from the center are within $C L r^{1/m}$ of the center multiset for degree $m$, when $r$ is small. Scale by $L$ and use Cauchy's estimate on the polynomial coefficients. Substitution of a displaced root in the central polynomial gives a product bounded by $C r$. This estimate also bounds the diameter along any connected lift in that smaller disk by $C' L r^{1/m}$, by joining overlapping disks around the central values. The same proof on a disk of radius proportional to $H$ replaces $r$ by $r/H$.

## 2. The finite second coordinate

In the second line of (2) set $y=Y-y_0$. Write $F,L$ for horizontal and vertical traces and use the signed incident waves $e^{\alpha X+\beta Y}$ as in the [rational arc formula (5)](rational-exteriors-and-algebraic-arcs.md). We first have $b\ge2$. Choose a ray maximizing $\Re(\alpha X)$ with $\Re z=H$ and bounded $\Im z$. Put $T=e^H$. If $b<2$, the vertical trace along a cutoff path and final radial segment in $y$ has log modulus $O(1+H+|y|^{-1/2})=o(T)$ by the extra-pole bound, moving the $O(H)$ turns to a cutoff circle. After subtracting the incident solution the horizontal trace costs $O(H+\sqrt T)$ in log modulus, and the integrated characteristic kernels cost $O(\sqrt T+\log T)$ since $Y$ stays bounded. This contradicts the growing incident term at the zero.

We next show on a smaller cone, for any fixed $\epsilon>0$, that
$$
  \Re(\alpha X)\ge\epsilon T
   \quad\Longrightarrow\quad
       U_X(X,Y)=e^{\alpha X+\beta Y}(\alpha+o(1))                           \tag{3}
$$
at the zeros on the group. Here $U_X$ is at fixed second coordinate. We supply the estimates because ramification in $z$ has not yet been excluded.

Follow a horizontal segment in $z$ from $\eta H+i\Im z$ to $H+i\Im z$, where $\eta>0$ is small and fixed with $b\eta<1$. Narrow the final cone so the entire segment stays in the previous cone. Lift this segment continuously backwards from the desired sheet, continuing through the finitely many branch values by local power coordinates. On each unit segment with real coordinate near $j$ the length in $Y$ is at most
$$
                            e^{-bj+o(j)} .                                 \tag{4}
$$
Indeed on fixed larger disks $|y|\le e^{-bj+o(j)}$. At a point at distance $\delta$ from the discriminant zeros, capped at a small constant, the disk of radius $\delta/2$ admits a holomorphic sheet. The last observation of Section 1 and Cauchy give a derivative bound $C e^{-bj+o(j)}\delta^{1/m-1}$. The integral of this distance factor on a unit segment is bounded by a constant times one plus the number of nearby zeros, by summing the integrable bounds for individual zeros. This polynomial factor is absorbed in $o(j)$, proving (4) also through the branch points.

For the scattered field put $l=L-e^{\beta Y}$ in the translated coordinates. The integrated characteristic formula at each point of this lifted segment expresses $l(Y)$ as the negative incident wave, horizontal and initial-history terms, and a vertical integral with kernel $\pm X J'(X(Y-w))$ against $l(w)\,dw$, where
$$
                       J(a)=\sum_{j\ge0}\frac{(-\lambda a)^j}{(j!)^2}.
$$
The path to the initial $Y$ uses a fixed access, cutoff turns and a radial segment as above. On that path the log cost of $l$ is $O(H)+e^{b\eta H/2+o(H)}$. All terms other than the incident wave and the vertical integral along the lifted segment are bounded by $\exp(o(T))$, uniformly for every partial segment. Indeed the horizontal scattered trace costs $O(H+\sqrt T)$ in log modulus, as do the kernels on bounded vertical histories up to polynomial factors. These estimates persist for one partial $X$ derivative of these history terms.

For a partial endpoint of radius $r=|X|$ use the weight $\exp(\mu r)$ with $\mu=\Re(\alpha X)/r\ge\epsilon$, constant on this ray. On the earlier part $|X_{\rm old}|\le r/2$ the weighted kernel costs at most $C r e^{C\sqrt r-\epsilon r/2}$ and the length is bounded. On the rest (4) gives length $r^{-b+o(1)}$ and kernel at most $C r$ since both vertical differences are $O(r^{-b+o(1)})$. Thus the weighted integral norm is $o(1)$ uniformly on the segment, as $r\ge T^\eta$. The uniform history error needs a separate estimate.

Separate the inequality for $|l|$ into the incident source bounded by $C e^{\mu r}$ and the uniform history source $E=\exp(o(T))$. Iterate the nonnegative integral operator given by absolute values of the kernel. Its iterates on the first source sum to at most $2C e^{\mu r}$ by the preceding weighted estimate. For the second, expand the absolute kernel as a series in $\lambda T$ and vertical arclength. If $d$ is the arclength between two times, the kernel with respect to arclength is at most
$$
             \sum_{p\ge1}\frac{(\lambda T)^p d^{p-1}}{p!(p-1)!}.
$$
An ordered product with indices $p_1,\ldots,p_j$ integrates to at most
$$
           \frac{(\lambda T L_*)^{p_1+\cdots+p_j}}
                {(p_1+\cdots+p_j)!\prod_i p_i!},
$$
by convolution on total length $L_*$ of the segment. The sum over compositions is at most $\exp(2\lambda T L_*)$ including the identity. Since $L_*\le e^{-b\eta H+o(H)}$, the second source contributes only $\exp(o(T))$. These convergent bounds justify iteration for each finite segment. We obtain $|l|\le 2C e^{\mu r}+\exp(o(T))$ everywhere on it.

Differentiate the integrated formula at the final point with $Y$ fixed. The derivative of $XJ'(X(Y-w))$ is $-\lambda J(X(Y-w))$. On the final half the integral of the incident bound is therefore $O(T^{-b+o(1)}e^{\mu T})$. On the earlier part it is $O(e^{\mu T/2+C\sqrt T})$. The uniform error still gives $\exp(o(T))$. This proves (3).

At each point choose one of the four signed fields with $\Re(\alpha X)\ge \epsilon T$, possible uniformly by nonparallelism. Formula (3) makes the zero curve locally a graph in $Y$, hence the projection to $v=-\log y$ is unramified. The finite proper projection over a smaller $v$ cone from Section 1 thus splits there into holomorphic branches. On each branch $z=v/b+o(|v|)$, with derivative tending to $1/b$ on smaller cones by Cauchy's formula. This is precisely the input (1)–(2) of the [full-turn argument at a finite second coordinate](atomic-approaches-to-extra-poles.md), with $T$ there equal to $X$ and mass ratio $1/b$. Its Sections 2–3 require only these logarithmic asymptotics and the zero identity. One turn in $v$ contradicts the vertical trace comparison there. This excludes the second line of (2).

## 3. Both coordinates grow

For the first line of (2), use the independent variable $h$ and the remaining variable $x$ from the [unequal-rate lemma](two-growing-coordinates-unequal-rates.md),
$$
    R=2\sqrt{-\lambda XY}=e^h,\qquad
    s=R/(2X)=e^x,\qquad x=ch+o(|h|),\qquad c=\frac{b-1}{b+1}\in[0,1).
$$
There is a proper projection over a terminal $h$ cone by Section 1. Write $H=\Re h$, $K=e^H$ and let $\Delta$ be the discriminant for the values of $x$ over $h$. We claim that every elementary symmetric function of these values has a finite limit on the real $h$ ray, with exponentially small error in $H$. In particular $c=0$.

First consider points $|\Im h|\le H^{-1}$ at distance at least $H^{-L}$ from the zeros of $\Delta$, for any fixed large $L$. Each branch there satisfies
$$
                         |dx/dh|<K^{-\delta},
                   \qquad \delta=(1-c)/16                                  \tag{5}
$$
eventually. We explain the uniformity of this claim.

On the disk of radius $H^{-L}/2$ the branch is holomorphic and bounded by $C H$, so the first two derivatives on the half disk are bounded by fixed powers of $H$. The local lemma (4) in the unequal-rate proof still holds at the stated points if its angular estimate is available on a disk of radius $H^{-L'}$ for some fixed $L'>L+1$. Indeed on failure of (5) use an $h$ disk of radius $\epsilon K^{-\delta}H^{-M_1}$ in its inverse argument, for a sufficiently large $M_1$ absorbing the second derivative bound. This gives an inverse disk of radius $4d$ with $d=\epsilon' K^{-2\delta}H^{-M_1}$. All subsequent estimates there are unchanged since $N/(K d^2)$ still tends to zero by a power, and $\log(1/d)=O(\log K)$. The small imaginary part at the center leaves $|\arg R|<1/10$. The amplitude always has a fixed holomorphic radius in its own variable near the evaluation point.

For completeness verify the angular estimate on any proposed sequence of failures. Select a subsequence with $s$ tending to a limit on the sphere. By taking $L'$ sufficiently large, $x$ varies by $o(1)$ on the specified small disks. If $c>0$, only the horizontal trace can carry an incident exponential, since otherwise $|X|=o(|Y|)$ and the vertical growth of one signed field dominates by the characteristic formula. The entire argument of Section 2 of the unequal-rate proof for its amplitude (10) now applies, since the logarithmic choices are fixed on the group and the same bounds hold on the small disks. If $c=0$ and only the horizontal trace carries an incident term, the three limits $0,\infty$ and finite nonzero are treated exactly as in Section 1 of the [exterior pole proof](no-atoms-at-the-exterior-poles.md). The first is impossible by dominance and the other two give the nonzero amplitude with the required exponential estimate. Those arguments need only $o(1)$ variation on the disks.

When both traces carry their incident terms, $|\Re x|$ is bounded on the entire smaller cone. Indeed either unbounded sign would give a sequence with one coordinate negligible compared to the other, already excluded by dominance and nonparallelism. Here the bounded turns assumption in the original dominance estimate is unnecessary, since the lifted angles are $O(H)$, and (9) of the unequal-rate proof adds only $O(H)$ to the log cost. This implies $o(1)$ variation of $x$ along every connected lift over a disk of fixed radius about $h$, including through branch points. To see it, apply (1) on a base disk of radius proportional to $H$ to a conformal disk coordinate of the fixed vertical strip containing $x$. The center can be chosen regular within distance one of $h$. The disk version of (1) follows by the identical proof with disk automorphisms. Each value lies within pseudohyperbolic distance $O(H^{-1/m})$ of one of the $m$ central values. In a fixed vertical strip this implies Euclidean distance $O(H^{-1/m})$ because the hyperbolic density is bounded below by a positive constant. Connectedness and at most $m$ disks give the assertion.

Consequently the choice of direction and sign in Section 1 of the exterior pole proof works here as well. In the case requiring a small fixed rotation of $R$, lift the segment to that angle from the selected point. The value of $s$ has the same limit, so strict dominance gives the same contradiction. For the zero-amplitude estimate there, lift back to the real ray and use that estimate there. The amplitude in the logarithm of $s$ uses the same determinations because $sX=-\lambda Y/s=R/2$ with fixed logarithmic constants. The exponential estimate on the small disks now follows from (3) there. This proves (5) in all cases.

Let $e_j(h)$ be an elementary symmetric function of the $m$ values of $x$. Off the excluded disks in (5) we have $|e_j'|\le C H^{m}e^{-\delta H}$. To get the bound on the real ray, center a circle at real $H$ of radius between $1/(4H)$ and $1/(2H)$ avoiding all excluded disks on its circumference. This is possible for $L$ sufficiently large by the polynomial count in Section 1, since each zero removes at most $C H^{-L}$ of the available radii. The maximum principle for $e_j'$ gives the same bound up to a constant at the center. Integration on the real ray proves the claim about limits and excludes $c>0$.

## 4. Return of the multiset

Each $e_j$ converges to the same constant on every fixed horizontal strip as on the real ray. Indeed $e_j$ has polynomial growth there by (2). Apply the strip estimate (8) of the exterior pole proof to the difference from its limit, using the exponential rate just obtained at the bottom and dividing first by a sufficiently large power of $1+h$ for boundedness at the top. Taking a wider strip than needed absorbs the polynomial upon undoing this division. Use the lower strip as well. Thus the roots $x$ split into clusters at fixed finite limits $x_0$ on any fixed strip, with the same multiplicities for all sufficiently late $h$. The symmetric functions within each cluster are holomorphic there by separation.

Consider one cluster. On thin strips about $\Im h=0$ and $\Im h=4\pi$, the angular estimates (3) of the exterior pole proof hold for every root in this cluster. The choice of amplitude uses only the limit $e^{x_0}$, the fixed lifted ends and the logarithmic constants, so on each of the two strips we use one amplitude throughout the cluster. The amplitudes can differ between the strips. Write $\tau=e^{-h/2}$. The argument through (7) of that proof, applied to all roots, has the following consequences.

* On each of the thin strips, $(x-x_0)/\tau$ is bounded and approaches the finite set of simple Hermite roots for the chosen amplitude. The number approaching each root is constant along the strip for sufficiently large $\Re h$ by continuity of multisets and separation. No labeling of the original sheets is needed.
* For every large integer $N$ each scaled value near a Hermite root is approximated by the corresponding holomorphic implicit root $z_N(\tau)$ of that proof. In terms of $x$ the approximants $x_0+\tau z_N(\tau)$ are uniformly bounded on $|\tau|\le d/\sqrt N$ with fixed $d>0$. For fixed $N$ their errors on the actual strip are $O_N(|\tau|^{2N-n_*+1})$, where $n_*$ is the larger of the two amplitude vanishing orders. At $N=\lfloor\epsilon e^{\Re h}\rfloor$ the errors are $O(\exp(-c_1 e^{\Re h}))$ for sufficiently small $\epsilon>0$. These are uniform error estimates by (5)–(7) there and the nonzero derivative at each simple polynomial root.

Now take each elementary symmetric function within the cluster and approximate it by the same symmetric function of these approximants with the indicated multiplicities. Boundedness preserves all the error estimates. Thus each such symmetric function has an expansion in integer powers of $\tau$ on each thin strip. The coefficients agree on the two strips by (8) of the exterior pole proof, since the function is bounded on every fixed intervening strip, however wide. More explicitly, for agreement through degree $j$ apply that estimate to the error of the first expansion through degree $j$ with strip height $M$ satisfying $(j+1)(1-4\pi/M)>j$.

The two holomorphic approximants to this symmetric function therefore agree at zero through at least degree $2N-n_*$. At the varying $N$ above, take $\epsilon$ small enough to have $|\tau|\le d/(2\sqrt N)$. Their difference is bounded by $C2^{-2N+n_*}$ there by the maximum principle after removing the zero. Since $\tau$ is unchanged by adding $4\pi i$ to $h$, we obtain for the symmetric function $E$
$$
                    |E(H+4\pi i)-E(H)|\le C e^{-c_2 e^H} .
$$
As in (9) of the exterior pole proof, substitute $h=2\log(L+\sqrt v)$ for large fixed $L$ and $\Im v>0$. The bounded holomorphic difference would have nonintegrable negative boundary logarithm on the positive ray unless identically zero. Hence every cluster polynomial has coefficients holomorphic in $\tau$ through zero.

Its discriminant is not identically zero. On a small punctured disk it has no zeros, so the roots permute under a circuit. A finite number of turns returns each root, which is bounded and thus holomorphic on the resulting finite root cover through zero. The formulas $X=R/(2 e^x)$ and $Y=-R e^x/(2\lambda)$ now give convergent Laurent series with equal pole orders on that cover. Section 3 of the [algebraic arc proof](rational-exteriors-and-algebraic-arcs.md), starting at (12), excludes precisely these germs by the opposite square root and the equal-order Laplace test. It only uses the local series and the continued zero identities, which hold on the starting sector and hence throughout bounded turns by continuation. This excludes the first line of (2) as well and proves the theorem.

**What worked.** The finite projection gives simultaneous bounds for all the lifted logarithms. Integrable estimates at branch points control the finite-coordinate case. In the other case, taking symmetric functions before comparing the two turns allows arbitrary permutations and infinitely many branch points approaching the end.

**Where this stops.** A connected component over a horodisk can in principle have infinitely many sheets. For that case the finite products, discriminant count and symmetric functions used in the proof are unavailable. The theorem concerns the normalized complex zero curve, not the number of physical obstacles.

[Checks](check_horodisk_fibers.py) test the multiset identity, the ordered length bound, and the agreement of coefficients with permuting roots.
