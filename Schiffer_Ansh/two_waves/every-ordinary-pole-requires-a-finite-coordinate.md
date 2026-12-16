# An ordinary exterior pole must be paired with a finite physical coordinate

Assume the [paired cusp hypotheses](paired-cusps-of-a-common-zero-curve.md). The planar sound-soft obstacle has regular univalent rational exterior map
$$
          f(w)=a w+b+\sum_{j=1}^N\frac{c_j}{w-p_j},\qquad
                   ac_j\ne0,\quad 0<|p_j|<1
$$
with distinct poles. Fix two nonparallel directions at any $k>0$. For a reached common zero arc off the rim take the parameter disk of its normalized complex curve. Write $t,u$ for the two continued parameters, $\xi,\eta$ for the corresponding projections to covering disks, and use
$$
 X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)},\qquad
                   r_j=\bar p_j,\quad s_j=1/p_j .
$$

**Theorem.** For every fixed lift $a_0$ of $t=0$ and $b_\infty$ of $u=\infty$,
$$
 \mu_{\xi,a_0}\le\tfrac12\sum_{b'\in\mathcal C(\{s_j\})}\mu_{\eta,b'},
 \qquad
 \mu_{\eta,b_\infty}\le\tfrac12\sum_{a'\in\mathcal C(\{r_j\})}\mu_{\xi,a'} . \tag{1}
$$
The sums are over all indicated lifts and the measures have the separate-lift interpretation of the paired cusp theorem. In particular some fixed lift in each sum must have a nonzero common part with the left side. When $t$ reaches the ordinary exterior pole $0$, every allowed partner has $Y$ finite and regular, and the partner height measure must be at least twice as large on its part. The same conclusion holds with coordinates exchanged.

The [ordinary exterior separation theorem](separating-the-two-exterior-measures.md) already excluded a partner at $u=\infty$. We exclude every $u=r_j$ here, including arbitrary continuous singular mass and infinite branching. The main step is to use one favorable point to obtain a sequence to which the [incident pole comparison](different-poles-of-the-two-angular-integrals.md) applies.

## 1. Points with a nearly balanced ratio

Suppose $\mu=\mu_{\xi,a_0}$ and $\nu=\mu_{\eta,b}$ at a specified $u=r_j$ have nonzero common part. Put $\sigma=(\mu+\nu)/2$, $\tau=(\nu-\mu)/2$. By [equality of shared densities](equal-densities-at-two-growing-coordinates.md), $d\tau/d\sigma=0$ on a set of positive $\sigma$ measure. Let $Z,V$ be the global half-plane coordinates with real parts the corresponding Poisson integrals for $\mu,\nu$. Write
$$
           h=(Z+V)/2,\qquad x=(V-Z)/2,\qquad H=\Re h.
$$
Fix $\epsilon=1/100$. For every sufficiently small fixed phase window modulo $2\pi$, about any prescribed phase, there exist points for arbitrarily large $R$ with
$$
    R\le H\le 2R,\qquad |\Re x|\le\epsilon R,\qquad
        |\Im Z|+|\Im V|\le 2R^2,\qquad
            \Im h\text{ in that window modulo }2\pi .                     \tag{2}
$$
Indeed use the area calculation of [Section 1 of the growth-rate proof](gap-in-paired-growth-rates.md) with differentiation value $c=0$. To specify why the zero value works, after moving the disk origin the mass of $|\tau|$ is at most $\eta_0 H(0)$ for arbitrarily small $\eta_0$. Formula (5) there with the periodic cutoff gives weighted $|h'|^2$ area at least a fixed positive multiple of $R H(0)$ inside the selected phase and height band. The error estimate for the Poisson integral of $|\tau|$ deletes $|\Re x|>\epsilon R$ at cost at most $C R H(0)\sqrt{\eta_0}/\epsilon$. Formula (6) deletes $|x'|>|h'|/2$ at cost at most $C R H(0)\eta_0$. On the remainder $|Z'|,|V'|\ge |h'|/2$. The Jensen estimate for the two tails in imaginary part therefore costs $O(H(0))$. This proves (2), without attempting any lower bound for $|x'|^2$ itself.

With $\lambda=k^2/4$ set
$$
         T=2\sqrt{-\lambda XY}=e^{h_1},\qquad s=T/(2X)=e^{x_1}.
$$
In the two lifted ends use fixed logarithms. Near the points (2), $h_1-h$ and $x_1-x$ equal fixed constants up to $O(e^{-(1-\epsilon)R})$ by the simple pole charts. Thus we can choose the window so the actual $h_1$ is within a small fixed angular distance of $2\pi i n$ in imaginary part. Denote the actual value of $x_1$ at the selected point by $x_*$. We have
$$
             -C\le\Re x_*\le 2\epsilon R,\qquad |x_*|+|n|\le C R^2 .        \tag{3}
$$
For the lower bound, if $|s|\to0$ then $|Y|=o(|X|)$. A signed incident plane has $\Re(\alpha X)\ge c |X|$ by nonparallelism. Subtract that plane in the [characteristic formula (5)](rational-exteriors-and-algebraic-arcs.md). The log cost of the remainder is bounded by $C(1+R^2+\sqrt{|X|}+|Y|+\sqrt{|XY|})=o(|X|)$, using the polynomial winding bound. Thus the zero is impossible in that limit.

## 2. A circle which no zero can cross

Pass to a subsequence on which $e^{x_*}$ tends to a finite nonzero limit or to infinity. We may prescribe the phase windows in (2) arbitrarily small along this subsequence by first taking a diagonal sequence of shrinking windows and increasing $R$. We shall use a sufficiently small fixed $d>0$ and all points of the product chart
$$
  \Re h_1>R-2-C_0,\qquad |\Im h_1-2\pi n|<d,\qquad |x_1-x_*|\le 2d,          \tag{4}
$$
where $C_0$ bounds the real coordinate correction in Section 1. In particular the selected point is strictly inside. For large $R$ the product chart is valid throughout (4). Indeed $\log X=h_1-x_1-\log 2$ and $\log Y=h_1+x_1+\mathrm{const}$ range in lifted half-planes of the two simple poles. Inverting each chart separately gives a unique point of the product of the covering disks. The logarithms recover $(h_1,x_1)$ there.

Choose a signed incident exponent $\alpha$ with $\Re(\alpha/e^{x_*})\le0$ in the limiting sense for a finite limit, and any sign in the infinite case. The angular formula used in (3) of the [incident pole comparison](different-poles-of-the-two-angular-integrals.md) gives at any common zero in (4)
$$
  I=\sqrt{\frac{T}{2\pi}}\int_{-\theta_0}^{\theta_0}
            e^{-T(1-\cos\theta)} A(x_1+i\theta)\,d\theta
                                  =O(e^{-c_1 K}),\qquad K=|T|.             \tag{5}
$$
Here the same amplitude $A$ is used throughout (4), though it can depend on $n$. In the finite case use the contour enclosing the incident pole and bulging about its argument as in that proof, with the strict gaps preserved for small $d$. In the infinite case $|s|\to\infty$ and $|s|\le C e^{2\epsilon R}$, so the terminal-ray extension from Section 2 of the [unequal-rate proof](two-growing-coordinates-unequal-rates.md) applies uniformly. The terminal trace log costs including compact histories are bounded by $C(1+R^2+|s|+K/|s|+\sqrt{K |s|})=o(K)$ in this last case, also when $\Re h_1$ increases without bound. In the finite case separate the incident term before the same estimate of the small traces. The integer shifts of the Laplace rays are fixed by the logarithms in (4) and $n$. Consequently
$$
 \mathcal B(w)=(e^w-\alpha)A(w)\ \text{is entire},\qquad
 \log^+|\mathcal B(w)|\le C(1+R^2+e^{|\Re w|}+|\Im w|),\qquad
                  \mathcal B(w)=\alpha\quad(e^w=\alpha).                  \tag{6}
$$
These are the bounds of (10) of the growth-rate proof. The pole of $A$ stays a fixed distance from the angular interval by the sign choice and small $d,\theta_0$.

We claim there is a radius $d\le\rho\le 2d$ such that no zero in (4) has $|x_1-x_*|=\rho$. Choose $w_0$ with $e^{w_0}=\alpha$ nearest $x_*$ in imaginary part. Take
$$
         L=\max(\Re x_*,0)+C_2
$$
with $C_2$ a sufficiently large fixed constant so the disk $|w-x_*|\le 2d+\theta_0$ has a margin of at least five inside $|w-w_0|\le L$. The log upper bound in (6) on the disk of radius $L+2$ is at most $e^{3\epsilon R}$ for large $R$. By Jensen at $w_0$ there are at most $e^{4\epsilon R}$ zeros $w_j$ in the disk of radius $L+1$. Factor out the finite Blaschke product inside a circle of radius between $L$ and $L+1$ avoiding the zeros. As in Section 3 of the growth-rate proof, the remaining zero-free factor has log modulus in absolute value and first logarithmic derivative at most $e^{4\epsilon R}$ on the disk with the stated margin. This follows by Harnack and interior derivatives for the deficit from the log upper bound, using $\mathcal B(w_0)=\alpha$. The denominators of the Blaschke factors contribute at most $C e^{4\epsilon R}$ in total to the logarithmic derivative.

Choose $\rho$ in $[d,2d]$ avoiding every $|w_j-x_*|$ by at least $e^{-6\epsilon R}$. This is possible since the total excluded length is at most $2e^{-2\epsilon R}$. For $w$ on the resulting circle, the product gives
$$
 \log|A(w)|\ge-e^{12\epsilon R},\qquad
 \left|A(w+i\theta)/A(w)-1\right|
           \le \exp(e^{12\epsilon R}|\theta|)-1 \qquad (|\theta|\le\theta_0).
$$
Indeed each Blaschke factor there has modulus at least $e^{-6\epsilon R}/(2L+2)$, and each numerator ratio differs from one by at most $e^{6\epsilon R}|\theta|$. Multiply these bounds using $\left|\prod (1+u_j)-1\right|\le\prod(1+|u_j|)-1$, and integrate the logarithmic derivatives for the remaining factors including $1/(e^w-\alpha)$.

Thus $I/A(x_1)=1+o(1)$ uniformly on this circle, since $e^{12\epsilon R}=o(\sqrt K)$. This follows by scaling $\theta$ by $\sqrt K$ in the normalized Gaussian integral, using $\Re T\ge c K$ and the preceding ratio bound for domination. It contradicts (5), as claimed.

## 3. Keeping one determination

Fix one such sufficiently large $R$, and now keep its integer $n$, point $x_*$ and circle fixed. In the product of the open $h_1$ strip of (4) with the disk $|x_1-x_*|<\rho$, the original normalized curve through the chosen point projects properly onto the strip. More explicitly, take the connected component of its preimage in the normalization through that point. The pair of projections is proper with finite fibers over compact subsets of the product of covering disks. Above a compact set of strip values the closed ratio disk has compact image in the product, and its boundary contains no common zero. Thus the restricted map to the strip is proper, including on that component. Its projection cannot be constant, since then the component would be a compact Riemann surface carrying the nonconstant coordinate $x_1$, or the whole pair would be constant. A nonconstant proper map has open and closed image. It therefore covers the strip.

Take $h_1=H'+2\pi i n$ with $H'\to+\infty$ and pass to a subsequence of corresponding points with $x_1$ converging inside the closed ratio disk. This contradicts the incident pole comparison. This use of properness is confined to a cylinder with an excluded side boundary. We have not supposed a finite projection on the full curve.

## 4. The remaining coefficient

The separate-lift splitting of the paired cusp theorem and ordinary exterior separation now leave only $u=s_j$ for $t=0$. Fix one such pair. Use $Z,V,\sigma,\tau$ as above, now taking $V$ at this new end. Here $Y\to y_0=\overline{f(1/\bar p_j)-f(1)}$ and $-\log(Y-y_0)=V+O(1)$ by exterior regularity. On the common part where both densities are positive, $c_*=d\tau/d\sigma$ is nonnegative by the original coefficient-one estimate. If $\nu$ had density less than twice that of $\mu$ on a set of positive common measure, choose a differentiation value $0\le c<1/3$ there. The proof of (2) with $\tau-c\sigma$ in place of $\tau$ gives points with
$$
  R\le H\le 2R,\qquad |\Re x-cH|\le\epsilon' R,\qquad
             |\Im Z|+|\Im V|\le 2R^2,
$$
for arbitrarily small fixed $\epsilon'>0$. In the deletion using derivatives take $|x'-c h'|\le(1-c)|h'|/2$, so both derivatives used in the Jensen tail estimate still dominate $|h'|$ up to a fixed factor.

Thus $\Re Z,\Re V$ both grow at least linearly in $R$ and $\Re V\le(2-\delta)\Re Z$ with fixed $\delta>0$. This is impossible. The extra-end log cost of the vertical trace up to the endpoint is at most
$$
                  C(1+R^2+|Y-y_0|^{-1/2})=o(|X|)
$$
by (4) of the [finite-coordinate proof](atomic-approaches-to-extra-poles.md), using the cutoff turns and a radial terminal segment. The horizontal scattered trace and kernels with bounded $Y$ cost at most $C(1+R^2+\sqrt{|X|})$ in log modulus. Subtracting the plane and choosing a signed field with $\Re(\alpha X)\ge c' |X|$ gives the contradiction. This proves the factor $1/2$ on each shared part, hence (1) by the countable splitting and exchange of coordinates.

**What worked.** The shared measure gives one favorable point even at equal densities. A fixed circle around its logarithmic ratio then excludes escape while the height grows, which makes the two different incident poles decisive. No uniform bound on the eventual turn number or the eventual limiting ratio across different starting points is needed.

**Where this stops.** An ordinary pole may still pair with an additional end where the other physical coordinate is finite. Inequality (1) restricts the measure needed for that pairing. It does not yet exclude it.

[Checks](check_trapped_ratio.py) test the radius selection, the relative Gaussian bound and the factor of two.
