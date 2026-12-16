# Canceling a low angular mode with two prescribed waves

Use closed sound-soft solids in the plane, with $C^2$ boundaries and connected exteriors. Scale lengths by the wavenumber so $k=1$. Compare $K\cup A$ and $W\cup A$ where the central solids and the two configurations are admissible, $A$ is disjoint from $W$, and
$$
 \overline B_{a-\delta}\subset K\subset\overline B_{a+\delta},\qquad
 \overline B_{b-\delta}\subset W\subset\overline B_{b+\delta},\qquad
                     A\subset\{b-\delta\le|X|\le b+\delta\}.       \tag{1}
$$

**Theorem 1.** There are fixed radii
$$
                  a=164.509256044373714\ldots,\qquad
                  b=189.642299360348155\ldots
$$
and $\delta>0$ such that any two prescribed unit directions with $|d_1+d_2|<\delta$ distinguish the two configurations by their full complex far fields. In particular this holds for **opposite directions**. The surrounding components may have arbitrary number, sizes, positions and shapes subject to (1). No lower bound on transmission or clearance is required.

At these radii the annulus has a four-dimensional Dirichlet eigenspace at one, with angular orders **1 and 179**. The [single real field argument at orders 170 and 179](arbitrary-material-at-a-four-dimensional-annulus.md) uses that every nonzero solution in the limiting annulus oscillates rapidly. Here the order-one solutions can change sign only twice around a circle. The extra wave supplies enough real fields to cancel this entire two-dimensional space. The issue then is to control an exterior combination whose coefficients are unknown.

We use a bound on **all** zeros, counted with multiplicity, for a three-dimensional real space of disk derivatives. The bound proved below is 342. The corresponding inner derivative must change sign at least 358 times. The [interval certificate](check_canceling_low_mode.py) treats a continuum of real coefficients, including arbitrarily small ratios and exact cancellations.

## 1. A criterion for a general pair of circular limits

Let $E$ be the real Dirichlet eigenspace at one in $a<|X|<b$. For an integer $M\ge1$, let $E_{<M}$ be the sum of its spaces of angular orders less than $M$ and put $l=\dim E_{<M}$. For a fixed pair of distinct incident directions form the four real total fields of $\overline B_b$ by taking the real and imaginary parts for each direction. For $c\in\mathbb R^4$ let $g_c$ be the outer normal derivative of their combination with coefficients $c$.

**Proposition.** Suppose there is a real linear subspace $L\subset\mathbb R^4$ of dimension at least $l+1$ such that
$$
       \#\{\text{zeros of }g_c\text{ on the circle, with multiplicity}\}
                                   <2M\quad(0\ne c\in L).           \tag{2}
$$
Then for some $\delta>0$, all pairs in a neighborhood of the given directions distinguish all configurations in (1).

**Proof.** If the conclusion fails take matches with $\delta_n\downarrow0$ and directions tending to the specified pair. Write $F_n$ for the four real total fields of $K_n\cup A_n$. On a fixed closed subannulus $J$ of positive width strictly inside the limiting annulus impose
$$
                  \int_J (c_n\cdot F_n) f\,dX=0
                                 \quad(f\in E_{<M}).                \tag{3}
$$
These are $l$ real linear conditions. Choose a unit $c_n\in L$ satisfying them and pass to $c_n\to c\in L$.

We explain the varying-row details of [Theorem 2 of the sign comparison](arbitrary-material-at-a-four-dimensional-annulus.md). On fixed compact subsets outside $\overline B_b$, $c_n\cdot F_n$ tends to the real field for the disk with limiting directions and coefficients $c$. Indeed the fields there agree with those for $W_n\cup A_n$. For each direction separately rotate the configurations to keep that direction fixed. The disk inclusions persist. The collar estimates and exterior convergence in [Section 1 of the wall argument](when-the-layer-collapses-onto-the-wall.md) apply, then rotate back. The limiting field is nonzero by independence for the disk, also for opposite waves. Consequently the [sequential real doubling estimate](planar-doubling-along-fluid-paths.md) applies to this very sequence, without any estimate of the rate of convergence of the coefficients.

Divide $c_n\cdot F_n$ by its supremum in absolute value on a fixed small disk strictly within the annulus near $b$. After extraction the limit $V$ is nonzero and in $E$ by the two radial boundary comparisons in the sign proof. In detail, doubling propagates the normalization to compact subsets of the annulus. Near $a$ the zero extension through $K_n$ is bounded in modulus by a constant times $|X|-a+\delta_n$ on $|X|\ge a-\delta_n$ in a short collar, using the quadratic supersolution and bounded values on a fixed inner-annulus circle. Near $b$ inside $W_n$ the analogous bound is a constant times $b+\delta_n-|X|$ by the zero wall. Thus both limiting traces are zero. On $J$ the convergence is uniform, so (3) eliminates every order below $M$ by angular orthogonality and the positive norm of each mode on $J$.

The nonzero outer derivative of $V$ is a real trigonometric polynomial supported on orders at least $M$. It must have at least $2M$ strict sign changes. Otherwise the product of half-angle sines centered at the sign changes is a trigonometric polynomial of degree less than $M$ with the same sign changes. Its product with the derivative has fixed sign and nonzero integral, contrary to orthogonality. Use the constant one in case of no changes.

The sign comparison now gives at least $2M$ zeros of $g_c$, counting multiplicity. Its path argument uses the inner compact convergence and zero-wall estimate just checked, and smooth compact convergence on the outside before normalization. In particular it has no lower bound requirement on the normalizing supremum. This contradicts (2). $\square$

## 2. The coefficient space and the annulus

For opposite directions rotate to $d_1=(1,0)$, $d_2=(-1,0)$. Take $L$ spanned by both real components of the first wave and the real part of the second. Apart from the positive factor $2/(\pi b)$ the first complex normal derivative is
$$
 G(\theta)=\sum_{j\in\mathbb Z}
        \frac{i^{|j|-1}}{J_{|j|}(b)+iY_{|j|}(b)}e^{-ij\theta} .
$$
This follows from the Bessel Wronskian as in [the disk calculation](a-thin-layer-with-one-opening.md). Thus the space to be tested is spanned by
$$
                 R(\theta)=\Re G(\theta),\quad
                 I(\theta)=\Im G(\theta),\quad
                 C(\theta)=R(\pi-\theta).
$$
All are even and periodic. Our task is to bound the number of zeros on $[0,\pi]$ by 171, including endpoints and multiplicities. Doubling the result is an upper bound for a full turn.

For precision the simultaneous root defining $a,b$ lies in the box about the exact long decimal centers in the certificate with half widths $10^{-47},10^{-48}$, respectively. The code checks the two strict face inequalities (5) of [the annulus certificate proof](arbitrary-material-at-a-four-dimensional-annulus.md) with 170 replaced by 1, and excludes every other determinant through order 189. As there, the order-one determinant decreases strictly across its two $a$ faces, so its unique zero in $a$ depends continuously on $b$. The order-179 determinant has opposite signs along that graph at the two ends in $b$. This proves existence. Orders at least 190 are excluded by their angular energy. For $M=179$ we therefore have $l=2$.

For the Bessel enclosures the first-order system for $(J_j,Y_j,J_j',Y_j')$ has row norm bounded by $1+1/164+(520/164)^2<12$ at radii above 164 and orders through 520. Each vector varies by at most 24 times the box half width times its central norm in the maximum norm by direct integration of this bound. The script uses the larger sum of absolute values in place of the central maximum.

## 3. Certifying all combinations by Rolle's theorem

Here are the details for reproducing the calculation. No zero search in coefficient space is used. The test obtains bounds for complete closed intervals of parameters.

Use $N=16384$ and $\Delta=\pi/N$. The cells have centers $2\pi j/N$ for $0\le j\le N/2$ and coordinates $\theta=2\pi j/N+\Delta t$ for $-1\le t\le1$, clipped to the half-circle at the ends. We can use bounds on the full cells even at the ends. For each of $R,I$ the code encloses derivatives with respect to $t$ through order ten on each cell. Bounds for $C$ use the reflected cell and the factor $(-1)^r$ in derivative order $r$.

Keep frequencies through $P=520$. Write $g_j=i^{j-1}/(J_j(b)+iY_j(b))$ for $j\ge0$. The certificate checks $Y_P(b)<Y_{P-1}(b)<0$ and $2P/b>3$, so $|Y_{P+j}(b)|\ge2^j|Y_P(b)|$ by recurrence. For $0\le r\le10$, $(1+1/P)^r\le5/4$. The tail in derivative $r$ is at most
$$
        \frac{2(P\Delta)^r}{|Y_P(b)|}
                  \sum_{j\ge1}(5/8)^j
             \le\frac{4(P\Delta)^r}{|Y_P(b)|}.
$$
Use a degree $p=20$ Taylor polynomial of the finite sum at each center. The coefficients are discrete Fourier transforms of $g_{|j|}(-ij\Delta)^s/s!$ at degrees $0\le s\le p$, with negative indices taken modulo $N$. The derivative remainder is at most
$$
     2\left(\sum_{j=0}^{P}|g_j|\right)
                      \frac{(P\Delta)^{p+1}}{(p+1-r)!}.
$$
This follows by applying the real-segment Taylor estimate to the differentiated exponentials, whose absolute values before differentiation are one. Use the constant term of the differentiated polynomial and the sum of the absolute values of its other coefficients, add both errors, and round outwards to multiples of $1/S$ where $S=2^{108}$.

Up to multiplication by a nonzero scalar every function in question has the form
$$
           f=(1-x)(A+t_0 B)+x\,\sigma C,\qquad
          0\le x\le1,\quad -1\le t_0\le1,\quad \sigma=\pm1,         \tag{4}
$$
where $(A,B)$ is either $(R,I)$ or $(I,R)$. Choose as $A$ the larger of the first two coefficients in modulus. The case of both zero is $x=1$.

For a fixed subinterval of $t_0$ the algorithm sweeps **all** $x$ at once. In a given cell and order let $[a,b']$ enclose the derivative of $A+t_0B$ and $[u,v]$ that of $\sigma C$. For a zero of that derivative of $f$ one needs
$$
              (1-x)a+xu\le0,\qquad (1-x)b'+xv\ge0 .                \tag{5}
$$
Each comparison gives an interval or the empty set. In the function `hit` solve these two linear inequalities with integer arithmetic, rounding lower endpoints down and upper endpoints up on the scale $S$. In particular for an actual zero the integer $\lfloor Sx\rfloor$ is retained. A common positive denominator for the bounds is immaterial.

For each integer $i$ from 0 to $S$, call a cell retained at level $r$ if $i$ has survived in this cell at **all orders from zero through $r$**. The sets are nested. Let $b_r(i)$ count the maximal runs of consecutive retained cells at level $r$. If no cell survives through level ten then, counting multiplicities on the closed half-circle,
$$
              \#\{f=0\}\le\sum_{r=0}^{9} b_r(\lfloor Sx\rfloor).    \tag{6}
$$
Indeed every zero is in a run at level zero. On a run with $k$ zeros of $f$ there are at least $k-1$ zeros of $f'$ there by Rolle's theorem with multiplicities. Each such derivative zero belongs to a cell in that run and survives to the next level. Endpoint zeros are included. Iterate on the retained runs. Distinct runs are separated by a nonretained cell, so these lower counts for derivatives are disjoint. This proves (6).

At each level the number of runs equals the number of retained cells minus the number of retained adjacent pairs. Each single cell contributes $+1$ over an integer interval, and each adjacent pair contributes $-1$ over the intersection of its two intervals. Enter the increment at the left endpoint and its negative one past the right endpoint. Summing in increasing order of these integer events gives the maximum in (6) with no loop through $2^{108}$ integers. If any cell survives level ten, or the bound is at least 179, bisect the interval of $t_0$ and repeat. All final intervals pass. The following are upper bounds, not estimates of an attained maximum.

| $A$ | $\sigma$ | final intervals | largest half-circle bound |
|---|---:|---:|---:|
| $R$ | $-1$ | 4 | 161 |
| $R$ | $+1$ | 2 | 160 |
| $I$ | $-1$ | 4 | 171 |
| $I$ | $+1$ | 6 | 171 |

The calculation uses Python with python-flint. A second run with $N=32768$, $p=22$, $S=2^{138}$ and working precisions 850 and 220 bits in place of 720 and 180 gave 161, 160, 169, 169. The first bound $342<358$ already proves (2), so the proposition proves Theorem 1.

**What worked.** After two inner constraints there is still a nonzero real measurement available in a prescribed three-dimensional space. Counting runs of cells at successive derivative orders controls even repeated zeros while allowing the coefficients to depend on the obstacles.

**What did not suffice.** Checking a finite set of amplitudes and phases cannot establish (2). A single real row need not lose its low order, and the transfer comparison alone only controls sign changes. The theorem gives an open neighborhood of opposite directions by compactness, with no numerical size for that neighborhood.
