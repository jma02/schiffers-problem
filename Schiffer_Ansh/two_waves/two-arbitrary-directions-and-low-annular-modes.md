# Two arbitrary directions when the gap has up to three low modes

Consider sound-soft scattering in the plane with closed material and $C^2$ boundaries, each configuration having connected exterior. Scale lengths by $k$ so the equation is $(\Delta+1)u=0$. For $0<a<b$ call an integer $m\ge0$ an order of the annulus if
$$
           R''+r^{-1}R'+(1-m^2/r^2)R=0,\qquad R(a)=R(b)=0         \tag{1}
$$
has a nonzero solution. Count each positive integer order twice, for sine and cosine, and order zero once.

**Theorem 1.** Fix **any two distinct incident directions**, including opposites. For all sufficiently large $b$, suppose the annulus has at most three modes of orders below $0.90b$, counted as above. There is an $\epsilon>0$ such that the two prescribed waves distinguish the configurations
$$
 \begin{gathered}
      K\cup A,\qquad W\cup A,\\
 B_{a-\epsilon}\subset K\subset B_{a+\epsilon},\qquad
 B_{b-\epsilon}\subset W\subset B_{b+\epsilon},\\
 A\subset\{b-\epsilon\le |x|\le b+\epsilon\},\qquad
                          A\cap W=\varnothing .                 \tag{2}
 \end{gathered}
$$
Here $B_r$ is a closed disk, the individual solids and both configurations are admissible, and the common material may be empty. There are no uniform bounds on its number of pieces, their shapes, or minimum gaps. The conclusion concerns the two full complex far fields. The threshold for $b$ may depend on the directions. The neighborhood can depend on both radii as well.

**One wave.** With only one prescribed direction, the same conclusion holds if there is at most **one** mode below $\gamma b$ for any fixed $\gamma>1/2+1/\pi$. This allows order zero. For two directions making an angle at least $\pi/2$, the same $\gamma$ works with up to three low modes.

**Example requiring the stronger test.** There are infinitely many annuli with exactly two orders $2j,3j$ and $b\sim j\sqrt{32/3}$, so their ratios to $b$ tend to $0.61237\ldots$ and $0.91855\ldots$. Theorem 1 applies for every fixed pair of directions when $j$ is sufficiently large. The eigenspace has dimension four. Even for opposite waves the lower order is below the $2/\pi$ threshold of the [previous test](two-waves-at-right-or-obtuse-angles.md).

The new step is to count zeros on the part of the disk in shadow uniformly over **all** real combinations of the two fields. We use a finite Fourier sum whose coefficients include a zero of a Hankel function considered as a function of its order. This gives a lower bound on every fixed arc even when the actual signal there is very small. The uniformity lets us cancel the low modes in the gap by choosing a real linear combination after fixing the pair of obstacles. The incident directions themselves are never changed.

## 1. The disk and a local lower bound

Let $G_b(\theta)$ denote the outward radial derivative at $r=b$ of the total field of the disk under illumination $e^{-ir\cos\theta}$. Put
$$
        g(\theta)=\Re\sum_j c_j G_b(\theta-\alpha_j),
                   \qquad \max_j|c_j|=1,                          \tag{3}
$$
with either one or two fixed distinct angles modulo $2\pi$. The incident directions are $-(\cos\alpha_j,\sin\alpha_j)$. Coefficients may depend on $b$. Throughout the proof denote $T=b^{1/3}$. We claim that for every fixed nonempty open arc $I$ there is $C_I$ such that for all sufficiently large $b$,
$$
                         \sup_I |g|\ge e^{-C_I T}.                \tag{4}
$$
The constants can depend on the angles. We will also use the upper bound, for any fixed $R>0$,
$$
             |g(x+iy)|\le C_R(1+b)^2\exp(b\sinh |y|),
                       \qquad |y|\le R,                          \tag{5}
$$
from [Section 2 of the disk calculation](two-waves-at-right-or-obtuse-angles.md#2-two-estimates-for-an-illuminated-disk). The real function is continued holomorphically in the angular variable.

Write $H_z=H_z^{(1)}(b)$ and $\widetilde H_z=\overline{H_{\bar z}}$. From (5) of the disk calculation, the [Bessel generating function](https://dlmf.nist.gov/10.12.E1) and the [Wronskian](https://dlmf.nist.gov/10.5.E2), the Fourier coefficient of $G_b$ at either $n$ or $-n$ for $n>0$ is $-2i(-i)^n/(\pi b H_n)$. Consequently at positive $n$ the coefficient of (3), in the expansion with $e^{in\theta}$, is
$$
  g_n=\frac{1}{\pi b}\sum_j e^{-in\alpha_j}
          \left(-i c_j\frac{e^{-in\pi/2}}{H_n}
                   +i\bar c_j\frac{e^{in\pi/2}}{\widetilde H_n}\right).
                                                                    \tag{6}
$$

**Orders near $b$.** We need two distinct zeros $\nu_1,\nu_2$ of $H_z$ with
$$
 \nu_\ell=b+T(w_\ell+o(1)),\quad
       0<\Im w_1<\Im w_2,\quad
           |\widetilde H_{\nu_\ell}|\ge c/T.                      \tag{7}
$$
On $|z-b|\le DT$ for any fixed $D$ both functions have modulus at most $C_D/T$.

Here is a proof. By the [Hankel integral](https://dlmf.nist.gov/10.9.E18),
$$
       H_z=\frac{1}{\pi i}\int_{-\infty}^{\infty+i\pi}
                                    e^{b\sinh t-zt}\,dt.
$$
Take the negative real axis to zero, then $t=u+i\sqrt3\,u$ until imaginary part $\pi$, then the horizontal half-line. On the two straight pieces at zero $\Re(\sinh t-t)\le-c|t|^3$. On the positive slant up to $\sqrt3 u=\pi/2$ this follows from $\sinh u/u\le\cosh u\le e^{u^2/2}$ and $\cos(\sqrt3 u)\le e^{-3u^2/2}$. On the rest the real part is at most $-u$ and the slant is bounded. On the last half-line the contribution is exponentially small uniformly for bounded $(z-b)/T$. With $t=v/T$ dominated convergence, locally uniform in $w$, gives
$$
 T H_{b+Tw}\longrightarrow
   \frac{1}{\pi i}\int_{\infty e^{i\pi}}^{\infty e^{i\pi/3}}
                e^{v^3/6-wv}\,dv=-2a_*\,\mathrm{Ai}(a_*w),
                 \qquad a_*=2^{1/3}e^{2\pi i/3}.
$$
Use $v=a_*s$ in the [Airy integral](https://dlmf.nist.gov/9.5.E4), with reversed ends. The first two [negative Airy zeros](https://dlmf.nist.gov/9.9.i), in increasing absolute value, divided by $a_*$ give $w_1,w_2$. They are simple by the differential equation. The conjugate limit is nonzero there since the Airy zeros are negative real. Rouché's theorem and compact convergence give (7) and the bounds.

## 2. A finite sum detecting a signal in the shadow

Choose $x\in I$ avoiding all $\alpha_j\pm\pi/2$, and a small positive $r$ with the angular interval of radius $r$ about $x$ inside $I$. Decrease $r$ so that all the angles
$$
 t_j=x-\alpha_j-\pi/2,\qquad t'_j=x-\alpha_j+\pi/2
$$
taken modulo $2\pi$ are in $[r,2\pi-r]$. Choose $0<\eta<\min(1/4,r/4)$. Fix a sufficiently large constant $D$, independent of $b$. Use a rectangle with vertical sides at half integers within one unit of $b\pm DT$ and horizontal sides at heights $\pm\eta DT$. For a function $A$ holomorphic on this rectangle, except possibly for one simple pole $\nu$ as in (7), apply residues to
$$
     A(z) W(z) P_t(z),\quad
     W(z)=e^{-(z-b)^2/(DT)},\qquad
     P_t(z)=\frac{2\pi i e^{itz}}{e^{2\pi iz}-1}.
$$
The poles of $P_t$ at the positive integers inside the rectangle have residues $e^{int}$. Denote this interval of integers by $J$. If $|A|\le C_D(1+b)^M$ on the contour, then uniformly for $r\le t\le2\pi-r$ and each of the fixed choices of $A$ below,
$$
       \sum_{n\in J} A(n)W(n)e^{int}
        =-\operatorname*{Res}_{z=\nu}(A(z)W(z)P_t(z))
                                     +O_D(e^{-\kappa DT}),        \tag{8}
$$
with residue zero for holomorphic $A$. Here $\kappa>0$ depends just on $r,\eta$. Indeed $|P_t|\le C e^{-r|\Im z|}$ on the contour by the choice of the sides. On the horizontal sides $|W|\le e^{\eta^2 DT}$ and on the vertical sides $|W|\le e^{-(1-\eta^2)DT+O(1)}$. The polynomial losses are absorbed for each fixed $D$ by taking $b$ sufficiently large. Take $D$ large enough that both $\nu_\ell$ are well inside.

For either choice $\nu=\nu_\ell$ use
$$
          K_\nu(t)=\sum_{n\in J}
                W(n)\frac{H_n\widetilde H_n}{n-\nu}e^{int}.
$$
By (7), $K_\nu$ is polynomially bounded on the real axis. By (8) it is $O_D(e^{-\kappa DT})$ at angular distances at least $r$ from zero, since $H_z\widetilde H_z/(z-\nu)$ is holomorphic. Convolve with $g$ using normalized angular measure. By (6) the two quotients for (8) are now $\widetilde H_z/(z-\nu)$ and $H_z/(z-\nu)$. The second one is still holomorphic. We obtain
$$
       (K_\nu*g)(x)
        =\frac{i W(\nu)\widetilde H_\nu}{\pi b}
                           \sum_j c_j P_{t_j}(\nu)
                          +O_D(e^{-\kappa DT}).                   \tag{9}
$$

The use of **two** orders in (7) prevents cancellation even for changing coefficients. Indeed for one angle the sum of exponentials in (9) has magnitude at least $\exp(-C T)$. For two, order $t_1<t_2$ by relabeling. The two products in the determinant of $(e^{it_j\nu_\ell})_{\ell,j=1,2}$ have moduli whose smaller to larger ratio is
$$
                 e^{-(t_2-t_1)(\Im\nu_2-\Im\nu_1)}=o(1).
$$
The larger product has modulus at least $e^{-CT}$. The inverse matrix bound gives a sum of modulus at least $e^{-C'T}$ for at least one row, since the largest coefficient has modulus one. The denominators of $P_{t_j}(\nu)$ are independent of $j$ and tend to $-1$. Also $|W(\nu)|\ge e^{-C T/D}$ and (7) bounds the remaining factor. The exponent constant in this lower bound can be chosen independently of large $D$. Fix $D$ so that the error in (9) and the convolution from outside $I$, bounded using (5), are exponentially smaller. The polynomial bound on $K_\nu$ inside $I$ gives (4).

## 3. A zero bound uniform over real combinations

Let $Z(g)$ be the number of real zeros in a full period with multiplicities. We prove
$$
 \begin{aligned}
 \limsup_{b\to\infty}\sup_{\max|c_j|=1}\frac{Z(g)}{2b}
     &\le \tfrac12+1/\pi &&\text{for one direction},\\
     &<0.895 &&\text{for two fixed distinct directions}.
 \end{aligned}                                                     \tag{10}
$$
For two directions separated by at least a right angle we obtain the first bound as well.

**Every arc.** For a closed arc $E$ of length $|E|$ we first show
$$
             \limsup_{b\to\infty} Z(g;E)/b\le |E|/\pi .           \tag{11}
$$
This works with changing coefficients. Fix a small radius $R>0$. At each real center $y$ with $\log|g(y)|\ge-O(b^{1/3})$, Jensen's formula and (5) bound the sum of $\log^+(R/|x-y|)$ over real zeros $x$ by
$$
    \frac{b}{2\pi}\int_0^{2\pi}\sinh(R|\sin t|)\,dt+o(b)
                          = b(2R/\pi+O(R^3))+o(b).
$$
Use a lift of $E$ to a real interval and enlarge it on each end by $R$. Divide this enlarged interval into equal cells of small fixed length. By (4), in each cell choose such a center for each $b$. Multiply the inequalities by the cell lengths and sum. For a lower bound on the weight of each zero in $E$, first truncate the logarithmic weight at any height $H$. Its Riemann sums converge uniformly in the zero position as the mesh tends to zero by uniform continuity. After letting $H\to\infty$ the integrated weight is $\int_{-R}^R\log(R/|t|)\,dt=2R$. Thus taking the upper limit first in $b$, then refining and removing the truncation, gives
$$
       \limsup Z(g;E)/b\le
          (|E|+2R)(2R/\pi+O(R^3))/(2R).
$$
Now let $R\downarrow0$. In particular finite sets and shrinking neighborhoods of them cause no extra mass.

**Illuminated arcs.** Pass to a subsequence on which the coefficients converge, keeping just the angles whose limiting coefficients are nonzero when determining the illuminated union. An angle $\alpha$ illuminates $|\theta-\alpha|<\pi/2$ modulo $2\pi$. On that union put
$$
     p(\theta)=\max\{|\sin(\theta-\alpha_j)|:
                 \alpha_j\text{ retained and illuminating }\theta\}.
$$
There the zero bound improves from density $1/\pi$ in (11) to $p(\theta)/\pi$. To see this, work first on a compact interval avoiding the centers, tangencies of both waves and equal absolute slopes on the overlap. Only finitely many exceptional points are needed, including for opposite directions since the open illuminated arcs are then disjoint.

By (7) in [the disk calculation](two-waves-at-right-or-obtuse-angles.md#2-two-estimates-for-an-illuminated-disk), every sequence of magnified functions
$$
                         x\mapsto g(\theta+x/b)
$$
has a subsequence converging on bounded real intervals with all derivatives to a sum of one or two real cosines of distinct strictly positive frequencies at most $p(\theta)$, each with nonzero amplitude. This holds also with moving $\theta$ converging to a point of the compact interval, using the limiting point on the right. The phases are extracted modulo $2\pi$.

For clarity, any such trigonometric sum with frequencies at most $p$ has at most $pL/\pi+6$ real zeros on $[0,L]$ counted with multiplicities. Enclose this segment in a rectangle with vertical sides just outside its ends, avoiding zeros on those sides. As the heights tend to infinity the top and bottom sides are each dominated by the extreme exponential in the corresponding direction. Together they give at most $2p$ times the width, up to $o(1)$, in total change of argument. On either vertical side a generic real projection of the sum is a nonzero sum of at most four real exponentials of the height. It has at most three zeros, by dividing by one exponential, differentiating and applying Rolle's theorem inductively. Thus the absolute net change on each such side is at most $4\pi$. The argument principle and shrinking the excess width give the claimed bound.

For fixed $L$ the count on $[\theta,\theta+L/b]$ is therefore uniformly bounded on the compact interval for large $b$, by subsequence compactness and Rolle's theorem near each zero of the limit. At each fixed $\theta$ its upper limit is at most $p(\theta)L/\pi+6$. Integrating the counts in $\theta$ and dividing by $L$ counts each zero with weight $1/b$ up to an $O_L(1/b)$ endpoint error, as in [the disk calculation, Section 3](two-waves-at-right-or-obtuse-angles.md#3-zeros-on-the-illuminated-part). Let $b\to\infty$ and then $L\to\infty$. This gives the asserted density bound on compact intervals. Use (11) on arbitrarily small neighborhoods of the excluded points.

With one retained wave the illuminated integral of $p$ is 2, and the shadow length is $\pi$. This gives $(2+\pi)/(2\pi)$ in (10). With two retained waves let their angle be $\delta\in(0,\pi]$. The sum of the two individual illuminated integrals is 4. To get the integral of their maximum subtract the integral of the minimum on the overlap, namely $2\int_{\delta-\pi/2}^{\delta/2}|\sin t|\,dt$. Adding the shadow length $\pi-\delta$ gives the upper bound on $2\pi$ times the limiting fraction,
$$
   \begin{cases}
    2\sin\delta+2\cos(\delta/2)+\pi-\delta,&0<\delta\le\pi/2,\\
    4-2\sin\delta+2\cos(\delta/2)+\pi-\delta,&\pi/2\le\delta\le\pi .
   \end{cases}                                                     \tag{12}
$$
The maximum on the first interval occurs at $\sin(\delta/2)=(\sqrt{17}-1)/8$ by differentiation. Dividing by $2\pi$ it is below $0.895$, as checked also in the accompanying script. The second line is nonincreasing and at the left end gives less than $1/2+1/\pi$ after division by $2\pi$. This proves (10) for arbitrary sequences of coefficients.

## 4. Removing the low orders before taking limits

Fix $a,b$ and the directions, with $b$ large enough that the uniform zero bound is strictly below the fraction in the respective theorem. Suppose (2) has matches for a sequence $\epsilon\downarrow0$. Let $U_{j,\epsilon}$ be the total fields in the fluid of $K\cup A$. The low modes of (1) give at most three real functions in the two-wave case, at most one in the one-wave case. Take a concentric open annulus $S$ with closure strictly inside $a<r<b$. For each sufficiently small $\epsilon$ choose $c_j$ so that
$$
        v_\epsilon=\Re\sum_j c_j U_{j,\epsilon}
$$
is orthogonal on $S$ to each low mode, with $\max_j|c_j|=1$. These are real homogeneous constraints on four or two real coefficients. They involve only the prescribed fields. Pass to a subsequence of convergent coefficients.

Outside the disk $B_b$ the real fields converge on compact subsets to the corresponding real combination of the limiting disk total fields. This is the exterior convergence in [Section 1 of the wall proof](when-the-layer-collapses-onto-the-wall.md), using the matching far fields. This limiting combination is nonzero even for opposite waves, since its normal derivative is nonzero by (4). Thus the [sequential doubling estimate](planar-doubling-along-fluid-paths.md) applies to the changing real combinations. After dividing by their positive supremum norms on a fixed interior disk in the gap, they converge along a further subsequence to a nonzero real solution $V$ of $(\Delta+1)V=0$ throughout the limiting annulus, with zero trace on both rims. The compactness, barriers and sign comparison are exactly those of [Section 1 of the previous test](two-waves-at-right-or-obtuse-angles.md#1-reduction-to-the-normal-derivative-for-a-disk). For the sign comparison the proof in [Theorem 2 of the sign argument](arbitrary-material-at-a-four-dimensional-annulus.md#1-a-sign-comparison-across-a-moving-zero-wall) only requires the convergence of these real solutions and their normalizations. It does not use unchanged coefficients.

Orthogonality on $S$ passes to the normalized limit. Distinct angular orders are orthogonal there, and a given order has only one radial solution up to scale since the inner zero is fixed. Hence every low mode is absent in $V$. Its outer radial derivative is a nonzero trigonometric polynomial with all orders at least the required fraction times $b$. It has at least twice that many sign changes by the trigonometric product argument in the previous test. The sign comparison bounds this number by $Z(g)$ for the limiting coefficients at the fixed $b$, contradicting the uniform bound. This proves the two conclusions.

Finally for the example take $m=2,n=3$ in [the radial construction, Section 5](two-waves-at-right-or-obtuse-angles.md#5-infinitely-many-actual-four-dimensional-examples-for-the-hypothesis). The implicit function argument only uses $n>m>0$. The limiting center radius divided by $j$ is $\sqrt{32/3}$, the limiting width is $\pi\sqrt{32/5}<3\pi$, so no third radial index can occur for large $j$ by the interval bound. Thus here every sufficiently large $j$ works. Exactly the two real modes of order $2j$ need to be removed.

**What worked.** In (9) the conjugate term drops out of the residue for every real projection. The second order in (7) prevents cancellation between directions. This allows the choice of coefficients in Section 4 even when the normalizations for different fields have unrelated sizes.

**What did not suffice.** One order gives no uniform lower bound for the sum of two unknown coefficients. Nor does a fixed finite truncation automatically give good numerical accuracy. In the [tests](check_shadow_integral.py), at $b=120$ the first weighted sum with $D=4$, phase distance $0.56$ and cutoff $58$ orders on each side differed from its residue by about $56\%$. With $D=8$, distance $1.35$ and cutoff $80$ the relative difference was below $10^{-8}$. These are illustrative computations with several parameters changed together. The proof chooses a sufficiently large fixed $D$ before letting $b$ grow. No explicit starting radius or neighborhood size is certified. The theorem does not decide the case of arbitrary walls or of four or more low modes.
