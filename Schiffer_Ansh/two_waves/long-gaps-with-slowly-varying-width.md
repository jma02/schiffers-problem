# Two prescribed waves across a long gap of slowly varying width

The length of the gap will have no upper bound. In the plane, examples include a thin annulus about a circle of arbitrarily large radius. The annulus may bend along a different closed curve, the width need not approach the same constant everywhere, and the walls may oscillate rapidly inside a small error band.

Scale lengths by $k$ so that the equation is $(\Delta+1)u=0$. Use bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors, allowing disconnected material. The two incident directions are distinct and fixed in advance. They may be opposite.

**Planar consequence.** Fix $0<w_-<w_+<2\pi$. Let $\gamma$ be a simple closed plane curve parametrized by arc length $s$, with unit normal $\nu(s)$ and length $L\ge4$. Use coordinates
$$
                   (s,y)\longmapsto\gamma(s)+y\nu(s)
$$
that are one-to-one on a strip $|y|<M$ around the curve. Prescribe continuous heights $a(s),b(s)$ with
$$
        -M+1\le a(s)<b(s)\le M-1,\qquad
                       w_-\le b(s)-a(s)\le w_+ .
$$
There exists $\epsilon>0$ depending only on $w_-,w_+,M$ such that the following suffices to **exclude a two-wave match**.

* The curvature has absolute value at most $\epsilon$, and both heights change by at most $\epsilon$ between any two parameters at arc distance at most one.
* In the strip coordinates one connected region $C$ of disagreement lies between the two sets
$$
  \{(s,y):a(s)+\epsilon<y<b(s)-\epsilon\}
       \ \subseteq\ C\ \subseteq\
  \{(s,y):a(s)-\epsilon<y<b(s)+\epsilon\}.                           \tag{1}
$$
Here $C$ is the entire region in these coordinates. By a region of disagreement we mean a nonempty connected component of either exterior after removing the closure of the unbounded common exterior. In particular for two nested walls enclosing a connected gap we can take the gap, even with an arbitrary common obstacle outside separated from the walls. There is no bound on the size, number of components or positions of that common obstacle.

For a strip with **two ends** the conclusion holds up to $w_+<4\pi$. Use an interval of parameters $(0,L)$ instead of a circle, and require the inner containment in (1) only for $\epsilon<s<L-\epsilon$. The outer containment still requires $0<s<L$. These conditions permit rounded or perturbed end caps within that tolerance.

In original lengths the two width thresholds are $2\pi/k$ and $4\pi/k$. The result concerns gaps and makes no assumption on the widths of the obstacles themselves. In contrast with the [section volume test](thin-regions-from-parallel-sections.md), the exclusion persists at arbitrarily large gap area.

For instance choose periodic continuously differentiable functions $a_0,b_0$ of period $2\pi$ with $0<\min(b_0-a_0)\le\max(b_0-a_0)<2\pi$. For all sufficiently large $R$, walls given in polar coordinates by
$$
                r=R+a_0(\theta)+o(1),\qquad
                r=R+b_0(\theta)+o(1)
$$
with uniform errors cannot give a match, provided they are admissible. The same holds for arbitrary walls satisfying the containments. Indeed use the circle of radius $R$, for which $s=R\theta$ and $|\gamma''|=1/R$. The derivatives of the error terms need not be small.

## 1. A bound on the multiplicity in every dimension

Here is the spectral result. Fix a bounded connected domain $B\subset\mathbb R^{n-1}$ with smooth boundary and Dirichlet eigenvalues $\lambda_1\le\lambda_2\le\cdots$, counted with multiplicity. Fix an integer $r\ge1$ and constants $0<h_-<h_+$ with
$$
                   \lambda_r<\lambda_{r+1},\qquad
                        h_+^2<\lambda_{r+1}.                        \tag{2}
$$
For example, $r=1$ works for any such section $B$ when the second transverse eigenvalue at the largest scale is greater than one.

Let $I$ be a circle of length $L$ or an interval $(0,L)$, $L\ge4$. Let $U$ be a fixed open ball in $\mathbb R^{n-1}$. In the cylinder $I\times U$ consider the sections
$$
                 B_s=c(s)+h(s)B,\qquad h_-\le h(s)\le h_+ ,
$$
with distance at least one from $\partial U$ and contained in $U$. The continuous functions $c,h$ satisfy
$$
        |c(s)-c(t)|+|h(s)-h(t)|\le\epsilon
                                  \quad\text{if }\operatorname{dist}_I(s,t)\le1 .
                                                                       \tag{3}
$$
Allow a $C^1$ diffeomorphism $\Phi$ onto an open image in $\mathbb R^n$, with
$$
                 \|(D\Phi)^T D\Phi-I_n\|\le\epsilon .                \tag{4}
$$
This is a pointwise condition. There is no requirement that distant parts of the cylinder remain far apart. Write $B_s^+$ for the $\epsilon$-neighborhood of $B_s$ and $B_s^-=\{y\in B_s:\operatorname{dist}(y,\mathbb R^{n-1}\setminus B_s)>\epsilon\}$. Let $\Omega$ be any open set with
$$
 \{(s,y): \operatorname{dist}(s,\partial I)>\epsilon,\ y\in B_s^-\}
            \ \subseteq\ \Omega\ \subseteq\ \{(s,y):s\in I,\ y\in B_s^+\}.     \tag{5}
$$
For a circle take the distance to its boundary to be infinite.

**Theorem.** For all sufficiently small $\epsilon>0$ depending only on the fixed section, its scale bounds, $U$ and $r$, the real Dirichlet eigenspace at one on $\Phi(\Omega)$ has dimension at most
$$
          2r\quad\text{for a circle},\qquad
           r\quad\text{for an interval}.                            \tag{6}
$$
The Dirichlet condition uses $H^1_0$. No graph or regularity condition on $\partial\Omega$ is required.

For a two-wave match, each $C$ as above has at least four independent real Dirichlet eigenfunctions at one, by [the four-field argument](five-eigenvalues-and-the-three-dimensional-volume.md). Hence (6) excludes a match whenever $2r<4$ in the periodic case or $r<4$ in the interval case. For the planar assertions use $B=(-1/2,1/2)$ with $\lambda_j=j^2\pi^2$, $h=b-a$ and $c=(a+b)/2$. Use $r=1$ or $3$, respectively. The metric has diagonal entries $(1-\kappa(s)y)^2,1$ for signed curvature $\kappa$. Decrease the tolerance in the planar hypotheses by fixed factors to obtain (3)–(5).

## 2. Local limits of eigenfunctions

Suppose (6) fails for a sequence with $\epsilon_j\downarrow0$. Pull back eigenfunctions and extend them by zero in the cylinder outside $\Omega_j$. In the interval case extend also by zero beyond both ends. For a circle use the periodic lifts to $\mathbb R$ when working locally. The lifted functions have locally finite $H^1$ norm, by compactly supported approximation before extension. In the weak equation on $\Omega_j$ the gradient coefficient and the mass coefficient are
$$
              A_j=\sqrt{\det g_j}\,g_j^{-1},\qquad
              J_j=\sqrt{\det g_j},\qquad g_j=(D\Phi_j)^TD\Phi_j.
$$
They converge uniformly to the identity and one. This formula follows by change of variables in the weak equation. The form domains correspond under pullback by (4) and approximation, without a global bound on inverse distances.

We record the compactness used below. In coordinates centered at any sequence of parameters, using either orientation, (3) implies convergence of the sections to one constant section $B_*=c_*+h_* B$ on bounded parameter windows after a subsequence. This follows by compactness of the center and scale and by chaining (3) a bounded number of times on each window. For an endpoint sample at an interior point at distance tending to zero. Interval endpoints converge in the extended line after a subsequence.

If the zero-extended functions are bounded in $L^2$ on bounded windows, they are bounded in $H^1$ on smaller ones. Indeed test the equation with $\chi^2 u$ using a longitudinal cutoff $\chi$. Ellipticity and Cauchy–Schwarz give
$$
          \int \chi^2|\nabla u|^2
                         \le C\int(\chi^2+|\chi'|^2)|u|^2 .
$$
The test preserves zero boundary data. On the periodic lift use local tests, or sum their translates onto the original cylinder. Rellich compactness gives a subsequence converging strongly in local $L^2$ and weakly in local $H^1$. The limit vanishes off the closure of the limiting product by the outer containment in (5). It solves the ordinary Helmholtz equation inside by testing on compact subsets and using the inner containment. It has zero traces on all finite boundaries of that product by the zero extension and the Lipschitz boundary of the limiting product. No regularity of the approximating walls is used.

On any such product, expansion in a real orthonormal Dirichlet eigenbasis on $B_*$ gives longitudinal coefficients $v_l(z)$ satisfying
$$
                     v_l''=(\lambda_l/h_*^2-1)v_l .                 \tag{7}
$$
Use tests that are products of a longitudinal test and a transverse eigenfunction, by density in the transverse Dirichlet space. The coefficients are zero at any finite interval endpoint. In particular if $\lambda_l=h_*^2$, the solutions in (7) are affine.

## 3. Choosing a nonvanishing limit when the length can diverge

Set
$$
    \alpha_l(h)=\sqrt{\max(0,\lambda_l/h^2-1)},\qquad
    \beta(h)=\tfrac12\big(\alpha_r(h)+\alpha_{r+1}(h)\big).
$$
By (2), $\alpha_r(h)<\beta(h)<\alpha_{r+1}(h)$ on the whole compact scale interval, with positive uniform margins. This allows low modes themselves to decay exponentially when a section is narrow.

Choose the origin at a marked point of each circle or at the left end of each interval. Extract so that the section parameters at the origin converge, using $s=\epsilon_j$ in the interval case. Let $\phi_l$ be the first $r$ real orthonormal eigenfunctions of this **limiting** section, extended by zero to $U$. Impose, for each $l\le r$, the two real linear conditions
$$
   \int_{-1}^1\langle u_j(s),\phi_l\rangle\,ds=0,\qquad
   \int_{-1}^1 s\langle u_j(s),\phi_l\rangle\,ds=0                  \tag{8}
$$
on a circle. Here $\langle\cdot,\cdot\rangle$ is the transverse $L^2$ pairing. On an interval impose just
$$
                \int_0^1\langle u_j(s),\phi_l\rangle\,ds=0.         \tag{9}
$$
Our contrary dimension assumption leaves a nonzero real eigenfunction $u_j$ in either case.

Measure distance $d_j(s)$ from the origin by integrating $\beta(h_j)$ along the connecting arc, taking the smaller cost on a circle. Define
$$
        M_j(s)^2=\int_{s-1}^{s+1}\int_U |u_j(z,y)|^2\,dy\,dz .
$$
Use periodic lifting or zero extension as appropriate. Normalize the maximum of $e^{-d_j(s)}M_j(s)$ on the closed parameter range to be one, and choose a maximizer $s_j$. These functions are continuous, also at interval endpoints. There are two possibilities after a subsequence.

**Bounded distance.** If $d_j(s_j)$ stays bounded, work at the origin. The normalization bounds $M_j$ on every fixed window, so Section 2 gives a limit. It is nonzero since $M_j(s_j)\ge1$ and the maximizers stay at bounded ordinary distance by the positive lower bound on $\beta$. For a circle use the lift nearest the origin in the weighted distance. The limiting product is a full cylinder on the lifted line, or a half-cylinder or finite interval product with left end zero. On the unbounded parts the limit satisfies
$$
                       M(z)\le e^{\beta(h_*)|z|}                    \tag{10}
$$
since for each fixed $z$ a path of ordinary length $|z|$ gives this bound in the limit by (3). Here $M$ denotes the same window norm for the limit. On a finite interval we need no growth estimate.

Each coefficient with $l>r$ vanishes. Indeed on the line its two possible exponential rates have magnitude $\alpha_l(h_*)>\beta(h_*)$, so one end or the other violates (10) unless both coefficients vanish. On the half-line zero trace at the origin forces a growing exponential if there is a nonzero solution. On a finite interval both zero endpoint conditions force zero.

For $l\le r$ the strong local convergence preserves (8) or (9). On the line, the even solution of (7) normalized to one at zero is a cosine of frequency at most one, a constant, or a hyperbolic cosine. It is positive on $[-1,1]$. The odd solution normalized to derivative one is a scaled sine of frequency at most one, the function $z$, or a scaled hyperbolic sine. It is positive on $(0,1]$. Hence the two moments (8) annihilate both coefficients. On the interval or half-line the zero left endpoint leaves only the odd solution, killed by (9). Thus the nonzero limit is zero, a contradiction.

**Diverging distance.** Now $d_j(s_j)\to\infty$. Center the coordinate $z$ at $s_j$, orient it in the direction of arrival along a minimizing arc from the origin, and divide the functions by $M_j(s_j)$. The incoming arc has ordinary length tending to infinity since $\beta$ is bounded. On every fixed window within the cylinder,
$$
     \frac{M_j(s_j+z)}{M_j(s_j)}
          \le \exp\big(d_j(s_j+z)-d_j(s_j)\big)
          \le \exp\left(\int_0^z\beta(h_j(s_j+t))\,dt\right),       \tag{11}
$$
where addition uses the chosen orientation. For negative $z$ shorten the minimizing arc. For positive $z$ extend it, whether or not the extension minimizes. This is valid even at a tie between arcs on a circle.

Thus the recentered functions are locally bounded in $L^2$. At a finite right endpoint use the window centered at that endpoint and the zero extension beyond it. Section 2 gives a limit with $M(0)=1$ on a full line product or on a product with $-\infty<z<b$ for some finite $b\ge0$. The scale $h_*$ now refers to the limit at the maximizers. Equation (11) gives
$$
                       M(z)\le e^{\beta(h_*)z}                      \tag{12}
$$
for every interior center $z$.

For $l\le r$ no nonzero solution of (7) decays at $-\infty$ as fast as (12) requires. This includes the affine case and both oscillatory solutions. For $l>r$ the only possibility left by that end is a multiple of $e^{\alpha_l(h_*)z}$. It violates (12) at $+\infty$ or violates the zero trace at the finite right end. Once again all coefficients vanish, contradicting $M(0)=1$. This proves (6). $\square$

**What worked.** A normalization by the ordinary maximum can lose all the information from the conditions at the origin. In (11) a maximum moving away from those conditions gives a stronger decay bound on the incoming side. The rate is chosen locally between consecutive transverse rates, so a mode passing through its own zero rate causes no loss.

**Limits.** The argument is by compactness and gives no numerical value of the tolerance. It does not treat arbitrary width changes over one wavelength, or a closed planar gap reaching the second transverse threshold. The [checks](check_long_gaps.py) exercise the two types of probes, thresholds, the changing rate and the two choices of arc in the normalization. They do not establish the compactness assertion.
