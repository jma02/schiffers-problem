# Two complete plane-wave patterns and arrays moving to infinity

This experiment tests a possible way around the [fixed-source obstruction](plane-wave-terms-at-the-crossing.md). Keep both physical incident waves unchanged. Let an array at distance comparable to $R$ produce the desired circular waves and also cancel the incident plane waves near the central pair. Can increasingly accurate cancellation make the two complete patterns agree exactly as $R\to\infty$?

We give an exclusion under explicit assumptions on the radiation from the common components. The number of components can increase without bound. The key restriction is that the part used to cancel a plane wave has bounded strength and is confined, up to exponential tails, to angles of order $R^{-1/2}$ about the incoming direction. A second hypothesis controls the angular orders in the rest of the illumination. Both hypotheses matter.

## 1. The local inputs produced by the array

Use $k=1$, the radii $a,b$, the orders $1,n$ with $n=20$, the circular inputs $p_j^0$ and the fixed disk $\overline B_L$ from [Section 1 of the crossing calculation](plane-wave-terms-at-the-crossing.md). Let $d(\alpha)=(\cos\alpha,\sin\alpha)$ and $P_\alpha(x)=e^{i d(\alpha)\cdot x}$. Fix distinct angles $\alpha_1,\alpha_n$ modulo $2\pi$, allowing antipodes. The labels $1,n$ distinguish the **two** incident waves.

Let $D_K=A_R\cup K_R$ and $D_W=A_R\cup W_R$ be two smooth sound-soft obstacles with connected exteriors. Suppose the boundaries of $K_R,W_R$ are radial graphs converging in $C^2$ to the two circles. The auxiliary components $A_R$ lie outside $\overline B_L$, with positive gaps from the central pieces and from one another. All obstacles are bounded for each $R$. For the smaller obstacle let $p_{j,R}$ be $P_{\alpha_j}$ plus the outgoing waves from the auxiliary components alone, including all their interactions, restricted to $\overline B_L$. These outgoing waves are the single layer terms over the auxiliary boundaries in Green representation of the total field. Constants in the kernel can be included in the density.

If the two complete far fields agree for input $j$, the auxiliary boundary densities agree by Rellich uniqueness and the common exterior trace. The resulting local input $p_{j,R}$ then gives identical outgoing corrections for $K_R,W_R$. No approximation is involved in this reduction.

Set $\varepsilon=R^{-1/2}$ and $\kappa=\sqrt{2/\pi}\,e^{-i\pi/4}$. A source at $y=-(R/t)d(\alpha)$ gives the normalized field

$$
 G_R(t,\alpha,x)=
  \frac{\sqrt{R/t}\,e^{-iR/t}}{\kappa}
   H_0^{(1)}\big(|x+(R/t)d(\alpha)|\big).
$$

For the following result assume the local inputs have decompositions

$$
 p_{j,R}(x)=P_{\alpha_j}(x)+Q_{j,R}(x)+
    \int G_R(t,\alpha_j+\varepsilon s,x)\,dM_{j,R}(s,t).
\tag{1}
$$

Here $M_{j,R}$ are complex measures incorporating the factors $\kappa e^{i|y|}/\sqrt{|y|}$ from the source strengths. The real coordinate $s$ is angular displacement divided by $\varepsilon$, and $t=R/|y|$. We require the following.

* There are constants $0<c<C$ and $\eta>0$ such that the measures are supported on $\mathbb R\times[c,C]$ and $\sup_{j,R}\int e^{\eta|s|}\,d|M_{j,R}|<\infty$. Bounded total variation and $|s|\le C_0$ suffice.
* For some $\delta>0$, $Q_{j,R}=p_j^0+O(\varepsilon^\delta)$ uniformly on $\overline B_L$. For each fixed positive integer $k_0$, $Q_{j,R}$ is within $o(\varepsilon^{k_0})$ on this disk of a regular solution with angular orders $|\ell|\le B(k_0)$, where $B(k_0)$ is independent of $R$. The coefficients can depend arbitrarily on $R$. The orders may grow with $k_0$.
* $\int dM_{j,R}\to-1$ for each $j$. This just says the leading plane-wave component is canceled. Equivalently, under the first two assumptions $p_{j,R}\to p_j^0$.

**Theorem.** Under these assumptions there is no sequence $R\to\infty$ along which both full patterns agree. Consequently, for all sufficiently large $R$ in such a family, at least one of the prescribed physical waves distinguishes $D_K$ from $D_W$.

In (1) the measures are allowed to be different for the two waves. The proof works for any representation (1) satisfying the assumptions, so imposing additional relations from a single passive array cannot evade the conclusion within this class.

## 2. Why high angular orders still constrain a nonlinear change of walls

Write $p^0=(p_1^0,p_n^0)$ and let $p=(p_1,p_n)$ vary in the product of the two uniform-norm spaces of regular Helmholtz solutions on $\overline B_L$. We use a real analytic map $\mathcal F(p)$ into pairs of continuous functions on a fixed circle $r=r_0>b$. Its values are the differences of the outgoing corrections for the two candidate walls at the two inputs. The walls used to define the map are the functions of $p_1$ in [the continuation proof](continuation-through-the-inner-wall.md). Thus $\mathcal F(p^0)=0$, and for all nearby matching configurations we necessarily have $\mathcal F(p)=0$.

Two details of this map will be useful.

1. The map is real analytic also for inputs for which the second equality fails. The local moving-wall construction first supplies the two graphs from $p_1$ and a scalar, and a scalar spectral equation then selects that parameter. To see analyticity of the outgoing traces, pull the combined layer equation on each graph back to the circle. For two parameters $\theta,\phi$ the squared chord divided by $4\sin^2((\theta-\phi)/2)$ is analytic in the $C^2$ graph with values in continuous kernels and stays bounded away from zero. The corresponding normal dot chord divided by the same factor is continuous and analytic by the second-order integral remainder. The power series for the Hankel kernel and its logarithmic part therefore give analytic operator dependence, with at worst a fixed integrable logarithm. Inversion is analytic near the invertible circular operator. Evaluation of the incident field on the graphs is analytic by the interior estimates, and the observation circle is separated.
2. Choose the scalar spectral equation using the average of the two diagonal entries for the order-$n$ block in the cluster matrix, minus one. Its scalar derivative is the same nonzero derivative as for one entry at the reference. With radial interpolation of the two graphs for the pullback, the spectral projection and symmetric Gram normalization commute with rotations of the annulus, with the reference basis rotated in each block. The block trace is therefore unchanged by rotation. The first-field normalization fixes one real component of the coefficient of $H_1^{(1)}e^{i\theta}$, invariant under $p_1(r,\theta)\mapsto e^{-i\beta}p_1(r,\theta+\beta)$. Uniqueness of the local normalized equations gives the rotated graphs. Thus $\mathcal F$ commutes with the action

$$
 (T_\beta p)_j(r,\theta)=e^{-ij\beta}p_j(r,\theta+\beta)
$$

on both inputs and outputs. The base pair is fixed. In particular a Taylor polynomial of fixed degree at $p^0$, evaluated on inputs with finitely many fixed angular orders, has only a bounded set of output orders. Indeed replacing its arguments by $T_\beta$ of the arguments produces a trigonometric polynomial in $\beta$ of degree at most the Taylor degree times the largest $|\ell-j|$ in those arguments. Equivariance identifies this polynomial with the rotated output, also for a merely real multilinear derivative.

**Lemma.** Fix $K\ge0$. In each input take a combination $v_j=\sum_{q=0}^K c_{j,q}\partial_\alpha^q P_{\alpha_j}$, with the derivative evaluated at $\alpha_j$. If $D\mathcal F(p^0)v$ has only finitely many angular orders, all coefficients $c_{j,q}$ are zero.

To prove this, take the directional derivative of the outgoing corrections for the two candidate graphs. Outside the larger circle their difference has only finitely many angular orders, by outgoing uniqueness from $r=r_0$ and separation of variables. Thus for every sufficiently high order the two derivatives coincide there. Their traces on the reference circles follow by the difference-quotient proof of (4) in [the crossing calculation](plane-wave-terms-at-the-crossing.md). Consequently (5) there holds for every sufficiently large $l$. No exact matching assumption is needed to obtain these high-order equations.

For a nonzero input $v_j$, let $d_j$ be the highest index with nonzero coefficient. Its positive regular coefficient of order $N$ is $i^N e^{-iN\alpha_j}$ times the polynomial $\sum_q c_{j,q}(-iN)^q$. The conjugated input has the same degree and leading magnitude. In the four rows $m=\pm1,\pm n$ of (5), divide by $(b/2)^l/l!$. The incident terms have magnitudes asymptotic to positive constants times $l^{d_j-m}$ when $j=|m|$ and $v_j\ne0$. The parts from the outgoing $J_N$ coefficients decay faster than every inverse power. If at least one input is nonzero, divide again by $l^D$, where

$$
 D=\max_{j:v_j\ne0}(d_j+j).
$$

Both positive rows now have right hand side tending to zero. Their limiting two by two matrix is invertible by (1) of the crossing calculation. The two rescaled wall coefficients must tend to zero. But one negative row has right hand side of magnitude tending to a positive constant, a contradiction. This proves the lemma.

**Consequence.** Suppose for some fixed positive integer $K$ along a sequence of matches,

$$
 p_R=p^0+u_R+v_R+o(\varepsilon^K),\qquad
 \|u_R\|=O(\varepsilon^{\delta'}),\qquad v_R\to0,
\tag{2}
$$

where $\delta'>0$, $u_R$ has a fixed finite bound on its angular orders, and $v_R$ belongs to the space of the lemma with derivatives through $K$. Then all coefficients of $v_R$ are $o(\varepsilon^K)$.

In fact, expand $\mathcal F(p^0+u_R)$ to a fixed degree $h$ with $(h+1)\delta'>K$. All terms except an $o(\varepsilon^K)$ remainder have a common finite bound on their angular orders. Apply the projection $\Pi$ deleting those orders. It is bounded since it subtracts finitely many Fourier coefficients. The lemma gives $\|\Pi D\mathcal F(p^0)v_R\|\ge c_K\|v_R\|$ by compactness of the unit sphere in this finite-dimensional space. Subtract the expansions with and without $v_R$ and use continuity of the derivative. Since $\mathcal F(p_R)=0$, this yields

$$
 c_K\|v_R\|\le o(\varepsilon^K)+o(1)\|v_R\|.
$$

The conclusion follows by equivalence of norms. Independence of the derivatives themselves follows from their polynomial Fourier coefficients. This argument does not assume a convergent expansion in $\varepsilon$ of either the shapes or the array.

## 3. The moment conditions forced by propagation from large distances

For fixed $K$, uniformly for $|x|\le L$, $c\le t\le C$ and real $\alpha$, one has

$$
 G_R(t,\alpha,x)=
 \sum_{2h\le K}(\varepsilon^2t)^h
 \frac{(-i/2)^h}{h!}
 \prod_{\ell=1}^h\left(\partial_\alpha^2+(\ell-1/2)^2\right)P_\alpha(x)
 +O(\varepsilon^{K+1}).
\tag{3}
$$

For a direct verification, the large positive argument expansion of $H_0^{(1)}$ and the Taylor series of $|x+(R/t)d(\alpha)|$ give a uniform expansion in integer powers of $t/R$ with smooth coefficients. Identify each coefficient by taking a fixed angular Fourier order $m$ in $x$. The addition formula replaces the radial source factor by $(-1)^m H_{|m|}^{(1)}(R/t)$. After removing the common leading factor this gives $i^{|m|}$ times the expansion with coefficients

$$
 \frac{(i/2)^h}{h!}\prod_{\ell=1}^h\big(m^2-(\ell-1/2)^2\big).
$$

These coefficients also follow by inserting $r^{-1/2}e^{ir}\sum_h a_h r^{-h}$ into the radial Bessel equation. They agree with (3) since $\partial_\alpha^2$ gives $-m^2$ on each mode. Only a fixed-order Hankel expansion is used for this identification, with no summation of remainders over $m$.

Taylor expand in $\alpha=\alpha_j+\varepsilon s$ in each term of (3). All the remainders are $O(\varepsilon^{K+1})$ after integration by the uniform bound on the absolute moments. Thus (1) has the form (2), with $u_R$ from the stated approximations to $Q_{j,R}-p_j^0$. For each $q\le K$, the coefficient of $\partial_\alpha^q P_{\alpha_j}$ in $v_R$ is

$$
 \mathbf 1_{q=0}+
 \varepsilon^q
 \int\sum_{2h\le q}
 \frac{(-it/2)^h}{h!}\frac{s^{q-2h}}{(q-2h)!}\,dM_{j,R}(s,t)
 +O(\varepsilon^{q+1}).
\tag{4}
$$

Only the highest derivative in each product of (3) can contribute at power $q$. Lower derivatives cost at least one extra power. For $q=0$ the leading sum and the incident wave cancel in the limit by assumption. Therefore $v_R\to0$ as required.

The uniform exponential moment supplies a weakly convergent subsequence of each family of measures, with convergence of every polynomial moment, by truncation in $s$. Let $M$ be a limit for either wave. For each $q$ take $K\ge\max(1,q)$ in Section 2. The coefficient in (4) is $o(\varepsilon^K)$. Divide by $\varepsilon^q$ and pass to the limit. All Taylor coefficients at zero of the following holomorphic function vanish:

$$
 1+\int \exp(sz-it z^2/2)\,dM(s,t),\qquad |\Re z|<\eta .
\tag{5}
$$

In particular the mass is $-1$, the first moment in $s$ vanishes and $\int s^2\,dM=i\int t\,dM$. These first few equations alone allow complex weights. The contradiction needs the higher orders.

## 4. No bounded measure can meet all the conditions

By the identity theorem (5) vanishes throughout the strip. Take $z=iu$ for real $u$. Then

$$
 \int e^{i(su+t u^2/2)}\,dM(s,t)=-1
 \qquad\text{for every real }u.
$$

Average in $u$ on $[-B,B]$ and let $B\to\infty$. For each fixed $s$ and $t>0$ the average on the left tends to zero. Indeed complete the square and scale by $\sqrt t$. The integrals of $e^{iv^2/2}$ over arbitrary real intervals are uniformly bounded by direct integration by parts outside $[-1,1]$. The averages have modulus at most one, so dominated convergence for the finite measure gives $0=-1$. This proves the theorem.

## 5. A finite test for one distant ring

Assume instead that $t=1+o(1)$ uniformly on the supports, $|s|\le S$ and $\|M_{j,R}\|_{\rm TV}\le A$. This allows sources at distances $R+o(R)$. Fix a positive integer $h$. We only need the approximation hypothesis on each $Q_{j,R}$ through $k_0=2h$, hence with error $o(R^{-h})$ and some fixed finite bound on its angular orders. Retain convergence to $p_j^0$ at a positive power rate and cancellation of the leading plane wave.

The first $2h+1$ Taylor coefficients of (5) must vanish. Multiplying by $e^{iz^2/2}$ now gives

$$
 \int s^{2h}\,dM=-i^h \frac{(2h)!}{2^h h!},\qquad
 A S^{2h}\ \ge\ 1\cdot3\cdot5\cdots(2h-1).
\tag{6}
$$

This is necessary at **each** incidence. For instance, if $S=1$ and $A=2$, accuracy $o(R^{-2})$ suffices for a contradiction since the fourth moment must have modulus $3$. For any fixed $A,S$ some finite $h$ violates (6), by the ratio of consecutive terms. For $h=1$ the calculation already forces $\int s^2\,dM=-i$, including its phase. Replacing the outgoing kernel by its complex conjugate would change that sign.

Here is a direct check that the local field hypotheses allow very accurate illumination. At radius $R$ use a continuous distribution with a single angular Fourier density of order $j$. Its field on the central disk is a scalar multiple of $J_j(r)e^{ij\theta}$ by the addition formula. The scalar for the normalized kernel tends to $i^j$ with normalized angular measure, so choose the density coefficient to give exactly $p_j^0$. Take one further normalized source with weight $-1$ at $\alpha_j$. The resulting input $P_{\alpha_j}+p_j^0-G_R(1,\alpha_j,\cdot)$ differs from $p_j^0$ by $O(R^{-1})$ and satisfies the hypotheses with $s=0$. Both waves can be approximated this way and the moving-wall construction gives an exact match for the first local input alone. The second moment excludes simultaneous matching. These prescribed source distributions test the local equations. They have not been realized here by passive sound-soft disks.

**What worked.** The same finite system of wall equations detects plane waves and angular derivatives of every fixed order. For fields from sources moving away, the next angular derivatives are prescribed by diffraction. Matching every order would require a bounded measure to represent a constant by the quadratic phases above.

**What remains.** We have not deduced the decomposition and estimates in Section 1 for arbitrary passive arrays. A wider distribution of directions, mass at widely separated radial scales, increasing total variation, or a background with significant high angular orders can invalidate this argument. The local annulus hypothesis also excludes other possible shapes. This proof supplies no unrestricted uniqueness claim.
