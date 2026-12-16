# Disconnected planar obstacles near a segment from one wave

Use closed planar sound-soft solids with $C^2$ boundaries and connected exteriors. Measure lengths in units of $1/k$. The measurement is the full complex far field. For compact $E$ write
$$
 \mathcal E(\mu)=\iint\log\frac1{|z-w|}\,d\mu(z)d\mu(w),\qquad
 c(E)=\exp\big(-\inf_{\mu}\mathcal E(\mu)\big)
$$
where the infimum is over probability measures supported on $E$. Thus $c$ is logarithmic capacity and $c(\varnothing)=0$. In particular a disk of radius $r$ has capacity $r$ and a segment of length $2a$ has capacity $a/2$.

**Theorem.** For every fixed $R$ there is $\delta>0$ with the following property. Let $D\subset\overline B_R$ be an admissible obstacle. Either of these conditions suffices to determine $D$ from **any one prescribed plane wave** against any admissible competitor.

1. $c(D)\le\delta$.
2. For some closed segment $I\subset\overline B_R$ of length $2a>0$,
$$
   c\big(D\cap\{z:\operatorname{dist}(z,I)\ge\delta\}\big)\le\delta,
              \qquad c(D)\ge a/2-\delta.                         \tag{1}
$$

There is no bound on the number of components and no separation hypothesis. The test in (1) uses the capacity of the **whole** obstacle, even when some material is far from the segment. The tolerance is qualitative. We give an example below where the total length of the projections of the pieces tends to zero.

## 1. Estimates for logarithmic energy

For a signed measure $\sigma$ of mass zero with compact support whose positive and negative parts have finite logarithmic energy,
$$
   \left|\int f\,d\sigma\right|^2
             \le \frac{\mathcal E(\sigma)}{2\pi}
                                   \int|\nabla f|^2                \tag{2}
$$
for continuous compactly supported $H^1$ functions $f$. For smooth densities put $p(z)=\int\log(1/|z-w|)\,d\sigma(w)$. Then $-\Delta p=2\pi\sigma$, and $p=O(1/|z|)$, $\nabla p=O(1/|z|^2)$ at infinity by cancellation. Integration by parts gives $\int|\nabla p|^2=2\pi\mathcal E(\sigma)$ and proves (2).

Convolve with smooth radial probability densities supported in disks of radii tending to zero. For each positive self-energy or mutual energy the averaged kernel is bounded above by the original one by the circle mean formula for the logarithm, and bounded below uniformly on the compact sets in question. It converges pointwise, including at zero. Fatou's lemma and the upper bound give convergence of each energy. The mutual energy is finite by the smooth mass-zero inequality applied to the smoothed measures of equal mass, followed by Fatou's lemma. This proves (2) by passage to the limit, using also uniform and $H^1$ approximation of $f$ by smoothing.

For $I=[-a,a]$ denote by $\mu_I$ the image of $d\theta/\pi$, $0<\theta<\pi$, under $a\cos\theta$. Its potential is
$$
   \int\log\frac1{|z-w|}\,d\mu_I(w)=\log(2/a)-g_I(z),
   \qquad g_I(z)=\operatorname{arcosh}
                    \frac{|z-a|+|z+a|}{2a}.                      \tag{3}
$$
Indeed choose $|\zeta|\ge1$ with $z=a(\zeta+\zeta^{-1})/2$. Factor $z-a\cos\theta=a(\zeta-e^{i\theta})(\zeta-e^{-i\theta})/(2\zeta)$ and use the circle mean of the logarithm. Then $g_I=\log|\zeta|$, giving (3) also at the endpoints by integrability. Thus $\mathcal E(\mu_I)=\log(2/a)$, minimal by nonnegativity in (2) applied to differences of probabilities on $I$. The same proof with normalized circle measure gives the disk formula. Rigid motions transport (3) to general segments.

For any probability $\mu$ supported on $D$ of finite energy, (3) gives
$$
  \mathcal E(\mu-\mu_I)=\mathcal E(\mu)-\log(2/a)+2\int g_I\,d\mu . \tag{4}
$$
If $U$ is continuous, locally $H^1$ and zero on $D$, take a fixed smooth cutoff $\chi$ equal to one on $\overline B_R$. Apply (2) to $\chi |U|$ to get
$$
   \int |U|\,d\mu_I
        \le (\mathcal E(\mu-\mu_I)/(2\pi))^{1/2}
                                  \|\nabla(\chi|U|)\|_2 .         \tag{5}
$$

We also need that if compact $E_j\subset\overline B_R$ have $c(E_j)\to0$, one can take $h_j\in H^1_0(B_{R+2})$ equal to one almost everywhere on $E_j$, with $0\le h_j\le1$ and $h_j\to0$ in $H^1$. In the disk of radius $T=R+2$ minimize the squared gradient norm subject to $h\ge1$ almost everywhere on $E_j$. The minimizer exists by closed convexity, and truncation gives the indicated bounds. Positive variations show that $-\Delta h$ is a positive measure supported on $E_j$. Its mass $m$ equals $\int|\nabla h|^2$, by using the difference of $h$ and a smooth cutoff equal to one near $E_j$ as a two-sided variation.

If $m>0$, the probability $\nu=(-\Delta h)/m$ has logarithmic energy at most $C_R(1+1/m)$. To see this, smooth $\nu$ by radial convolution at scale below $1/2$. Its action on tests in $H^1_0(B_T)$ is bounded by $C_R/\sqrt m$ times the gradient norm. Indeed smooth the zero-extended test instead, multiply by a fixed cutoff equal to one near $\overline B_R$ and use Poincaré's inequality. For the smoothed measure the squared dual norm is the integral against two copies of the measure of the disk Green kernel
$$
       (2\pi)^{-1}\log\frac{|T^2-z\bar w|}{T|z-w|},
$$
by the Dirichlet energy identity. The regular part is bounded on the supports. Passing to the limit by Fatou's lemma proves the estimate. Thus $m\to0$ as claimed. In particular $|E_j|\to0$ by Poincaré's inequality.

## 2. Proof of the theorem

Suppose there are counterexamples $D_j,H_j$ with tolerances $\delta_j\to0$ and converging incident directions, after taking a subsequence. In case 1 put $E_j=D_j$ and $I=\varnothing$. In case 2 let $E_j$ be the compact exceptional set in (1). Use rigid motions and constant phases of the fields to put $I_j=[-a_j,a_j]$, with $a_j\to a\ge0$ and $I=[-a,a]$. Increase the fixed enclosing radius if needed. In either case $|D_j|\to0$ and for each smooth test $\varphi$ compactly supported off $I$, the tests $(1-h_j)\varphi$ vanish almost everywhere in $D_j$ eventually and converge to $\varphi$ in $H^1$.

Write $U_j$ for the total field of $D_j$, extended by zero. These fields are bounded in $H^1$ on every fixed ball. Indeed use [the proof of (9)–(13) for parallel planes](uniqueness-near-parallel-planes.md#2-a-uniform-estimate-for-obstacles-with-small-incident-data), with the incident plane times a fixed cutoff as lift, and the tests above in place of (8) there. In detail, if the norms diverged, after normalization the outgoing limit would have zero imaginary flux at a fixed enclosing sphere by the energy identity. The fields converge smoothly near that sphere after passage to a subsequence by free interior estimates, and the limit is outgoing by representation. Rellich's lemma gives zero outside. The modified tests give the free equation off $I$ for the weak limit, hence zero almost everywhere by continuation since $I$ has connected complement and zero area. Strong $L^2$ convergence and the real energy identity then contradict normalization.

Consequently we obtain weak local $H^1$, strong local $L^2$ and almost everywhere convergence to $U$ solving Helmholtz off $I$, with the prescribed limiting incident wave and outgoing remainder. Representation beyond the enclosing ball gives a uniform $O(|x|^{-1/2})$ bound for the scattered fields. No smooth convergence through the exceptional sets is needed. If $I$ is empty or a point, $U$ is the incident wave by removability of points in $H^1$ and free outgoing uniqueness.

Suppose $a>0$. Choose probabilities $\mu_j$ on $D_j$ with
$$
             \mathcal E(\mu_j)\le-\log c(D_j)+1/j
                                \le\log(2/a)+o(1).
$$
Then $\mu_j(E_j)\to0$. Indeed the part of the energy on $E_j\times E_j$ is at least $\mu_j(E_j)^2\log(1/\delta_j)$, and the kernel is bounded below on the fixed ball. On the rest of $D_j$ the functions $g_I$ tend uniformly to zero, and on the whole ball they are uniformly bounded. Thus (4) implies $\mathcal E(\mu_j-\mu_I)\to0$. Apply (5) with $U_j$, using continuity of the zero extension and the uniform local bounds. The integrals $\int |U_j|\,d\mu_I$ tend to zero. Since $d\mu_I=dx/(\pi\sqrt{a^2-x^2})$ on $I$, this implies $L^1$ convergence of the traces to zero with respect to length. Weak trace convergence gives $U|_I=0$.

By [the one-wave segment theorem, Theorem 2](one-wave-near-any-segment.md) the zeros of $U$ off $I$ have no real analytic arc. They are locally finite there by the nodal argument in [Section 5 of the two-wave segment proof](two-nonparallel-waves-near-any-segment.md#5-passing-from-thin-obstacles-to-the-segment). The rest of that section applies with just one field. For clarity, $H_j$ are in a fixed ball by the uniform far bound at exposed farthest points. If $H_j\subset D_j$, a disagreement component in $D_j$ carries a nonzero Dirichlet solution at eigenvalue one for the competitor, impossible by Faber–Krahn since $|D_j|\to0$. Otherwise take a component $\Omega_j$ of the exterior of $D_j$ minus the closure of the unbounded common exterior, containing points of the interior of $H_j$ outside $D_j$. The field $U_j$ vanishes on its boundary, so $W_j=\mathbf1_{\Omega_j}U_j\in H^1_0(\Omega_j)$ by truncating the real and imaginary parts away from zero. By continuation and Faber–Krahn its support has a fixed lower area bound. The functions $W_j$ are bounded in $H^1$ and supported in a fixed ball. Their strong $L^2$ limit along a subsequence is nonzero since $U_j\to U$ strongly there and $U\ne0$ almost everywhere.

But for such a limit $W$, the quotient $W/U$ off $I$ and the isolated zeros is locally $H^1$ and takes values in $\{0,1\}$ almost everywhere by pointwise subsequential convergence. It is constant on this connected open set by differentiating its square, and zero at infinity. This contradiction proves the theorem. $\square$

## 3. Many small pieces and the transition in size

Fix $a>0$ and let
$$
   x_j=a\cos\frac{(2j-1)\pi}{2N},\qquad 1\le j\le N .
$$
Suppose the solid contains the $N$ disks with centers $x_j$ and radii $r_N=o(N^{-2})$ and is itself within distance $o(1)$ of $[-a,a]$. The disks are eventually disjoint. If $\log(1/r_N)=o(N)$, **every single incident direction identifies the solid for all sufficiently large $N$**, with no assumptions on the remaining material inside the shrinking neighborhood. For example take just the disks with $r_N=\exp(-\sqrt N)$. Their total projected length tends to zero.

Indeed put mass $1/N$ uniformly on each disk boundary. For this probability $\mu_N$, the circle mean and the product of the pairwise distances give
$$
 \mathcal E(\mu_N)=\frac{\log(1/r_N)}{N}
    -\frac{N(N-1)\log a+N\log N-(N-1)^2\log2}{N^2}.              \tag{6}
$$
To check the product, the monic polynomial with these roots is $a^N 2^{1-N}T_N(x/a)$ with $T_N(\cos\theta)=\cos(N\theta)$. Multiply the absolute derivatives at the roots and use $\prod_j\sin((2j-1)\pi/(2N))=2^{1-N}$ from evaluation at the two endpoints. This gives (6), which tends to $\log(2/a)$, proving (1) for any fixed tolerance eventually.

For the union of just these disks, if $\log(1/r_N)/N\to\alpha\in[0,\infty]$, then in fact
$$
                        c(D_N)\longrightarrow (a/2)e^{-\alpha}.   \tag{7}
$$
For the lower bound use (6). For the upper bound truncate the kernel from above at a fixed large $M$. The truncated kernel is continuous even on the diagonal. Any weak limit of approximate minimizing probabilities is supported on the segment. For masses $p_j$ on the disks the energy omitted by truncation is at least
$$
    (\log(1/(2r_N))-M)\sum_j p_j^2
                    \ge (\log(1/(2r_N))-M)/N
$$
for large $N$. Pass to the limit, then take $M\to\infty$ using the energy minimum on the segment. This proves (7), including the case of divergent energies.

**What worked.** The scalar capacity bound implies the trace estimate (5) even when almost every perpendicular line misses the material. The opposite extreme of vanishing capacity gives the free plane wave directly.

**What did not suffice.** Hausdorff convergence alone does not imply full segment capacity. Formula (7) gives any intermediate value for a suitable exponential rate. For $0<\alpha<\infty$ the argument above does not force either limiting field. The [checks](check_segment_capacity.py) test the distance product, logarithmic energies, exterior potential and the different limits in (7).
