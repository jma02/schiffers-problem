# Stable finite readings and far-to-near continuation on singular obstacle models

Consider a compact real-analytic $p$-parameter family of arbitrary bounded $C^{2,\mu}$ obstacles with connected exterior, with any finite list of componentwise soft or hard assignments. The analytic dependence concerns the *parameters*. Individual walls do not need spatial analyticity. Fix one wave $(k,d)$ with $k>0$. There are $2p+1$ real point quadratures at receivers in any prescribed nonempty open aperture that preserve the $L^2$ distance between **every pair of full far-field columns** up to two uniform positive constants. The result applies to the original family, including exact collisions, invisible tangent velocities, and arbitrarily singular approaches to them. It gives a statement about the data even if the obstacle parameters cannot be identified.

Let $G=F(D_a,L;k,d)-F(D_b,L';k,d)$. A list $\mathcal R$ of point-quadrature evaluations and constants $c,C>0$ satisfy

\[
c\|G\|_{L^2(S^{n-1})}\le |\mathcal R G|\le C\|G\|_{L^2(S^{n-1})}.
\tag{1}
\]

If the same list is required for a compact positive frequency and incidence band, $2p+n+1$ readings suffice. One fixed list can serve all positive bands by a countable deterministic exhaustion, with separate constants for the separate bands. More generally two finite-dimensional analytic families of dimensions $p_1,p_2$ may be compared using $p_1+p_2+1$ readings at fixed wave. Assume throughout that the compact parameter sets have finite compact real-analytic nuisance charts of the indicated dimensions, with the data extending analytically across their boundaries. A parameter box or compact analytic manifold with charts suffices.

## 1. Normalize all data differences, including at hidden collisions

Write $s$ for the pair of parameter vectors and any common wave parameters. On every nuisance chart the scalar $H(s)=\int_{S^{n-1}}|G(s,\omega)|^2\,d\omega$ is real analytic and nonnegative on an open neighborhood of the real compactum. Joint analytic dependence and compactness of the receiver sphere justify integration in this assertion. Omit open chart components where $H$ is identically zero. Apply embedded real-analytic resolution to the function $H$. Over compacta one obtains finitely many local proper-resolution charts, in which

\[
H(\pi(x))=u(x)\prod_{j=1}^l x_j^{2m_j},\qquad u(x)>0.
\]

The visible powers are even since the function is nonnegative on both sides of the local coordinate divisors. The resolved nuisance manifold has the same dimension as the original chart. Compact subcharts suffice over the compact model. [Bierstone and Milman, *Canonical desingularization in characteristic zero*](https://arxiv.org/abs/alg-geom/9508005)

The joint analytic sphere field $G(\pi(x),\omega)$ is divisible by $a(x)=\prod x_j^{m_j}$. For each $j$ keep the other coordinates fixed at ordinary real values off their divisors. A first nonzero Taylor coefficient in $x_j$ of order $h<m_j$, as a function of $\omega$, would give a strictly positive coefficient at order $2h$ of its squared $L^2$ norm. Every lower coefficient therefore vanishes as an $L^2$ function and pointwise on the sphere. Analytic continuation in the remaining nuisance coordinates extends this conclusion across their divisors. Analytic coordinate division for each $j$ now gives joint division by the product. The resulting analytic profile $P=G\circ\pi/a$ has $L^2$ norm $\sqrt u$ even on the exceptional divisors, by continuity from their complement. This constructs finitely many compact analytic families of nonzero limiting profiles, including those arising at arbitrary exact data coincidences.

Let $D$ bound the nuisance dimension and let $A$ be a compact receiver-direction and phase box, of nonempty interior, strictly within the requested aperture and allowed open phase interval. For each resolved $x$ the function $\Re(e^{-i\gamma}P(x,\omega))$ is real analytic and has zero set of dimension at most $\dim A-1$ in $A$. It cannot vanish on an open box since the phase varies independently and the full sphere column is nonzero. The set of $M$ receiver tuples simultaneously annihilating some profile is contained in a compact subanalytic set of dimension at most $D+M(\dim A-1)$. Use compact coordinate boxes in the resolved manifold to obtain this estimate even if a subset of the original nuisance set has an irregular boundary. For $M>D$ these exceptional tuples have nowhere dense projection in $A^M$. Choose a rational coordinate tuple in the open dense complement. Compactness gives a positive lower bound and a finite upper bound on the receiver norm of all the profiles, relative to their $L^2$ norm. Multiplying back by $|a|$ proves (1). Identically equal columns obey it as well. Here $D=2p$ at one fixed wave, and $D=2p+n$ on the whole common wave band. Countable band or family exhaustions with the same dimension bound use a dense intersection in the same receiver box. The resulting tuple need not have rational coordinates on a noncompact exhaustion.

## 2. A uniform near-field estimate for undeformed templates

Fix a sphere $S_R$ strictly enclosing every solid in the compact catalogue. Let $g(s)$ be the difference of the two scattered Dirichlet traces on $S_R$. For each fixed $j$ this is a real-analytic function of the nuisance parameters with values in $C^j(S_R)$, by the outgoing problem and interior regularity on a free annulus about $S_R$. On real parameters,

\[
G(s)=B_{k(s)}g(s),
\]

where the radiating exterior Dirichlet-sphere to far-field map $B_k$ is injective, continuous and analytic for positive $k$. Near any exceptional divisor in §1, the first $m_i$ values of the $x_i$ Taylor coefficients of $g\circ\pi$ vanish. Indeed, if lower coefficients vanish, the next coefficient of $G\circ\pi$ is $B_{k(\pi(x_0))}$ of the corresponding next coefficient of $g\circ\pi$. Injectivity gives the induction. The same coordinate division, now for Banach-valued analytic functions, yields an analytic $C^j$ trace after dividing by $a$. The normalized trace therefore remains uniformly bounded on the resolved compact charts. The exterior sphere Dirichlet-to-Neumann operator on a compact positive band controls the normal derivative, using a higher trace norm if needed. Thus for each fixed integer $j\ge0$,

\[
\|U_a-U_b\|_{C^j(S_R)}+\|\partial_\nu(U_a-U_b)\|_{C^j(S_R)}
\le C_{j,R}\|G\|_{L^2(S^{n-1})}\le C'_{j,R}|\mathcal R G|.
\tag{2}
\]

Here $U_a,U_b$ use the same incoming plane wave. The constants may depend strongly on the catalogue, wave band and enclosing radius. Equations (1)–(2) give a concrete noise interpretation. Fit the observed finite real readings by minimizing Euclidean residual over the compact model at the known wave. Measurement error at most $\delta$ gives error at most $2C'_{j,R}\delta$ in the reconstructed near Cauchy field, including when there are several exact minimizing shapes.

## 3. Relative partial-wave truncation and the inverse-series application

On $S_R$ the far-field Green formula uses the two Cauchy traces paired with $e^{-ik\omega\cdot y}$ and its normal derivative. Truncate the exponential power series at degree $N$ for the conormal term and $N-1$ for the normal-derivative term, accounting for its additional linear factor in $\omega$. For $N\ge1$ this gives an angular polynomial of degree at most $N$. By (2) its uniform approximation error is bounded by $C(k_+R)^N\|G\|_2/N!$, with $k_+$ the maximum frequency on the prescribed compact band. Thus for the spherical-harmonic orthogonal projection $\Pi_{\le N}$ one has

\[
\|(I-\Pi_{\le N})G\|_2\le C\frac{(k_+R)^N}{N!}\,\|G\|_2
\]

uniformly even across higher-order self-collisions. This controls the *relative* angular tail of the discrepancy, which would not follow from an absolute tail estimate on the two columns separately.

For the common-deformation linear estimate, include the amplitude $t$ among the nuisance parameters and use its analytic formula on a closed interval across zero. Add the squares of the finitely many reading witnesses from that estimate to $H$, or use (1) to bound those finitely many readings above in terms of the full norm. The same argument reduces the complete two-sided linear-in-$|t|$ separation on the full band to $2p+n+2$ real point quadratures; at fixed wave $2p+2$ suffice for all amplitudes including their singular limit. At fixed nonzero amplitude and wave the count returns to $2p+1$. [Common ambient deformation](common-deformation-one-wave-model.md)

**What worked.** The squared full-column norm is one real-analytic scalar. Resolving that scalar and dividing the physical Cauchy traces by its same factors controls continuation and sampling on every model secant. **Limits.** The result preserves the exact equivalence relation of the unmodified full data; shape identifiability still requires a shape theorem. The global shape inverse need not be analytic at a singular parameter. Neither (2) nor the relative cutoff is uniform over arbitrary infinite-dimensional obstacle classes.

## 4. Exact physical countercontrol near a prescribed arbitrary generator

Fix a mixed $C^{3,\mu}$ generator $D$, a single prescribed $k,d$, and any $M$ continuous real observations of its far-field column. These can be nonlinear. Every sufficiently small shape neighborhood of $D$ contains two different obstacles that give **exactly the same $M$ readings** and different full columns. The pair may be chosen with the same boundary labels, topology and individual component volumes as $D$. If $D$ is real analytic both examples can be real analytic.

On one wall take $M+1$ disjoint-patch zero-flux normal variations with independent linearized full far fields. Such variations are produced by divergence-free ambient velocities; their soft or hard boundary loads have distinct supports and are nonzero. Approximate by bounded real-analytic divergence-free velocities while preserving the finite rank on the full data. For $b\in\mathbb R^{M+1}$ set $D_b=\operatorname{Fl}^1_{\sum b_jV_j} D$. On a sufficiently small parameter ball, the full column of this *physical* template family satisfies $\|F_{b_1}-F_{b_2}\|_2\ge c|b_1-b_2|$. This follows by integrating the difference between its derivative and its injective derivative at zero, of positive least singular value in the finite parameter space. Apply the Borsuk–Ulam theorem to the continuous map sending $v\in S^M$ to the prescribed $M$ readings of $D_{tv}$. Some antipodal pair has equal readings. Its full columns are at least $2ct$ apart. This works for every sufficiently small $t>0$. The partners can both vary with $t$. [Volume-preserving wall variations](common-deformation-one-wave-model.md)

In particular take as readings the real and imaginary parts of all spherical harmonic coefficients of degrees $\ell\le N$. The resulting physical pair has a nonzero difference $G$ with $\Pi_{\le N}G=0$ *exactly*. Choose an enclosing sphere $S_R$, fixed throughout the small neighborhood. Under the normalization $u^{sc}\sim r^{-(n-1)/2}e^{ikr}F(\omega)$ put $\nu=(n-2)/2$. Mode separation and the large-radius outgoing asymptotic give

\[
\|(U_{tv}-U_{-tv})(R\,\cdot)\|_{L^2(S^{n-1})}
\ge R^{-\nu}\sqrt{\pi k/2}\,|H_{N+1+\nu}^{(1)}(kR)|\,\|G\|_2.
\]

Indeed the trace-to-far ratio in degree $\ell$ has modulus $R^{-\nu}\sqrt{\pi k/2}\,|H_{\ell+\nu}^{(1)}(kR)|$, increasing in $\ell$ by Nicholson's positive integral. At fixed $kR$ the large-order growth is asymptotic to $\Gamma(N+1+\nu)(2/kR)^{N+1+\nu}/\pi$ for the Hankel factor. Thus local uniform norm equivalence and a universal relative partial-wave cutoff both fail on the unrestricted class, even among volume-preserving perturbations of the prescribed geometry. The upper estimate in §3 and this lower example concern different shape priors. [Nicholson integral](https://dlmf.nist.gov/10.9.E30) · [Large-order Hankel asymptotics](https://dlmf.nist.gov/10.19.E2)

**What worked.** Antipodal matching imposes the finite equalities on the actual scattered fields while full-column rank supplies a strictly positive gap. **Limit.** As $N$ increases both partners may tend to the same reference, and the finite-chart least singular value may deteriorate. The construction gives no nontrivial pair with equal full columns.
