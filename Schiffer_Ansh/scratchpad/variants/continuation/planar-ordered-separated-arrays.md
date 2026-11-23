# One forward reading for nested planar arrays with logarithmic screening

Take finite arrays of sound-soft clusters $K_j\subset D_j\subset\overline B_{R_j}(c_j)$ for $1\le j\le N$, with disjoint reporting disks $\overline B_{4R_j}(c_j)$. Assume the clusters are admissible $C^2$ solids with connected exterior. Empty inner clusters are allowed. Write $F_K,F_D$ for the columns of the unions, $a_k=e^{i\pi/4}/\sqrt{8\pi k}$, $\epsilon_j=kR_j$, $L_j=\log(1/\epsilon_j)$, and

\[
C_E=\log(2/(k\operatorname{cap}_{\log}E))-\gamma+i\pi/2,\qquad
B_j=\frac{2\pi\log(\operatorname{cap}_{\log}D_j/\operatorname{cap}_{\log}K_j)}{C_{D_j}C_{K_j}}.
\]

For an empty inner cluster set $B_j=2\pi/C_{D_j}$, and omit empty outer clusters. Let $s_{ji}=|c_j-c_i|-4R_j-R_i$ for $i\ne j$, and $H_m=H_m^{(1)}$. There are universal constants $A,C,\epsilon_0>0$. With $\max_j\epsilon_j<\epsilon_0$, take

\[
\Gamma=A\max_j\sum_{i\ne j}
\frac{|H_0(ks_{ji})|+\epsilon_jL_j |H_1(ks_{ji})|}{|C_{D_i}|},\qquad \delta=\max_j\epsilon_jL_j.
\]

If $\Gamma<1$, the nested difference has the form

\[
-\frac{F_D(\omega,d)-F_K(\omega,d)}{a_k}
=\sum_j e^{ik(d-\omega)\cdot c_j}B_j(1+e_j),\qquad
|e_j|\le 2t+t^2,\quad t=C\left(\delta+\frac{\Gamma(1+\delta)}{1-\Gamma}\right).
\tag{1}
\]

All constants are independent of the number and shape of the clusters and the diameter of the whole array. In the forward direction all center phases equal one. For $\Gamma$ and the largest $\epsilon_j$ sufficiently small, **one real forward quadrature** is strictly ordered by every nonzero componentwise enlargement, with lower bound $\tfrac12\sum_j|B_j|$ in the normalization on the left of (1). Off the forward direction the same conclusion, with a corresponding cosine factor, holds if the center phases lie in a known common arc of width strictly less than $\pi$ with enough phase margin. The radius-only condition obtained by replacing $|C_{D_i}|$ with $L_i$ is sufficient.

## 1. A local estimate for a general incoming field

In one reporting disk let $f$ solve Helmholtz throughout $B_{4R}(c)$, and define

\[
X(f)=|f(c)|+RL\|\nabla f\|_{L^\infty(B_{4R}(c))}.
\]

Let $w$ be its outgoing Dirichlet scattered solution with boundary value $-f$ on the cluster $E$. The total $U_E[f]=f+w$ is needed in the reporting disk. Write $G_E$ for the static logarithmic Green function with pole at infinity. The isolated fixed-circle proof gives

\[
\left|\frac{C_E U_E[f]}{G_E}-f(c)\right|
\le C L\left(\epsilon|f(c)|+R\|\nabla f\|_\infty\right),
\tag{2}
\]

throughout the free part of the disk, and the same inequality for normalized conormals on the cluster walls. To check this extension, write $A=2R$ and $T=R\|\nabla f\|_\infty$. The zero angular coefficient of $f$ at radius $r$ about $c$ is exactly $f(c)J_0(kr)$. The mean part of the fixed-circle residual for comparison to $f(c)G_E/C_E$ again costs $O(\epsilon^2|f(c)|)$. The nonconstant boundary load is bounded in $H^{-1/2}$ by $C(T+\epsilon |f(c)|)$ using the angular derivative and radial derivative of $f$ at $A$. Substitution in the same coercivity estimate gives the error energy $O(T+\epsilon|f(c)|)$. On $4R$ the nonconstant part of $f$ is bounded pointwise by $C T$ by comparison with its center value. The outgoing part propagates its nonconstant error from $2R$ by the geometric Hankel ratio. The same two ranges of $\log(2R/\operatorname{cap}_{\log}E)$ as in that proof therefore give (2) on the circle. Apply the planar Green inequality and the maximum principle separately to both quadratures inside. [Isolated fixed-circle proof, §§1–3](../../planar-ordered-point-capacity-gap.md)

In particular $\int_{\partial E}|\partial_\nu U_E[f]|\le A_0 X(f)/|C_E|$ by the static total flux $2\pi$. The outgoing field is the negative outgoing single layer of this conormal: the regular field $f$ solves Helmholtz throughout the filled cluster, so its interior representation cancels its Cauchy terms in the exterior Green formula. Consequently the outgoing response from cluster $i$ at cluster $j$ has operator norm in the two local $X$ norms at most

\[
\frac{A}{|C_{E_i}|}\left[|H_0(ks_{ji})|+\epsilon_j L_j |H_1(ks_{ji})|\right].
\]

Here the gradient bound differentiates the outgoing kernel in the target variable and uses the monotonic decrease of $|H_0|,|H_1|$ on positive radii. The absolute denominator is smallest for $E_i=D_i$.

## 2. The array and the nested difference

In the sup product of these local regular Helmholtz spaces, the incoming fields solve $f_j=I+\sum_{i\ne j}w_i[f_i]$ with $I=e^{ikd\cdot x}$. The interaction operator has row norm at most $\Gamma$, and $X_j(I)\le1+\delta$. Its Neumann series gives $X_j(f_j-I)\le\Gamma(1+\delta)/(1-\Gamma)$. The resulting plane wave plus all outgoing fields satisfies each array boundary condition and is the native solution by uniqueness. Apply (2) and the same bound for conormals to the localized fields. For both unit incidences $d$ and $-\omega$, each field or wall-conormal quotient, after multiplying by its local $C_E$ and dividing by the static counterpart, lies within $t$ of the plane phase at $c_j$. For an empty $K_j$ the corresponding local field is directly the regular incoming field $f_j$, within $O(\epsilon_j+X_j(f_j-I))$ of its center plane phase. The product of two such factors after phase removal differs from one by at most $2t+t^2$.

Use the exact nested difference integral on the exterior of the full larger array. Each component of its boundary belongs to exactly one reporting disk. The two local comparisons there and $\int_{\partial D_j}G_{K_j}\partial_\nu G_{D_j}=2\pi\log(\operatorname{cap}_{\log}D_j/\operatorname{cap}_{\log}K_j)$ give (1), including common walls. The forward sign follows because the arguments of all the $C_E$ lie between zero and $O(1/\min_j L_j)$. When $ks<1$ the interaction entry is bounded up to a universal factor by $[(1+|\log(ks)|)+(R_j/s)L_j]/|C_{D_i}|$. This explicitly retains the effect of neighboring subwavelength clusters. At distances $ks\ge1$ both kernels have bound $C(ks)^{-1/2}$. At a fixed wave one can take arbitrarily many equal small clusters on a line with spacing growing proportionally to their number to keep the row sum small; the total diameter and total logarithmic capacity can then grow without bound. The latter follows already by taking two separated disks of the fixed cluster radius and using the equal-mass mixture of their equilibrium measures in the logarithmic energy principle.

## 3. Disjoint guards alone do not give an additive gap

At a fixed $k$, take $N$ disjoint radius-$R=e^{-N^2}/k$ disks with collinear centers at spacing $10R$, and as inner array take the concentric radius-$R/2$ disks. The local $4R$ guards are disjoint. Each local normalized gap has size comparable to $1/N^4$. Their sum has order $N^{-3}$. But the full array is contained in a single ball of radius $10NR$. Its outer logarithmic capacity is at most $10NR$ and its inner capacity at least $R/2$. Applying the isolated whole-array theorem gives an actual scaled forward gap at most $C\log(20N)/N^4$. The ratio of this to the sum of isolated gaps tends to zero. Thus a uniform lower bound proportional to the sum of local log-capacity increments requires an interaction condition or an alternative hypothesis.

**What worked.** The norm of the *regular incoming field* accounts for local cancellation of a nearly constant incident signal at each small wall. It avoids dividing a global absolute scattering error by the very small isolated reporting amplitude. **What failed.** Treating disjoint subwavelength objects as independent monopoles without a row bound can overestimate the real observable gap by an unbounded factor.

## 4. Independent check of the three-dimensional row estimate

For the three-dimensional comparison in the root note, the auxiliary potential $b_i=(N-Y_k)*\mu_i$ satisfies $0\le b_i\le p_i=N*\mu_i$. At guard $j$, the modulus of the outgoing solution of a unit-supremum trace on cluster $i\ne j$ is therefore at most $2R_i/[(1-3x)(|c_i-c_j|-3R_j)]$. The same bound holds on the receiving wall. The row sum $\sigma$ bounds the product trace interaction operator. The native wall trace inputs $g_i$ satisfy $\|g_i\|\le1/(1-\sigma)$ and $\|g_i+I\|\le\sigma/(1-\sigma)$. The isolated correction from changing the input on its own guard costs $C_0\sigma/(1-\sigma)$, where $C_0=(1/3+x)/(1-3x)$. The other clusters together cost $\sigma/(1-\sigma)$. The isolated phase comparison divides the sum by $1-p_j\ge2/3$. Every subsequent local maximum-principle comparison and static capacity identity is unchanged on the individual guards. The nested far-field identity integrates over all the larger walls, and multiplication of the two native local phases gives exactly $e^{ik(d-\omega)\cdot c_j}$. Thus the stated three-dimensional forward array estimate has the claimed uniformity. [Three-dimensional isolated estimate](../../one-angle-ordered-capacity-gap.md)

## 5. Recover independently varying clusters from one illumination

In each reporting disk fix a catalogue totally ordered by inclusion, allowing arbitrary shape changes and multiple wall components. Choose one member $E_j$ independently per catalogue. Set $s_j=\Re(1/C_{E_j})$, with $s_j=0$ for an empty member. Its capacity strictly orders the distinct members. Use a uniform upper radius or capacity in $\Gamma$ for the full catalogue. For $N$ fixed real receivers $(\omega_m,\gamma_m)$ write

\[
y_m=-\frac1{2\pi}\Re\left(e^{-i\gamma_m}F(\omega_m,d)/a_k\right),\qquad
Q_{mj}=\cos(k(d-\omega_m)\cdot c_j-\gamma_m).
\]

Let $l_*=\min_j(L_j+\log2-\gamma)$, $\kappa=\tan(2\arctan(\pi/(2l_*)))$, and $\varrho=2t+t^2$ with the error constant of (1). For any pair of arrays, including pairs in which some clusters grow while others shrink, one has

\[
\|\Delta y\|_2\ge\bigl(s_{\min}(Q)-N[\kappa+\varrho\sqrt{1+\kappa^2}]\bigr)\|\Delta s\|_2.
\]

Indeed change the clusters one at a time. Each consecutive pair is nested, with all other local gaps zero. Each complex strength $\Delta(1/C_E)$ has imaginary part at most $\kappa|\Delta s|$ in absolute value, irrespective of the sign of the step. Telescope (1), then take the Euclidean norm of the resulting $N$ scalar errors. The same derivation gives a Lipschitz upper bound. Any collection with positive lower coefficient is therefore identified by these $N$ real readings of one plane wave. The inverse is Lipschitz in each cluster's capacitary coordinate. No smooth parameterization of a nested catalogue is required.

For arbitrary distinct centers a nonsingular $Q$ can be selected in any given open receiver aperture and quadrature-phase interval. Any real dependence on all such data would be a far-zero outgoing superposition of point sources with strengths times $e^{ikd\cdot c_j}$. Rellich's theorem and the separate point singularities force every strength to vanish. Finite-dimensional point evaluations thus span $\mathbb R^N$. For fixed centers the interaction and single-object errors can be made sufficiently small by shrinking the cluster radii, with $s_{\min}(Q)$ fixed.

For collinear centers $c_j=c_0+j\ell e$, $j=0,\ldots,N-1$, $k\ell\ge\pi$, choose a common sign such that $d\cdot e\mp\pi/(k\ell)\in[-1,1]$. Choose $\omega_m$ with $\xi_m=k\ell(d-\omega_m)\cdot e=\pm\pi m/N$, $m=0,\ldots,N-1$, and quadratures $\gamma_m=k(d-\omega_m)\cdot c_0-\xi_m/2$. Then $Q_{mj}=\cos((j+1/2)\pi m/N)$ is the unnormalized discrete cosine transform. Its least singular value is at least $\sqrt{N/2}$. For example $\kappa+\varrho\sqrt{1+\kappa^2}<1/(2\sqrt{2N})$ gives lower coefficient at least $\sqrt{N/8}$, with no upper bound on $N$. For continuous independent real parameter intervals the number $N$ is optimal among continuous real readings, by invariance of dimension on the interior parameter box.

Each catalogue may instead be a differentiable path of nonnested mixed outward/inward deformations of a **soft** cluster with $\int v q_G^2\ge\theta\int |v|q_G^2>0$. Applying the exact Hadamard formula to one cluster at a time and (2) to the native and reciprocal incoming array fields gives the same estimate with the relative dynamic error $\varrho$ enlarged by a factor $O(1/\theta)$. The local complex capacity derivative has its argument in the same $\kappa$ sector, so integration along the path is controlled by its real capacitary change. This includes independent scaled and translated copies of the explicit asymmetric, pairwise-crossing family in the preceding note. [Crossing-wall calculation, §7](../../planar-ordered-point-capacity-gap.md)

**What worked.** Telescoping along the product catalogue reduces crossing arrays to nested steps, and receiver phases separate the signed local changes that would cancel at a single forward angle. **Limit.** Distinct centers permit nonsingular measurements, but near-collinear far-field columns in a prescribed aperture can give poor conditioning; the positive singular-value comparison is part of the quantitative conclusion.
