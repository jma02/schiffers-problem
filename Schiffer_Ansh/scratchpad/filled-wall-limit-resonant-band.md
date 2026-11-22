# Wall-only filled limits and a full-angular obstruction on a sealed resonance band

The [wall-only collar construction, §4](soft-physical-inverse-nowhere-continuous.md) gives a stronger conclusion than a single missing ball. For a fixed arbitrary admissible sound-soft solid $D$, one can make exact singleton-data generators whose **filled** Hausdorff limit is $\partial D$, while their real far-field kernels converge to those of $D$ at **every fixed positive** frequency, uniformly in incidence and observation at that frequency. Convergence is locally uniform on frequency sets avoiding $\Sigma=\{k:k^2\in\sigma_D(D^\circ)\}$. Their filled distance from $D$ tends exactly to its inradius. This does not assert a global upper bound on inverse instability from other sequences.

## Experiment 1. Check the exhaustion and natural form limit

For every compact positive band only finitely many eigenvalues of the eroded interiors $D_{-t}$ can lie near it. Along a regular tubular erosion they converge to the Dirichlet spectrum of $D^\circ$ as $t\downarrow0$ and increase strictly with $t$ on each original connected component. Thus all frequencies in $\Sigma\cap[1/j,j]$ can be avoided by the eroded cavity spectra at stage $j$, simultaneously avoiding frequencies whose squared distance to the original spectrum is at least $1/j$. At fixed $t_j$ this compact stage set admits bounded homogeneous-problem inverse by the usual compactness proof after refining the collar mesh: the limiting bounded rooms are homogeneous Dirichlet at nonresonant energies and the exterior physical outgoing solution is unique. Take the mesh fine enough for each stage before advancing $j$. Every fixed $k$ eventually belongs to all stage sets, and every compact subset of $(0,\infty)\setminus\Sigma$ does so uniformly. Small mesh dilations for one-wave identifiability or sufficiently close shape perturbations can preserve the desired finite-stage data tolerances and Hausdorff error. The equality with inradius is continuity of $d_H(D,\cdot)$ at $\partial D$.

For the full-angular obstruction below one may, at no cost to the construction, ensure convergence of the bounded-domain variational spaces to the two separated sides of the wall. Fix a containing ball $B_R$ and denote by $V_j$ the $H^1(B_R)$ space of functions zero on the actual solid $A_j$, via zero extension of Dirichlet tests. Its limit is
$$
 V=\{v\in H^1(B_R):\gamma_{\partial D}v=0\}
   =H^1_0(D^\circ)\oplus V_{\mathrm{ext}} .
$$
In the collar mesh take cell length $h_j=o(t_j)$ and minimum occupied fraction $\eta_j$ in the middle collar with $h_j^2/(t_j\eta_j)\to0$. Normal integration and elementary one-dimensional trace inequality in the tube give
$$
 \|\gamma_{\partial D}v_j\|_2^2\le C\left[t_j^{-1}
 \int_{t_j/3<{\rm dist}(x,\partial D)<2t_j/3,\ x\in D}|v_j|^2
              +t_j\int_{B_R}|\nabla v_j|^2\right].
$$
The cells meeting this middle band are fully in the designated material collar for large $j$. The [cell inequality](soft-dense-unique-microstructures.md) bounds the first term by $C h_j^2/(t_j\eta_j)\|\nabla v_j\|_2^2$. This proves weak limit inclusion in $V$. The strong recovery follows by approximating traces-zero functions on the two sides by tests supported away from the wall (outer-sphere traces are unrestricted). Tiny dilations or smooth deformations can be required to preserve a middle-collar occupancy margin, or one may pull back their near-identity chart changes. The subsequent statements hold for every sequence with these two form-limit properties, independently of any specific microstructure.

**What worked.** The eroded cavity can miss the original eigenvalue at each finite stage, even though the original eigenvalue is included as a target frequency at all sufficiently late stages. **Where it stops.** This alone gives no uniform resolvent estimate on a full neighborhood of a limiting sealed resonance.

## Experiment 2. A scattering eigenphase must cross any reference gap

Write $S_A(k)$ for the unitary angular scattering matrix of a bounded sound-soft body $A$, normalized so that free space has $S=I$. A fixed unitary change of spherical-wave convention is harmless. $S_A-I$ is compact with a smooth far-field kernel for $k>0$. Fix $k_*\in\Sigma$ and any point $z$ on the unit circle outside $\sigma(S_D(k_*))$. In particular $z\ne1$. There exist $k_j\to k_*$ such that **$z$ is an eigenvalue of $S_{A_j}(k_j)$**. Consequently
$$
 \lim_{\delta\downarrow0}\liminf_{j\to\infty}
 \sup_{|k-k_*|<\delta}\|S_{A_j}(k)-S_D(k)\|_{\rm op}
 \ \ge\ {\rm dist}(z,\sigma(S_D(k_*)))>0.
$$
One may maximize over $z$ after taking the lower bound. This rules out uniform full far-field kernel convergence through any sealed Dirichlet frequency for the separated variational limit. Scattering eigenphase/interior eigenvalue dualities for a fixed planar obstacle are classical; the comparison below instead counts the *additional cavity modes in this moving wall limit*. [Eckmann–Pillet, Spectral Duality for Planar Billiards](https://arxiv.org/abs/chao-dyn/9405001)

Choose $R$ enclosing all obstacles, moving it slightly if necessary. With $\alpha=(n-2)/2$ and $\nu=\ell+\alpha$, prescribe radial standing waves at radius $R$ proportional to
$$
       w_\ell(k,r)=r^{-\alpha}[H_\nu^{(2)}(kr)+z H_\nu^{(1)}(kr)] .
$$
Multiplication by a fixed scalar makes all these functions real for positive $k$. A countable set of excluded $R$ avoids zeros of any $w_\ell(k_*,R)$. For all $k$ in a neighborhood $J$ of $k_*$ the logarithmic derivatives $L_\ell(k)=\partial_r w_\ell(k,R)/w_\ell(k,R)$ define a real selfadjoint spherical multiplier $L_z(k)$. Indeed the coefficient of $Y_\nu$ is nonzero, so the large-order Bessel expansion gives $L_\ell(k)=-(\ell+n-2)/R+O(1/\ell)$ there uniformly; only finitely many degrees need be checked for denominators. The map is continuous in the $H^{1/2}$ to $H^{-1/2}$ norm. Shrink $J$ so that $z$ stays in the resolvent set of $S_D(k)$ on it, by physical continuity of the closed reference.

On any bounded obstacle exterior $B_R\setminus A$ consider the selfadjoint form on its zero-extended Dirichlet space with free outer trace
$$
  a_{A,k}(v)=\int_{B_R}(|\nabla v|^2-k^2|v|^2)
                  -\langle L_z(k)\gamma_Rv,\gamma_Rv\rangle.
$$
Its kernel is nonzero exactly when $z$ is a scattering eigenvalue. In an orthonormal spherical harmonic basis use coefficients of incoming $H^{(2)}$ and outgoing $H^{(1)}$ for the incoming/outgoing amplitudes; the usual angular convention is unitarily conjugate to this one by fixed degree phases. If there is a nonzero truncated kernel vector, extend from its trace modewise beyond $R$ by $w_\ell(k,r)/w_\ell(k,R)$. The corresponding incoming coefficients are square summable, in fact factorially decaying due to the $Y_\nu(kR)$ denominator and $H^{1/2}$ trace. The incident Herglotz field is obtained from the regular waves $2J_\nu$ with those coefficients. The remaining outgoing waves have outgoing coefficients $(z-1)$ times the incoming coefficients, with convergence in every exterior annulus and the radiation condition; for instance the high-degree singular portions of their coefficients times $H_\nu^{(1)}(kr)$ decay geometrically in $\ell$ on $r>R$, and the exterior solution with this regular incident field and the prescribed outer trace is the standard outgoing lift. If the trace were zero both Cauchy data would be zero, forcing the kernel vector to vanish in the connected exterior. Conversely a scattering eigenchannel gives exactly this boundary relation by the outgoing/incoming expansion of its physical solution. Thus the reference exterior form has zero kernel for $k\in J$ and constant finite negative index there.

At any fixed $k\in J\setminus\Sigma$ the form indices for $A_j$ converge, and by integrality eventually coincide, with
$$
            \operatorname{ind}_-(a_{D,k}^{\mathrm{ext}})
                                      + N_{D^\circ}^{<}(k^2).
$$
To see this directly, $-L_z$ is a nonnegative first-order leading multiplier plus a bounded multiplier on $L^2(\partial B_R)$. The latter trace term is compact relative to the $H^1$ norm and there is a uniform lower Gårding bound. Under the space convergence of Experiment 1, lower semicontinuity of the leading form and strong recovery of finite trial subspaces yield upper and lower min–max convergence on the fixed bounded ball. For the lower bound, subsequences of fixed-size low eigenspaces have orthonormal strong $L^2$ limits by Rellich, retained weakly in the limiting test space; their boundary traces converge strongly in $L^2$. The limit splits over the two sides with no outer-sphere term on the sealed interior. At these $k$ neither limit block has a kernel. This also rules out spurious extra negative indices by the same compactness and finite-dimensional min–max argument.

Choose $k_-<k_*<k_+$ in $J$ with no other sealed spectral point between them. The exact finite-stage negative indices at $k_+$ and $k_-$ differ by the positive multiplicity of the sealed level. The finite-stage forms are continuous in $k$ on the same space and have compact resolvent with uniformly bounded negative spectrum, so some intermediate $k$ must have nontrivial kernel. This gives the claimed scattering eigenvalue. Repeat on arbitrarily small neighborhoods and choose a diagonal sequence. At each such frequency use a unit eigenvector for $S_{A_j}$: by normality of $S_D$, its distance from the unsampled reference spectrum gives the stated norm bound. At positive $k$ the far-field operator differs from $S-I$ by a smooth nonzero dimension-dependent scalar/unitary normalization, so even uniform convergence in both angular variables would contradict the bound.

**What worked.** A real standing-wave test counts the sealed eigenmodes while the reference exterior has a genuine open spectral gap. It requires no model of a resonance pole's width. **Where it stops.** The eigenvector is a possibly varying Herglotz angular density. An operator-norm discrepancy does not imply a discrepancy for any particular preassigned plane wave.

## Experiment 3. Uniform convergence of one prescribed column can survive a sealed resonance

Choose a bounded connected $C^\infty$ obstacle symmetric under reflection $x_1\mapsto-x_1$ and having an odd simple Dirichlet eigenfunction with an eigenfrequency $k_*$ absent from its even spectrum. Such examples are elementary. Start from a centered rectangular box with its first side uniquely longest. Its second Dirichlet eigenvalue is simple and corresponds to the second one-dimensional mode on that longest side; it is odd in $x_1$. Smooth symmetric inner roundings converging from inside preserve isolation, simplicity and odd parity by Dirichlet min–max and compactness on the two reflection subspaces. Choose a compact interval about $k_*$ missing the whole even Dirichlet spectrum.

Choose reflection-invariant collar grids, grains and centered dilations as in Experiment 1. Fix an incident direction perpendicular to the $x_1$ axis. Its physical fields are exactly even by uniqueness, for every stage. The same form convergence holds on the even test spaces by averaging recovery tests with their reflection. On the entire prescribed interval the limiting homogeneous truncated outgoing problem is invertible in the even sector: its exterior has outgoing uniqueness and its sealed interior has no even eigenfrequency there. The standard normalized compactness and Gårding argument now gives uniform frequency convergence of the single prescribed incident column, uniformly in observation, including through $k_*$. It also gives uniformity over all unit incident directions fixed by that reflection. Each finite array can still be made a singleton generator for a prescribed one-wave test by the infinitesimal dilation avoiding the known discrete exterior-wall exceptions and by its diverging material Dirichlet gap. The dilation commutes with reflection. The filled limit and inradius discrepancy are unchanged. Full-angular kernel convergence on the same interval remains impossible by Experiment 2.

**What worked.** Exact symmetry eliminates coupling of the fixed travelling plane to the entire resonant odd sector. **Where it stops.** This neither asserts that an arbitrary prescribed incident wave couples to every sealed eigenmode nor gives a universal fixed-column obstruction for arbitrary $D$.

## Experiment 4. A prescribed plane can also exhibit a definite spike

Take $D$ to be the three-dimensional unit ball. At its first sealed Dirichlet frequency $k_*=\pi$, set $z=-1$ in Experiment 2. Then
$$
              {\rm dist}(-1,\sigma(S_D(\pi)))=\frac{2}{\sqrt{\pi^2+1}} .
$$
Indeed the degree-$\ell$ phase is $-h_\ell^{(2)}(\pi)/h_\ell^{(1)}(\pi)$, at distance $2|y_\ell|/\sqrt{j_\ell^2+y_\ell^2}$ from $-1$. At $\pi$ one has $j_0=0$, $j_1/y_1=\pi$, and $|j_2/y_2|=3\pi/(\pi^2-3)<\pi$. At every $\ell\ge3$, $|j_\ell|\le1$ from the Legendre integral and $|y_\ell|\ge |y_3|=(6\pi^2-15)/\pi^4>1/\pi$. For the latter inequality note $y_2,y_3<0$, $|y_3|>|y_2|$, and use the increasing recurrence coefficient $(2\ell+1)/\pi>2$ for $\ell\ge3$. The same formula covers the essential point $1$ by its distance two. Hence the operator-norm discrepancy in any neighborhood of $\pi$ has limiting lower bound greater than $0.60$, even along the pointwise-convergent sequence.

Fix any desired incident direction $d_0$. At the frequencies $k_j\to\pi$ selected in Experiment 2, the Hilbert–Schmidt norm of the smooth far-field kernel discrepancy is bounded below by a positive constant, since the operator norm of the scattering matrix difference is. Fubini then supplies a direction $d_j$ whose observed column has $L^2$ angular discrepancy at least another fixed positive constant. Rotate each entire $A_j$ so $d_j$ is mapped to $d_0$. The ball's full kernel is rotation invariant, each actual far field is rotation covariant, and the angularly uniform pointwise convergence, wall Hausdorff limit and Mosco limit all persist. The column of the *same prescribed plane* now has a fixed discrepancy at those $k_j$. To keep singleton fibers at any specified measurement frequency with that same $d_0$, apply a further arbitrarily small centered dilation using the discrete-frequency and material-gap test. For each individual stage choose the dilation small enough to preserve its strict column discrepancy and change its full kernels by less than $1/j$ throughout $[1/j,j]$ (ordinary fixed-body uniform continuity on that stage compact). The existence theorem in Experiment 3 was for a different symmetric reference and a deliberately dark incident sector.

**What worked.** The reference ball lets a maximizing incident direction be moved to a prescribed one without altering the limiting datum or geometric limit. **Where it stops.** This uses the freedom to choose the approximating solids. It does not require that every wall-converging sequence must exhibit a spike for the same incoming plane.
