# The fluid in the reference disk

## A. Verdict

Two paper arguments sharpen the [planar bounds](349-component-covers.md). One uses a thin added layer at the measured frequency. The other counts the exceptional windows on an octave using the inner fluid. Lean checks the disjoint-window selection implication.

## B. Exact statements

In the plane fix a nonempty compact sound-soft solid $D\Subset B_R(o)$ equal to the closure of its interior, with connected exterior and one-sided $C^{1,\mathrm{Dini}}$ walls. Let $k>0$ and measure a plane wave of unit amplitude, with the full complex far field. Scale lengths by $k$ about $o$, taking $A=kR$ and enlarging the scaled disk to radius 1 if necessary. Denote its fluid by $S$. Write $\mathcal P(\lambda)$ for the largest number of disjoint open subsets of $S$ whose first Dirichlet eigenvalues are strictly below $\lambda$. The [angular test](../../finite-list/fluid_cutoff.tex) passes for some order at most

$$
 M=C\min\left(A^2,\inf_{0<\eta\le1}\frac A\eta(1+\mathcal P(1+\eta))\right)
 \le CA(1+|S|).
$$

Constants are absolute and may increase. Every rival has scaled radius at most $CM$. For $p$ distinct incident directions and $L_p$ simultaneous matches, $p\log_2 L_p\le CM^2$. The test and constants are uniform over directions, separation of wall components, clearance to the circle and proximity to resonances.

For a fixed reference over $K\le k\le 2K$, $B=KR\ge1$, let $S_0$ be the Dirichlet Laplacian of the physical fluid $B_R(o)\setminus D$. Fix $0<\rho<1/2$ and $N_0\ge C_\rho B$. The [spectral transfer theorem](../../finite-list/fluid_spectrum.tex) gives a single finite set of auxiliary frequencies $\Lambda$ such that, for every integer $N\ge N_0$, the preceding conclusion holds with $M=N$ outside windows of half-width $64K(CB/N)^N$ about these frequencies. Each $s\in\Lambda$ can be assigned a distinct eigenvalue index of $S_0$ in $[(1-\rho)K^2,(4+\rho)K^2]$ with energy distance at most $LK^2 B/N_0$ from $s^2$. A failure at $N$ itself forces distance at most $LK^2B/N$ from $k^2$ to that spectrum.

Given $\epsilon>0$, raising the starting constant depending on $\rho,\epsilon$ gives

$$
 |\Lambda|\le\min\{(1+\epsilon)B^2,\ (2+\epsilon)K^2 |B_R(o)\setminus D|/\pi\}.
$$

## C. Proof map

1. Use the [original angular construction](../../finite-list/one_wave_native.tex) with a reporting circle only $h=c_0\eta$ outside the reference circle. The modified solution vanishes on that outer circle and has forcing $g$ supported in the added layer. Its normal trace has zero moments through $N$. The previously proved flux bound is used only to control the retained low modes.
2. On every sign domain of a real quadrature, the zero extension of the absolute value is a subsolution for $-\Delta+1$. A positive comparison in the full disk gains $\sqrt h$ on forcing supported in the layer. A sign domain with norm greater than $\sqrt h$ times its forcing norm can be cut back into the original fluid with Rayleigh quotient below $1+\eta$. All other domains together contribute at most $C\sqrt{h/A}\|g\|_2$ in the normalized angular norm.
3. Planar noncrossing bounds cyclic switches of the active part by $P=2\mathcal P(1+\eta)$. The [Fourier block lemma](../../finite-list/fourier_blocks.tex) controls a block of order $N$ consecutive coefficients at height $jN$ by $C(C(j+1))^P$ times the inactive norm. A sign multiplier built from positive dyadic Fejér kernels tolerates arbitrarily close switches. Exponential damping from the regular Bessel replacement absorbs the high forcing when $Nh/A\ge C(1+P)$. The [enclosure theorem](../../finite-list/one_wave_enclosure.tex) then gives radius and count.
4. For spectral transfer use the [auxiliary-domain quasimode](../../finite-list/one_wave_frequency.tex) and project it into its spectral window. Take disjoint windows by greedy selection. On every selected span the exterior mass norm is $O(w)$ with $w=B/N_0$. A one-dimensional inequality on angular norms bounds the trace on the reference circle by $O(w)$ even when the gap to the obstacle shrinks.
5. Green's identity gives an injective projection of each such span to a slightly enlarged energy interval for the inner fluid. Apply this to every connected component of every subcollection of potential assignment intervals. Hall's condition follows, including repeated eigenvalues. Counting by square bracketing and a Fourier integral yields the two cardinality bounds.

## D. Checks

Independent derivations and adversarial reviews treated the sign-domain truncation, the $L^2$ derivative estimate, cancellation of the layer and angular weights, high-order Bessel ratios, multiple spectral centers, nearly touching walls, and the loss in passing from one vector to a span. Cases checked include annular resonances, all switches in a short arc, repeated roots in polynomial division, band endpoints, and an empty family of qualifying windows. The [Lean module](../../verification/lean/FiniteSpectralPacking.lean) verifies only the finite selection from a bound on disjoint windows. The separate spectral assignments, PDE estimates and concentration arguments are not formalized.

## E. Limits and countertests

- Estimating moments separately incurs a block-length loss. The block theorem avoids it. The Chebyshev construction in that note proves exponential dependence on the number of cyclic sign changes is necessary for the given block width. This is an example for signed measures, without a corresponding physical scattering claim.
- A concentric annulus with inner radius $a$ and width $w$ has radial first eigenvalue between $(\pi/w)^2-1/(4a^2)$ and $(\pi/w)^2-1/(4(a+w)^2)$ by conjugating by $\sqrt r$. At large radius, adding a layer of thickness $h$ to an annulus with width $\pi-h/2$ can move many angular modes below one. Domain enlargement alone gives no uniform estimate at $\eta=0$.
- The assignment to the reference spectrum has algebraic accuracy. Replacing the centers by the reference eigenfrequencies at exponentially small tolerance is unjustified.

## F. Consequences

For bounded scaled fluid area the cutoff is linear at all frequencies and the log-list bound is quadratic. If the inner spectral band has low rank, at most that many auxiliary centers are needed. The dependence on one disk's fluid is useful even though rivals may lie far beyond that disk. No priority claim is made.

## G. Remaining uncertainty

A small obstacle inside a much larger disk can leave order $A^2$ disjoint low-energy subdomains. The new angular estimate then falls back on the earlier quadratic cutoff. The worst-case upper bound on the logarithm of the one-reference list is still quartic.

## H. Direction

The following refinement charges only sign domains contributing at the reporting circle. The next question is whether the lengths or locations of the contributing arcs can improve the worst case. The proof supplies no lower bound on arc length.

## Addendum on the Robin test at the measured energy

The [Robin cutoff](../../finite-list/robin_cutoff.tex) gives a second all-frequency estimate in the same setting. On the scaled fluid $S$ put

$$
 Q_\beta(w)=\int_S(|\nabla w|^2-|w|^2)+\beta\int_{\partial B_A}|w|^2.
$$

Take real $H^1(B_A)$ tests vanishing almost everywhere in the solid. Let $\mathcal R^\partial_\beta(1)$ count the largest collection of continuous nonnegative tests with disjoint positivity sets, strictly negative $Q_\beta$, and positive trace on an open rim arc for each test. Require each interior positivity set to be connected with first Dirichlet eigenvalue strictly above one. For absolute $b,h_0>0$ the cutoff is at most

$$
 C\min\left(A^2,\inf_{0<h\le h_0}\frac Ah
 \big(1+\mathcal R^\partial_{b/h}(1)\big)\right).
$$

One may replace this packing by the mixed eigenvalue count strictly below one, with Dirichlet wall and positive Robin parameter $b/h$ at the outer circle. Disjoint tests have zero cross terms both in the volume and on the rim. In particular, a bounded count at $b/h_0$ yields a linear cutoff.

Localize the positive comparison to the thin layer. A sign domain with large outer normal trace relative to its forcing must spend energy in the shell. Subtracting that energy leaves negative Robin form in the original fluid, even at the measured energy. Restrict to one component with negative form. If it had zero rim trace, testing the homogeneous equation there would give zero energy shift. Its positive solution gives the ground-state identity. Equality at Dirichlet ground energy one would force a Dirichlet ground state proportional to the solution, which has positive rim trace. Thus each charged component meets the extra packing conditions.

An independent review checked localization of the trace, disjoint extensions, the strict ground energy and the thin-tube limit. An array of order $A$ round rooms at Dirichlet energy $1+1/A$ connected by thin tubes to a collar of width $1/A$ has a linear Robin estimate while the optimized Dirichlet packing estimate above is of quadratic order. Conversely a concentric annulus of width $\pi-1/A$ has zero Dirichlet packing at one but a quadratic optimized Robin expression. These are comparisons of the upper-bound expressions. Neither supplies a scattering lower bound. The Robin argument is a paper proof.
