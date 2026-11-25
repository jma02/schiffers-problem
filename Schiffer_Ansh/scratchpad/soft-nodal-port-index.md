# A single real quadrature of one column can fill an arbitrarily large spectral index

Let \(\Omega\) be a bounded simply connected planar test domain with \(k^2\) off its Dirichlet spectrum, and assume every candidate lies strictly inside. A disk, rectangle or suitably rounded rectangle will do. On the rim, write \(f=v|_{\partial\Omega}\), \(g=\partial_\nu v\), where \(v=\Re(cU)\) for a fixed unit complex scalar and the one measured traveling wave. A *port* is a maximal open rim arc of strict fixed sign of \(f\). This experiment assumes finitely many alternating ports and transverse crossings where needed for perturbative examples.

## 1. The port partition and the index

Under an equal-data hypothesis, let \(G\) denote the unbounded common physical exterior, and \(H=\mathbb R^2\setminus G\) the filled union. In \(G\cap\Omega\), each sign domain visiting the rim defines a block \(I\) of ports. Its restriction \(v_I\) is \(v\) on that domain and zero elsewhere in \(\Omega\). It belongs to \(H^1(\Omega)\): truncate away from zero on the selected domain and pass to the limit in energy. Its trace is \(f_I=f\mathbf1_{S_I}\), where \(S_I\) is the union of its ports. Green's formula tested with its own restriction gives \(Q(v_I,v_I)=\int_{S_I}fg\), and distinct blocks are orthogonal by disjoint supports. One can justify testing on the irregular common exterior directly using these same truncations in the physical exterior of either candidate, passing to the limit; interior edges of each truncation have zero test trace. Here \(Q(v,w)=\int_\Omega(\nabla v\cdot\nabla w-k^2vw)\).

Let \(P f_I\) be the free interior Dirichlet Helmholtz solution on \(\Omega\). For \(w_I=v_I-Pf_I\in H^1_0(\Omega)\), the real Gram matrix is

\[
 C_{IJ}=\delta_{IJ}\int_{S_I} f g-\langle f_I,\Lambda_\Omega f_J\rangle .
\]

All these vectors are \(Q\)-orthogonal to \(H^1_0(\operatorname{int}H)\): the first terms vanish there and the second are regular Helmholtz solutions. Thus \(n_-(C)+N_\le(\operatorname{int}H)\le N_<(\Omega)\), by the same nonpositive-space min–max argument as [the unsplit matrix](one-column-probe-index.md). A true discrepancy provides two independent real Dirichlet states on a connected hidden subdomain at \(k^2\), plus its simple ground state strictly below. Consequently \(n_-(C)\ge N_<(\Omega)-2\) excludes every unequal candidate under the enclosure assumption.

If a rival protrudes beyond a specified candidate \(K\), one discrepancy lies entirely in \(\operatorname{int}H\setminus\bar K\), so the required hidden budget strengthens to \(N_\le(K)+3\). If both candidates protrude beyond one another and the common exterior is connected, the two private regions lie on opposite sides of their two solid boundaries and are disjoint. Each has a nonempty connected discrepancy component carrying its own three-state lower bound, so \(N_\le(\operatorname{int}H)\ge6\). A residual budget at most five therefore forces such candidates to be nested under the joint-exterior hypothesis. This hypothesis holds for every two convex planar solids: intersecting convex solids have star-shaped union, and separated convex solids leave a connected complement. In this class, equal prescribed areas prevent a strict nesting.

In cyclic order the port partition is monochromatic and noncrossing, by disjoint embedded connecting trees in the open sign domains. If there are \(2m\) alternating ports and \(d\) blocks then \(d\ge m+1\). Indeed take noncrossing chord trees joining the terminals of each block. Their \(2m-d\) chords divide the disk into \(2m-d+1\) faces, each containing at least one rim edge since the chord forest has no cycle. The number of rim edges of each face is even: traveling along a chord preserves the sign and traveling over one rim edge flips it. Hence \(2m\ge2(2m-d+1)\).

More than this abstract partition can be obtained from the datum. Start on a port and continue the real-analytic exterior germ of \(U\) along paths in \(\Omega\) on which the chosen real part has the same strict sign throughout. Such a path cannot first enter a candidate solid or leave \(G\), since its approached frontier has zero total-field trace. Conversely every interior path in an actual rim-touching sign domain admits precisely that continuation. Thus the actual partition is intrinsic to the exterior germ. Finitely many certified paths can force a partition without an exhaustive continuation. If only rim samples and no such paths are used, the minimum over compatible partitions is a valid lower bound for its inertia.

For the unrestricted topology-only minimum one need only test the Catalan number of noncrossing partitions of the \(m\) positive terminals. Fix such a partition and draw its noncrossing chord trees. Merge all negative terminals in each remaining face into one negative block, using disjoint interior connections in each face. This coarsens any compatible negative partition, as compatible connections cannot cross a positive tree. Each face meets at least one negative terminal and the resulting joint partition has exactly \(m+1\) blocks. Merging corresponds to linear compression of the measured Gram matrix, so it cannot increase its negative index. The [disk screening script](soft-nodal-port-scan.py) also enumerates all joint partitions for small tests. For the free plane quadrature \(\cos x\), its non-certified numerical minimum over 55 eight-port partitions was two at \(kR=6.4\), despite three negatives for the geometrically connected partition, and three at \(kR=7.05\). These numerical counts do not enter the proofs.

## 2. Adding phases

The uncut other quadrature \(z=\Im(cU)\), extended by zero through \(H\), can be included with no unknown mixed volume integrals. Green's identity for this uncut solution tested by \(v_I\) gives \(Q(v_I,z)=\int_{S_I} f\partial_\nu z\). Subtract the free lifts as before.

If both phases are split, an individual mixed entry \(Q(v_I,z_J)\) involves their common interior and is not given by that diagonal rim formula. Exact entries can be obtained by integrating over the sign domains accessible from the measured germ. Summing over all boundary blocks of one phase need not reproduce its full uncut field when it has bounded internal sign domains. One can add those internal blocks separately, or retain the uncut field itself. Locally regular nodal interface terms have a known sign: outward normal differentiation of a positive sign domain is nonpositive, and the sign reverses for a negative one. This alone supplies no fixed magnitude for each mixed entry.

## 3. Exact diagonalization on a long rectangle

Let \(\Omega=(0,M\pi/k)\times(-b,b)\), \(M\ge2\) an integer, and \(\pi/2<kb<\pi\). Use \(U=e^{ikx}\) and just \(v=\cos(kx)\). Initially there is no obstacle. There are \(M\) nodal lines at \(x_j=(j+1/2)\pi/k\), \(j=0,\ldots,M-1\). All \(M+1\) sign slabs reach the rim, giving the minimal noncrossing count from \(2M\) ports. Linear combinations of their restrictions have arbitrary distributional line-source weights at these cuts: the derivative jump is \((a_{j+1}-a_j)v'(x_j)\) for independently chosen slab amplitudes \(a_0,\ldots,a_M\), and every \(v'(x_j)\ne0\). Subtracting free boundary lifts yields the Dirichlet resolvent applied to these arbitrary real weighted line measures (with immaterial common sign).

The longitudinal Dirichlet eigenfunctions are proportional to \(\sin(nkx/M)\). For a ridge source with that longitudinal dependency and constant transverse profile, put \(u=n/M\). Its real resolvent pairing in the transverse coordinate is

\[
 S(u)=
 \begin{cases}
 \displaystyle\frac{2b}{k^2(1-u^2)}\left[\frac{\tan(kb\sqrt{1-u^2})}{kb\sqrt{1-u^2}}-1\right],&0\le u<1,\\[5pt]
 \displaystyle\frac{2b}{k^2(u^2-1)}\left[1-\frac{\tanh(kb\sqrt{u^2-1})}{kb\sqrt{u^2-1}}\right],&u>1 .
 \end{cases}
\]

This follows by solving the one-dimensional Dirichlet equation on \((-b,b)\) with unit right hand side and integrating its solution. At \(u=1\) use the continuous zero-potential limit.

For \(1\le n<M\), choose line weights \(\sin(n\pi(j+1/2)/M)\). The discrete sine orthogonality at these midpoints makes their only nonzero longitudinal expansion coefficients those with frequencies \(k|2r+u|\), \(r\in\mathbb Z\); all have the same squared coefficient. Distinct such \(n\) use disjoint alias classes. For a negative Dirichlet mode necessarily \(kb\sqrt{1-u^2}>\pi/2\) and \(n<M\), since the second transverse eigenvalue exceeds \(k^2\). Thus \(S(u)<-2b/[k^2(1-u^2)]\). Every other alias \(z=|2r+u|>1\) has \(0<S(z)<2b/[k^2(z^2-1)]\). The strict comparisons together with

\[
 \sum_{r\in\mathbb Z}\frac1{(2r+u)^2-1}=0
\]

make the total resolvent pairing strictly negative for this weight. The last sum telescopes after writing one term as half the difference of the inverse consecutive odd-shifted arguments. The line measures belong to \(H^{-1}\) by the trace theorem. Their spectral energy series converges, also seen from the summable alias tail. Each negative Dirichlet mode thus produces its own orthogonal strictly negative direction in the single-phase matrix. The ambient index bounds the opposite inequality. Therefore

\[
 n_-(C)=N_<(\Omega).
\]

At \(kb=2\pi/3\) the number is \(\lfloor\sqrt7 M/4\rfloor\), with nonresonance because the threshold is irrational. It becomes arbitrarily large. In contrast, at \(kb<\pi/2\) the same incidence and same port count can give no negative direction at all, since the entire disk-like room now has positive quadratic form.

## 4. Nonempty physical examples and rounded corners

Place any fixed finite set of small sound-soft disks strictly inside the rectangle and away from the vertical connector segments \(x=j\pi/k\) for \(1\le j<M\). Let their radii tend to zero. The actual totals converge to the free plane in \(C^2\) on the rim collar and on those finitely many connector segments. For completeness, truncate the physical problem on a larger fixed circle with exact radiation operator. The zero-extended Dirichlet spaces converge to the free truncated space as each finite limiting point has zero \(H^1\) capacity. Logarithmic cutoffs provide recovery of smooth test functions. Uniform energy boundedness follows by the Gårding inequality and compactness: a normalized sequence for a failed bound would converge to a homogeneous free outgoing solution, hence zero, and then strongly in energy by the inequality. Passing the fixed incident forcing gives the free total in the limit; interior estimates give the stated convergence away from the points. Outside a fixed larger circle, the outgoing representation bounds the difference uniformly by vanishing collar Cauchy norms. In particular for sufficiently small radii every candidate for such data is confined to the test rectangle, since the total does not vanish anywhere outside.

Each original simple top/bottom port endpoint persists, and no further rim zeros arise. The real field has the required strict sign along every connector segment, which joins its top and bottom ports. An intervening opposite-sign connector separates any two nonadjacent slabs, so this same partition is certified for all candidates. End slabs attach along the nonzero vertical end faces. Their cut traces converge in \(H^{1/2}(\partial\Omega)\): near each transverse zero the relevant trace is a signed positive part of a \(C^1\)-converging function, which converges in \(H^1\) by dominated convergence of its tangential derivatives. Accordingly their entire boundary matrices converge. Strict negative definiteness on the exhibited finite subspace survives, and the full index is still attained for actual nonempty physical obstacles. The smallness threshold may depend on the rectangle and the finite disk placement.

If a smooth test boundary is required, exhaust the rectangle from inside by smooth corner roundings identical to the rectangle near all cut lines. Strong Dirichlet resolvent convergence off the spectrum and convergence of the low Dirichlet eigenvalues follow by zero extension and nested-domain energy approximation. The finitely many fixed line sources converge in the same Dirichlet energy pairing (or test the uniformly bounded solutions against each fixed \(H^{-1}\) source). The strict negative subspace and spectral count thus persist for a fixed sufficiently small rounding, after which the physical small-disk perturbation applies.

**What worked.** Signed differences of adjacent port pieces create independent real line probes out of a single fixed phase. The sampled longitudinal sine modes separate into orthogonal classes, and the transverse positive modes cannot offset any of the negative ones. **Where it stops.** Port count alone does not determine the index. The rectangular construction proves unbounded physical negative rank and a full-index exclusion test; it does not claim the small disk examples require the port argument for uniqueness.
