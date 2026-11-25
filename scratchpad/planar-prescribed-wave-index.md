# Planar spectral and area bounds for prescribed soft waves

Fix $m$ distinct incident directions and $k>0$. Measurements are the full complex far fields of the $m$ traveling plane waves. Suppose two distinct admissible planar sound-soft obstacles have equal measurements. Let $G$ be their unbounded common exterior. After interchanging the indices, choose a nonempty connected component $C$ of $E_1\setminus\overline G$. Write $v=\pi j_{0,1}^2/k^2$, the area of the disk with ground-state eigenvalue $k^2$. Counts below include multiplicities.

There is an integer $s$, computable from the prescribed directions and their common measured columns, with the following properties. Put $h=2m-s$. Then
\[
 N_{<}(C,k^2)\ge\lfloor h/2\rfloor,\qquad
 N_{=}(C,k^2)\ge h,\qquad
 |C|> (1+\lfloor h/2\rfloor)v .
\]
For every bounded connected open strict enclosure $O$ of both closed obstacles and their filled union (leaving a spare open ball),
\[
 N_{<}(O,k^2)\ge
 2m+\lfloor(2m-s)/2\rfloor+\lfloor s/2\rfloor
 =3m-\mathbf 1_{s\ {\rm odd}},\qquad |O|>(m+1)v .
\]
Here $s=0$ whenever no two incidences are antipodal. It also vanishes for **any two distinct directions**, even opposite ones. In particular any prescribed pair identifies two soft obstacles whose closures lie in the open disk $B_R$ if $kR\le j_{0,2}=5.520078\ldots$. Entering the second radial mode is the first place the planar count permits that pair to agree. All these statements allow irregular comparison chambers and holes.

## Rank and the part determined directly by the measurements

For complex coefficients $c_j$, let $I_c=\sum c_j e^{ik d_j\cdot x}$ and let $A_c$ be the same combination of measured complex columns. The real space
\[
 T=\{c\in\mathbb C^m:\ \Re I_c\equiv0,\ A_c\equiv0\}
\]
has dimension $s$. The first condition is a finite real linear system after grouping frequencies $d,-d$. The second is determined by the Gram matrix of the measured columns. Equivalently take its real and imaginary parts on that real coefficient subspace.

By Rellich and continuation, the physical totals $U_{1j}$ and $U_{2j}$ agree on $G$. On $C$ each $U_{1j}$ is a Dirichlet eigenfunction. It has zero continuous trace on the entire boundary by its own wall condition and the matching trace from $G$. Its real and imaginary signed truncations away from zero are compactly supported in $C$ and converge in $H^1$. This verifies membership in $H^1_0(C)$. [Comparison geometry and traces](angular-obstruction.md)

The map $c\mapsto\Re\sum c_j U_{1j}|_C$ has kernel $T$. In fact a vanishing real combination continues to the whole connected exterior. Its real incident part tends uniformly to zero at infinity and so vanishes identically by averaging the squared modulus of its finite exponential sum on large balls. The scattered combination is then purely imaginary and outgoing, hence zero. Conversely a vector in $T$ has zero scattered combination by Rellich and its total is $I_c$. Thus $h$ independent real eigenfunctions live on $C$. Also $-iI_c$ for $c\in T$ vanishes on **both** true walls. Restriction to any open set preserves independence of these $s$ real entire solutions by analytic continuation and independence of distinct oriented exponentials. In particular each connected material component $P\subset D_1$ supports $s$ independent Dirichlet eigenfunctions. This is the split of the real rank between two disjoint regions used in the earlier enclosure argument. [Rank argument, §4](../Schiffer_Ansh/scratchpad/reversed-column.md)

With no paired directions the incident condition alone gives $T=0$. With just one antipodal pair a surviving standing wave is constant on every line perpendicular to its axis. Its vanishing on the wall of a bounded open component forces it to vanish throughout that component by following such lines to the wall. This also works if all the paired axes are parallel and other measured directions are unpaired.

## A planar eigenspace forces lower eigenvalues

Let $H$ be a $b$-dimensional real space of Dirichlet eigenfunctions at $k^2$ on a connected bounded planar open set $V$, with continuous zero boundary values as in the applications above. For $b\ge2$ put $q=\lfloor b/2\rfloor$. At a fixed interior point the regular Fourier–Bessel expansion has one constant-mode coefficient and two real coefficients at each positive angular order. Setting the coefficients of angular orders $0,\ldots,q-1$ to zero costs at most $2q-1<b$ real conditions. A surviving nonzero $f\in H$ therefore has a zero of some finite order $p\ge q$. Its first nonzero homogeneous term is harmonic. A sufficiently small punctured neighborhood has $2p$ alternating sign sectors.

These sectors visit at least $p+1$ distinct nodal domains even when $V$ has holes. Mark a point in each sector, join the marks belonging to each global sign domain by an embedded finite tree inside that domain, and join the central zero to each mark by disjoint spokes staying in their separate sectors. Stop each spoke at its first intersection with its own tree. The trees miss the center and can be contracted separately. This gives a connected planar bipartite multigraph with one center, $a$ sign-domain vertices and $2p$ edges in alternating cyclic sign order at the center. A two-edge face between parallel edges would have consecutive spokes of the same sign. A face consisting of one bridge traversed twice would require the center to have degree one. Thus all face lengths are at least four, and Euler's formula gives $2p\le 2(a+1)-4$. Only the local expansion at the interior zero enters this count. [Interior sector argument](../Schiffer_Ansh/scratchpad/soft-planar-vortex-mode-count.md)

There are at most $N_<(V,k^2)+1$ nodal domains of $f$. Each disjoint nodal restriction has zero trace by truncation and has Rayleigh quotient $k^2$. If there were more, a nonzero combination omitting one open sign domain could be chosen orthogonal to all lower eigenfunctions. Spectral decomposition would make it a $k^2$ eigenfunction vanishing on that open set, contradicting continuation. Moreover each sign domain has area at least $v$ by Faber–Krahn. This proves $N_<\ge\lfloor b/2\rfloor$ and $|V|\ge (1+\lfloor b/2\rfloor)v$. For $b\ge2$ the area inequality is strict. Equality would force every sign domain of this $f$ to be a disk up to null sets, by the equality case of Faber–Krahn. Each such open domain then has the corresponding closed disk as its closure. The disks have disjoint interiors. On any regular interior nodal subarc close to the chosen zero, the closures of two opposite sign domains share the subarc, which is impossible for these disks. For $b=1$ the nonstrict inequalities follow directly from the Rayleigh quotient and Faber–Krahn.

Apply the result on $C$ with $b=h$. If $s>0$, apply it also on one material component $P\subset D_1$ with $b=s$. Extending the lower modes and the indicated modes at $k^2$ by zero gives a subspace of $H^1_0(O)$ with Rayleigh quotient at most $k^2$. The supports in $C$ and $P$ are disjoint up to their boundaries, and all these extensions vanish on the spare ball. Orthogonal projection to the strictly lower modes of $O$ is injective there, since a vector in its kernel would be an enclosure eigenfunction vanishing on an open ball. Adding the area bounds gives $m+1$ disk areas when $s=0$ or $s$ is odd and at least $m+2$ when $s>0$ is even. The spare ball gives the strict enclosure inequality. For the two-wave disk claim $N_<(B_R,k^2)\le5$ through $kR=j_{0,2}$ by the disk eigenvalues. The endpoint here uses strict enclosure. [Bessel zeros](https://dlmf.nist.gov/10.21)

## A test within a single proposed obstacle

If the common exterior $E_1\cap E_2$ is connected, $C\subset D_2$. If $s=0$, this already gives $|D_2|>(m+1)v$. When $s>0$ and $D_1\cap D_2$ has nonempty interior, take a component $P$ of this intersection in place of the material component above. Every standing solution $-iI_c$ has a continuous zero trace on all of $\partial P\subset\partial D_1\cup\partial D_2$, so the same truncation and area argument gives $|D_2|>(m+1)v$ in this case as well. In particular two strictly nested planar obstacles cannot have the prescribed equal columns if the larger area is at most $(m+1)v$, irrespective of diameter. For a plane-wave list without antipodes a nested collision forces the same area bound on the *shell alone* when it is connected. Its sign domains belong to a single real linear combination of the measured physical fields.

The count is a necessary condition on a fixed prescribed experiment. At one wave it allows $k^2$ to be the first repeated eigenvalue of a large chamber. Determining whether the two phases at that eigenvalue can both continue to the prescribed traveling wave plus outgoing scattering remains the single-wave issue.

## A uniform volume gap for each discrepancy

Write \(v_n(k)\) for the volume of a ball with first Dirichlet
eigenvalue \(k^2\). For each \(n\ge2,\ell\ge1\) there is
\(\eta_{n,\ell}>0\) with the following property. Let \(V\) be a bounded
open set with \(\lambda_{\ell+1}(V)\le k^2\). Suppose \(V\) contains
\(\ell\) disjoint open subsets \(V_i\) with
\(\lambda_1(V_i)\le k^2\). Then
\[
 |V|\ \ge\ (\ell+\eta_{n,\ell})v_n(k).
\]
Only the dimension and the integer \(\ell\) enter the margin.

Scale to \(k=1\). Otherwise a sequence \(V^{(j)}\) would approach the
lower volume \(\ell v_n(1)\) from the Faber–Krahn inequality.
Every one of its \(\ell\) disjoint subsets would have volume tending
to \(v_n(1)\) and first eigenvalue tending to one. Quantitative
Faber–Krahn gives balls \(B_i^{(j)}\) of the same subset volumes
with \(|B_i^{(j)}\triangle V_i^{(j)}|\to0\). Thus the full set
differs in measure by \(o(1)\) from their union, their radii approach
the common first-resonant radius, and their pairwise overlap volumes
tend to zero. [Brasco, De Philippis and Velichkov](https://arxiv.org/abs/1306.0392)

For completeness the centers can drift arbitrarily far apart.
After passing to a subsequence, split the finite family into clusters
of bounded relative displacements with the distances between clusters
tending to infinity. Recenter each cluster about its first center
and take limits of all its relative displacements. Its limiting open
balls have disjoint interiors. Select \(\ell+1\) orthonormal real
Dirichlet modes of \(V^{(j)}\) with eigenvalues at most one and extend
them by zero. These extensions are uniformly bounded in \(H^1\).
On each cluster, extract their local strong \(L^2\) and weak \(H^1\)
limits after translation, simultaneously for all modes and clusters.
Their mass on the symmetric difference is uniformly \(o(1)\), by
Hölder and the \(H^1\) embedding into some \(L^p\), \(p>2\).
The finitely many fixed-radius cluster windows cover all the balls for
large \(j\). The limiting vectors thus preserve their full joint Gram
matrix across the direct sum of clusters. Each is supported on the
corresponding unions of closed limit balls. In the plane the small-mass bound uses the global embedding \(H^1(\mathbb R^2)\hookrightarrow L^4(\mathbb R^2)\), with a translation-independent constant. On each ball the Sobolev
trace is zero: off its finitely many possible contact points the field
is zero on its outside locally, and those points have zero surface
measure. Each vector restricts to a Dirichlet function on each ball.

Lower semicontinuity of energy on the eventually disjoint cluster
windows gives energy at most the squared norm for every linear
combination of these \(\ell+1\) limit vectors. But the direct sum of
\(\ell\) first-resonant balls has only \(\ell\) eigenvalues at or
below one. The min–max principle gives the contradiction.

For one incident plane wave in **any** dimension, each connected
discrepancy has \(\lambda_3\le k^2\). A nonzero real physical phase
is orthogonal to the positive ground state and has at least two sign
domains. Each supports the phase restricted to it with Rayleigh
quotient \(k^2\). Taking \(\ell=2\) gives a necessary volume of
at least \((2+\eta_{n,2})v_n(k)\), independent of shape and size.
For a planar discrepancy carrying \(h\ge2\) independent physical
real modes, set \(q=\lfloor h/2\rfloor\). The interior-zero
argument gives a phase with at least \(q+1\) sign domains and
at least \(h+q\ge q+2\) chamber modes of energy at most \(k^2\).
Use \(\ell=q+1\) to get a uniform gain over the \(q+1\) disk
volumes even with arbitrary holes and rough chamber frontiers.
The ball limit argument gives an existence constant and no numerical value for it.
