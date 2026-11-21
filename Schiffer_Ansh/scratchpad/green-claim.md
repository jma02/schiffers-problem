# What one Green-function column determines

Fix a wave number \(k>0\), an incident direction \(d\), and two sound-soft obstacles with connected exteriors \(E_1,E_2\). Let \(G\) denote the unbounded component of \(E_1\cap E_2\). Equality of the full plane-wave far fields gives equality of the total fields in \(G\). The calculations below examine whether one can pass from that equality to equality of the outgoing point-source Green functions. The explicit kernel and inverse-distance calculations are in three dimensions.

## 1. A directional asymptotic and the missing Rellich hypothesis

Write \(\Phi(x,z)=e^{ik|x-z|}/(4\pi |x-z|)\). Symmetry of the outgoing Dirichlet Green function and its source-at-infinity expansion give, for each fixed \(x\in G\),
\[
G_j(x,r\omega)=\frac{e^{ikr}}{4\pi r}u_j(x,-\omega)+O(r^{-2}).
\]
The coefficient of \(G_1-G_2\) therefore vanishes at \(\omega=-d\). Rellich's theorem in the source variable requires zero radiation in every observation direction (or on an open patch, by angular analyticity). The \(x\)-variable Rellich theorem has already identified \(u_1=u_2\) on \(G\). It supplies no new directions in the displayed formula. In Ramm's 2016 proof the estimate for bounded \(x\) and remote source is used in Lemma 4, equations (9)–(10), before moving a finite pole to the wall. The 2024 proof makes the same inference from (2.2) and (2.3) to (2.4). [Ramm 2016, Lemma 4](https://math.k-state.edu/~ramm/papers/661j.pdf#page=4) · [Ramm 2024, pp. 265–266](https://www.technoskypub.com/journals/acm-2024-070305/)

An explicit test uses \(v(y)=a\cdot\nabla_y\Phi(y,0)\), where \(a\ne0\) and \(a\perp d\). The kernel \(v(x)v(y)\) is symmetric, outgoing in both variables, and solves the homogeneous Helmholtz equation outside a ball in each variable. Its coefficient at \(\omega=-d\) is zero for every \(x\). On every translated ray \(y=-rd+\eta\) with fixed \(\eta\) it is \(O_x(r^{-2})\), even though it is nonzero elsewhere. This tests precisely the far-field inference. The construction makes no claim that this rank-one kernel comes from a pair of obstacles.

**What worked.** The one plane wave identifies one directional far-field coefficient of the entire Green-function difference for every receiver. If full equality at finite source points approaching an exposed boundary point were established independently, the Green-function singularity there would distinguish the obstacles.

**What went wrong.** Fixed translated rays yield the same leading coefficient. Rellich in the source variable cannot turn these bounds into equality for one finite pole.

## 2. The layer-potential jump equals the discrepancy field

For a smooth strictly nested pair \(D_1\Subset D_2\) with connected shell, suppose the exterior field of \(D_1\) vanishes also on \(\Gamma_2=\partial D_2\). Put \(C=D_2\setminus\overline D_1\), write \(\Gamma_1=\partial D_1\), and let \(q_j=\partial_{\nu_j}u\) on either wall, with each normal pointing out of its own obstacle. Green representation in \(C\) gives the exact identity away from its two walls
\[
S_{\Gamma_2}q_2-S_{\Gamma_1}q_1
=\begin{cases}u&\text{in }C,\\0&\text{outside }\overline C.\end{cases}
\]
Indeed the outward normal of the shell is \(-\nu_1\) on the inner boundary, and the double-layer terms vanish on both walls. This calculation applies to every Dirichlet shell eigenfunction, without assumptions on its incident field. Even one sphere shows the jump explicitly. For \(ka=\pi\), \(\phi(x)=\sin(k|x|)/(k|x|)\) has zero trace and nonzero constant outward derivative on the radius-\(a\) sphere. The single layer of that derivative equals \(\phi\) inside the sphere and zero outside.

The first version of Liu's manuscript continues the zero exterior layer field through its source surface in the calculation around (4.12)–(4.15). Ramm's 2017 proof compares two surface potentials in (19)–(20), then uses the jump to identify the boundary. Even when the two potential values are known to agree on both the unbounded exterior and the inside of the smaller obstacle, their values in the shell differ by the displayed eigenfield. Taking a derivative jump requires both traces at that wall. A single exterior equality supplies only one. [Liu v1, §4](https://arxiv.org/pdf/1610.03237v1#page=8) · [Ramm, §3, equations (19)–(20)](https://arxiv.org/pdf/1611.09952#page=7)

Liu's final proof instead claims that a complex Dirichlet eigenfunction of a real Laplacian must itself be real, going from (3.2) to (3.4). A repeated eigenvalue permits \(\phi+i\psi\) for independent real eigenfunctions. For example, two independent spherical harmonics of the same degree with the same radial Dirichlet factor give such an eigenfunction on a ball. The two real parts of the physical total field, meaning \(\Re u,\Im u\), are independent on every open part of its exterior. A real linear relation continues to infinity, where the nondecaying oscillations of the incident phase contradict the decay of the scattered field. Thus a collision requires multiplicity at least two, exactly the regime where the missing step is substantial. The author subsequently withdrew the manuscript. [Liu v7, §3, p. 6](https://arxiv.org/pdf/1610.03237v7#page=6) · [Author's version history](https://arxiv.org/abs/1610.03237)

**What worked.** A simple discrepancy eigenvalue excludes a collision. Disjoint closed obstacles with connected common exterior can also be distinguished. Their exteriors cover space and their two scattered fields agree throughout the overlap, so they glue to an entire outgoing solution. It vanishes, leaving an incident plane wave that cannot satisfy Dirichlet data.

**What went wrong.** Finite candidate count and contact propagation alone leave a strictly nested pair with disjoint boundaries possible. The jump then reproduces its discrepancy eigenfunction. Any proof using it needs some further restriction due to the specific incident field.

## 3. Only finitely many point sources can reproduce a plane-wave collision

Take a hypothetical distinct collision. After exchanging the labels choose a nonempty component \(C\) of \(E_1\setminus\overline G\). Such a component exists because the smooth obstacle exteriors are regular open and a protruding obstacle has interior there. It is bounded. Write \(\mu=\dim_{\mathbb R}\ker(-\Delta_C^{\rm Dir}-k^2)\). For a pole \(z\in G\), equality of the point-source scattered far fields in all observation directions implies equality of \(G_1(\cdot,z),G_2(\cdot,z)\) in \(G\), since their incident singularities cancel. The restriction \(G_1(\cdot,z)|_C\) then has zero trace on every boundary of \(C\). Boundary points in \(E_1\) are approached from \(G\) and on the rival wall, while the original obstacle imposes the other zero traces. Truncating positive and negative parts above a positive height gives \(H^1_0(C)\) membership even when \(C\) is irregular. The pole lies away from \(\overline C\). The agreed plane field also gives a Dirichlet eigenfield on \(C\).

For any \(b\) distinct poles \(z_1,\ldots,z_b\in G\) with equality of their two full far fields, one has
\[
2(b+1)\le\mu.
\]
To prove it, take a real linear relation among the real and imaginary parts of the plane field and the \(b\) total Green fields on \(C\). It extends on the connected punctured exterior \(E_1\setminus\{z_1,\dots,z_b\}\). At each pole only its own real fundamental solution has a singularity (Newtonian in three dimensions and logarithmic in two). The corresponding real-part coefficients vanish. At infinity all remaining point-source fields and plane-scattered parts decay. Along the incident axis this forces both coefficients of the incident oscillation to vanish. The remaining identity says the outgoing field \(\sum b_jG_1(\cdot,z_j)\), with real \(b_j\), is real-valued in the punctured exterior. It vanishes outside a ball by the radiation condition and Rellich, then everywhere in the punctured exterior by continuation. Its singularities now give every \(b_j=0\). This proves real linear independence.

In particular, for \(\mu=2,3\) every finite pole in \(G\) distinguishes the pair. In general there are at most \(\lfloor\mu/2\rfloor-1\) exceptional finite poles. The previously established finiteness of the plane-wave fiber makes the union finite over all pairs outside a common enclosing ball. Thus every sufficiently distant source, in any direction, distinguishes every candidate of the same first datum. The distance threshold can depend on that datum. Mixed reciprocity nevertheless makes observation at \(-d\) blind for all poles, since the scattered far field there is proportional to the common plane scattered field at the pole. [Finite-fiber argument](finitely-many.md)

**What worked.** A finite pole creates a genuine singularity which survives real-linear independence on the discrepancy. Counting those singularities gives a deterministic bound and removes the need to choose a random extra source.

**Where it stops.** Changing from the prescribed plane to a finite-source illumination adds physical data. The result gives no equality of the two point-source columns from the original column.

## 4. In three dimensions a bounded number of inverse-distance coefficients suffice

Keep the pole on the original incidence axis, at \(z=-d/t\). Normalize its incident wave by \(4\pi t^{-1}e^{-ik/t}\). On each compact set in \(x\) the normalized incident field is analytic at \(t=0\) and equals
\[
I_t(x)=L^{-1}\exp\!\left(ik\frac{L-1}{t}\right),\qquad
L=\sqrt{1+2t\,d\cdot x+t^2|x|^2}.
\]
Its coefficient at order \(n\) is \(I_{[n]}(x)=e^{ikd\cdot x}P_n(x)\), an entire Helmholtz solution. The polynomial \(P_n\) has degree \(2n\) with leading homogeneous part
\[
\frac{(ik/2)^n}{n!}\bigl(|x|^2-(d\cdot x)^2\bigr)^n.
\]
Indeed a degree-\(j\) coefficient of the prefactor \(L^{-1}\) has spatial degree at most \(j\). The coefficient at order \(j\ge1\) in the exponent has degree \(j+1\). Only \(n\) first-order exponent terms can reach degree \(2n\). The Taylor expansion holds also in boundary trace norms, so the continuous linear exterior scattering map gives this expansion in the far-field norm.

If the first \(s\) coefficients, from \(0\) through \(s-1\), give equal far fields for the two obstacles, their real and imaginary total fields restrict to \(2s\) independent eigenfunctions on \(C\). To check independence, continue a putative relation into \(E_1\). Outside a ball it would require \(\Re(e^{ikd\cdot x}P(x))\) to decay, where \(P\) is a complex linear combination of the \(P_n\). Distinct leading degrees ensure that a nontrivial combination has nonzero leading homogeneous part. Choose a ray where that part and \(d\cdot x\) are both nonzero and take radii with aligned oscillatory phase. This contradicts decay. Thus \(2s\le\mu\). Given coincidence at order zero, the first distinguishing coefficient occurs at a finite order \(s\) satisfying
\[
1\le s\le\lfloor\mu/2\rfloor.
\]
The norm of the difference of the two normalized far fields along that ray is bounded above and below by positive constants times \(t^s\) for sufficiently small positive \(t\). Undoing the normalization changes the power to \(s+1\).

**What worked.** The source-at-infinity expansion has finitely many initial invisible terms, bounded by the dimension of the discrepancy eigenspace. At multiplicity two or three the first inverse-distance correction always separates the obstacles.

**Where it stops.** The original plane-wave experiment supplies only the constant coefficient. The first inverse-distance correction contains a transverse quadratic polynomial multiplying the plane wave, which requires a different illumination or a way to derive that response from the prescribed one.
