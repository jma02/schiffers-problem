# Positive conormal moments on many separate free contours

Fix one sound-soft traveling incident plane wave in dimension \(n\ge2\) at wavenumber \(k>0\). Suppose a proposed collection of fillings has its solid inside finitely many pairwise disjoint bounded smooth guards \(O_i\), with \(K_i\subset P_i\Subset O_i\), where \(K_i\) is the local closed material and \(P_i\) is an arbitrary prescribed viable compact set. The total Cauchy data \(f_i,g_i\) on every \(\partial O_i\), with \(g_i\) outward from \(O_i\), must be obtained by single-valued physical continuation through the proposed common free region. An abstract continuation on a mismatched sheet is insufficient. No common bound on the number of smooth components inside a guard is needed.

## Experiment 1. A positive coupling records the phase as well as the source size

Use a real Helmholtz solution \(\phi_i>0\) on \(\overline O_i\). Individual positive multipliers may differ. For a guard of any longitudinal extent a choice is \(\cos(k e_i\cdot(x-c_i))\) on a compact subset of its positive slab. On one guard drop subscripts and write \(a=\phi^2\), \(H=f/\phi\). Then \(v=U/\phi\) solves \({\rm div}(a\nabla v)=0\) on \(O\setminus K\). For each real continuous outer boundary datum \(h\), let \(v_h\) solve this weighted equation with outer value \(h\) and inner value zero, and put

\[
 d\sigma_h=a\,\partial_{\nu_K} v_h\,dS\quad\hbox{on }\partial K .
\]

Here \(\nu_K\) points into the fluid. The comparison principle and one-sided boundary derivative give positivity of \(\sigma_h\) for \(h\ge0\), so \(-\|h\|_\infty\sigma_1\le\sigma_h\le\|h\|_\infty\sigma_1\). One may first take smooth data and pass by uniform approximation. The equilibrium potential \(1-v_1\), extended by one through \(K\), minimizes the Dirichlet energy with coefficient \(a\), outer value zero and value one on \(K\). Thus \(\sigma_1\) is its equilibrium measure and has mass \(C_K={\rm cap}_{a,O}(K)\). The local Cauchy problem and maximum principle are applied on each connected fluid side; a bounded fluid pocket with only zero inner data has solution zero. Empty material gives all masses zero.

There is a positive measure \(\Pi\) on \(\partial K\times\partial O\) with first marginal \(\sigma_1\) and

\[
 \int j(y)h(z)\,d\Pi(y,z)=\int_{\partial K}j\,d\sigma_h
\]

for continuous real tests, extended complex linearly. For example take a countable rational dense vector lattice of continuous boundary functions containing 1. Pick simultaneous Radon–Nikodym representatives \(d\sigma_h/d\sigma_1\) on this lattice off one null set. Positivity, rational linearity and the sup norm bound extend each representative evaluation to a positive probability functional on all \(C(\partial O)\). Its representing probability \(\pi_y\) is a measurable kernel by uniform approximation; set \(d\Pi=d\sigma_1(y)\,d\pi_y(z)\). For smooth walls this kernel also follows from the boundary Poisson kernel on \(O\setminus K\).

For any real or complex Helmholtz solution \(w\) smooth on \(\bar O\), the measured moment and its exact factorization are

\[
 M(w)=\int_{\partial O}(w g-f\partial_\nu w)\,dS
      =\int_{\partial K}w\,\partial_{\nu_K}U\,dS
      =\int_{\partial K\times\partial O}\frac{w(y)}{\phi(y)}\,H(z)\,d\Pi .
\]

The first equality after the definition is Green's identity with the inner normal sign. The second uses \(a\partial_{\nu_K}v_H=\phi\partial_{\nu_K} U\). For a finite probe vector \({\bf w}\), every viable filling must therefore satisfy

\[
 {\bf M}\in C_K\,{\rm conv}_{\mathbb R}
 \left\{ \frac{{\bf w}(y)}{\phi(y)}\, H(z):
                   y\in P,\ z\in\partial O\right\},
 \qquad 0\le C_K\le {\rm cap}_{a,O}(P).
\]

The convex hull is in the real vector space underlying the complex probe vector and is compact. In particular \(M(\phi)/C_K\in{\rm conv}_{\mathbb R}H(\partial O)\) whenever \(C_K>0\). Intersecting the ray through the measured \(M(\phi)\) with this compact convex set gives a capacity interval, bounded above when the outer values lie strictly in one open half-plane. For constant \(H\) one obtains \(M(\phi)=H C_K\) exactly. Tests with no prescribed carrier take \(P=\overline O\) in the convex hull and omit the capacity upper bound.

These are necessary conditions on physical fillings. They are exact finite moment conditions for the relaxed model of a positive coupling of specified mass supported on \(P\times\partial O\) with unrestricted first marginal. On several guards use a separate coupling, mass and local moment vector on each. If only their sum is used for a chosen global probe family, the feasible measured vector belongs to the Minkowski sum of the individual dilated convex sets. Distinct multipliers, viable sets, and capacity bounds enter directly. For instance minimize \(\sum_i c_i\) subject to those constraints to bound the total relative weighted capacities below. Minimizing the number of nonzero \(c_i\) bounds the number of occupied guards (hence the number of physical components when each component is confined to one guard). For known individual contour moments every nonzero local moment forces occupation. Real linear separation detects infeasibility for the compact, budget-capped relaxation; the relaxed conditions never assert that an arbitrary positive coupling is itself a physical obstacle.

**What worked.** Measuring the outer complex phase constrains the inner conormal to positive averages of those values against the capacitary equilibrium measure. This constrains its argument in addition to its modulus. No count, separation inside one guard, or inter-guard interaction estimate was used.

## Experiment 2. A signed probe locates material in each guard

If \({\rm Re}(e^{-i\alpha}H)\ge0\) on the guard boundary, \(d\mu={\rm Re}(e^{-i\alpha}\phi\partial_{\nu_K}U)\,dS\) is a positive measure, strictly nonzero whenever its total \(m={\rm Re}(e^{-i\alpha}M(\phi))>0\). For any finite real probes their measured real projected moments, divided by \(m\), belong to the ordinary convex hull of \({\bf w}/\phi\) on the **actual material**. Choosing \(\phi=\cos(ks)\), \(s=e\cdot(x-c)\), one may take \(w_\parallel=\sin(ks)/k\) and \(w_t=((x-c)\cdot t)\cos(ks)\) for an orthonormal transverse frame \(t\perp e\). The whole vector is Helmholtz, giving a directly known barycenter in the convex hull of

\[
 x\longmapsto \big(k^{-1}\tan(ks),\,\Pi_{e^\perp}(x-c)\big),\quad x\in K .
\]

In particular the transverse projection must contain that projected barycenter if \(K\) is convex; in the general case its convex hull must. Taking one probe already forces material on a chosen side when the measured sign and that probe have the same strict positive sign.

For a physical sign witness take a small true soft ball in a guard ball \(O=B_R(0)\), \(kR<\pi/2\), centered at \(h e_1\), \(0<h<R\), under incidence \(e_1\). Let the true radius tend to zero with its center fixed. The scattered solution converges uniformly to zero on \(\partial O\) by the zero-capacity small-ball limit and interior estimates, so \({\rm Re}(f/\cos(kx_1))>0\) on that boundary for every sufficiently small positive true radius. For the real probe \(w=\sin(kx_1)\) one has \({\rm Re}\,M(w)>0\): the real weighted conormal is strictly positive on the inner sphere by the maximum principle and Hopf lemma. Any candidate confined to the mirror of the true ball at \(-he_1\) gives the opposite sign and is excluded. The unsigned one-probe total-variation inequality using that same \(w\) passes on the mirrored trial ball: the supremum of \(|w|/\phi\) is identical on both supports. This comparison concerns the specific signed probe, rather than every possible test using the original unsigned norm.

Any fixed finite number of disjoint guards can realize this test simultaneously. Place tiny true balls on the desired local sides and rotate the measured phase in each guard by its center's incident phase. Their union has vanishing Sobolev capacity in the small-radius limit, and uniform convergence to the incident wave holds on the finitely many free contours. The guards may be differently oriented when the chosen real projected incident phase stays positive on each guard.

**What worked.** A single measured real sign distinguishes two candidate locations that have identical bounds for the magnitude of the same probe. The construction allows any finite number of widely separated guards at one physical frequency.

## Experiment 3. A closed level measures the exact local capacity

Suppose the measured real phase \(h={\rm Re}(e^{-i\alpha}U)/\phi\) has a compact regular level enclosing the viable region, forming the guard boundary and taking the single value \(t>0\) on it. Then \(h=t\,v_1\) in the actual local fluid by uniqueness of the weighted harmonic problem. Consequently every matching filling inside that guard has the identical numerical capacity

\[
 {\rm cap}_{\phi^2,O}(K)
 =\frac{{\rm Re}(e^{-i\alpha}M(\phi))}{t}
 =\frac1t\int_{\partial O}\phi^2\partial_\nu h\,dS .
\]

Only the real projected outer value has to be constant. For example in Experiment 2 the transformed real total is strictly positive in the fluid, has strictly positive fluid normal derivative on the inner sphere by Hopf, and vanishes on that sphere. Its sufficiently small positive levels in a tubular neighborhood are regular closed guards of the required kind, with \(\phi>0\). Finite disjoint guards give independent exact capacities. For nested regular enclosing levels \(t_1<t_2\) with subharmonic-free source region between them (here the equation is weighted harmonic), the total flux \(J\) through both is the same. The condenser capacity of the two surfaces is \(J/(t_2-t_1)\), so their inverse capacities obey the ordinary series addition rule.

There is a sharp one-sided consequence for physical material volume. Write \(a_*=\min_{\bar O}\phi^2>0\) and \(C={\rm cap}_{\phi^2,O}K\). The unweighted relative capacity is at most \(C/a_*\). For \(n\ge3\) it is at least the Newtonian capacity of an equal-volume ball, giving
\[
 |K|\le\omega_n\left(\frac{C}{a_*\, n(n-2)\omega_n}\right)^{n/(n-2)} .
\]
In two dimensions circular decreasing rearrangement of the condenser potential in a disk of area \(|O|\) gives \( {\rm cap}_{1,O}(K)\ge4\pi/\log(|O|/|K|)\). Hence \(|K|\le |O|\exp(-4\pi a_*/C)\). These bounds add over disconnected guards, allowing different weights and levels.

**What worked.** An accessible equipotential contour gives a physical capacity measurement and upper volume certificate even for rough, perforated collections of material inside it. A single ambient capacity need not add across guards; these individual condenser capacities refer to their own outer boundaries.

## Experiment 4. A stable positive lower material volume fails at every smooth datum

Fix any finite list of physical measurements consisting of far fields at prescribed positive frequencies and traveling directions, together with field and Cauchy traces on compact subsets of the free exterior of a fixed bounded regular smooth generator \(D\). There are smooth generators whose **material volumes tend to zero** and whose listed measurements converge to those of \(D\), with all angular far values and any fixed finite number of spatial derivatives on those free compact sets. The same holds with disjoint guards containing the material of \(D\) with positive clearance. Thus no positive lower-semicontinuous lower bound on actual occupied Lebesgue measure can be a function of these measurements throughout this geometric class.

First suppose the listed \(k^2\) avoid the Dirichlet spectra of all bounded true interiors. Place a thin shell inside the tubular neighborhood of each connected true wall, leaving one window around a fixed point through which the free exterior enters the new cavity. For example in smooth collar coordinates use the band between inward distances \(\epsilon\) and \(2\epsilon\), delete a coordinate disk of tangential radius \(\sqrt\epsilon\) from that band, and smooth its rim in a region of smaller size. Outside twice that disk the inner parallel sheet is intact. Each banded wall has volume \(O(\epsilon)\), the windows guarantee connected exterior, and the Hausdorff limit is the union \(S\) of the original true walls. Smoothing can use arbitrarily small \(C^2\) approximations if the original collar is only \(C^2\).

The Dirichlet constraint spaces converge in the Mosco sense to the space of functions with zero traces on \(S\). Smooth tests off \(S\) give the strong recovery. For the weak condition, on each compact wall chart away from the chosen window point the trace on a parallel sheet at distance \(s_\epsilon=3\epsilon/2\) is zero. Cauchy–Schwarz along normal segments bounds the \(L^2\) norm of the trace difference on the true sheet by \(C\sqrt\epsilon\) times the uniformly bounded local \(H^1\) norm. Weak trace continuity gives zero limiting trace there. One point on a smooth hypersurface has zero relative surface measure; thus the full Sobolev trace is zero. The limiting exterior variational problem on the complement of \(S\) is the direct sum of the outgoing physical problem and homogeneous interior Dirichlet problems. Nonresonance gives uniqueness on each material interior. The DtN Gårding bound, compact embedding and Rellich then give uniform \(H^1\) bounds and convergence to the unique limiting exterior field by the usual normalized contradiction. Interior elliptic estimates in the fixed free compact sets, followed by the exterior sphere representation, give the asserted measurement convergence.

For any resonant listed frequency, first make a dilation of \(D\), tending to the identity, such that none of the finitely many listed frequencies hits any of the scaled discrete interior spectra. These fixed smooth generators' exterior fields converge to the target by ordinary domain dependence (or change of variables followed by frequency continuity). Small dilations preserve every guard with prescribed positive clearance and leave the fixed exterior test compacts free. Applying the first argument at each approximant and taking a diagonal sequence completes the proof.

**What failed.** Lower bounds on the amount of material derived only from the size of a physical angular signal or its guard traces cannot be uniformly stable, even at data of a uniquely identified true ball. The construction supplies approximating measurements, not equality of distinct smooth obstacles. Exact data identities, including the silent real-phase interior spectral costs, can still give lower volumes under those additional conditions.
