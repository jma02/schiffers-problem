# Arbitrary planar soft micro-obstacles on a sheet of positive limiting capacity

Fix \(k>0\) and a segment of length \(L_0>0\) in \(\mathbb R^2\). Choose equally spaced centers on it with grid spacing \(\epsilon\); any subset of the grid is allowed. There is \(A_*(k,L_0)\) such that for \(A>A_*\), all sufficiently small \(\epsilon\) have the following property. Take **any** bounded admissible \(C^2\) sound-soft obstacle inside the union of the microdisks of radius \(a_\epsilon=e^{-A/\epsilon}\) about these centers. Each room can contain many components or no material at all. One prescribed traveling wave determines the true obstacle against all admissible sound-soft rivals. There are no symmetry, spanning, connectivity of the material, or measured-smallness conditions. The directional estimates are uniform in the incoming unit direction. Lengths in the exponential are nondimensionalized in one fixed unit.

For the fully occupied grid, the projected coverage fraction goes to zero and the relative \(H^1\) capacities stay bounded away from zero. The result also works on two-dimensional grids with radius \(e^{-A/\epsilon^2}\) and various nonuniform distributions under the row-sum criterion below. The proof works directly at finite mesh sizes; a homogenized surface or volume operator is not needed.

## Experiment 1. Get two powers of a planar capacitary cutoff in a local transfer

Work about one center, with \(0<a\ll b<1/8\), \(D\subset B_a\), and \(h\) an incoming Helmholtz solution on \(B_{4b}\) with supremum \(H\). Let \(w\) be its radiating correction with wall value \(-h\), extended by \(-h\) in the room's solids. Choose \(\chi=1\) on \(B_{2a}\), zero outside \(B_b\) and log-linear in the intermediate annulus. For \(J=\log(b/(2a))\) sufficiently large,
\[
 \|\nabla\chi\|_2\le C/\sqrt J,\qquad \|\chi\|_2\le C b/J .
\]
The first is the exact annular radial integral. For the second set \(r=be^{-s}\); the squared integral is at most \(C[b^2J^{-2}\int_0^\infty s^2e^{-2s}\,ds+a^2]\). Interior estimates give \(|\nabla h|\le C_k H/b\) on \(B_b\). Thus the lift \(-\chi h\) has \(H^1\) norm at most \(C_k H/\sqrt J\).

On a fixed larger center ball \(B_T\), with fixed \(T>2\), use the free-space outgoing variational form with exact exterior sphere DtN. Its restriction to functions vanishing in the solid has a uniform inf–sup inverse for all sufficiently small \(a\), since their relative capacities tend to zero uniformly by the same cutoff. The normalized contradiction uses Rellich compactness, approximating any smooth function by one minus the small-capacity cutoff times that function, and the fixed-sphere Gårding inequality. It has no boundary constants from the room geometry. Since \(w+\chi h\) belongs to this subspace and \(A(w,\psi)=0\) there, \(\|w\|_{H^1(B_T)}\le C_k H/\sqrt J\). [Uniform inf–sup and precise form](capacity.md)

The distribution \(f=(\Delta+k^2)w\) is supported on the closed solid. For test functions supported in \(B_b\), integration by parts gives \(|\langle f,\psi\rangle|\le C_k\|w\|_{H^1(B_T)}\|\psi\|_{H^1}\). For \(r=|x|\ge2b\), evaluate the outgoing solution using this compact source and multiply its source-side test kernel by \(\chi\), which is identically one near the source. Put
\[
 D_k(r)=
  \begin{cases}1+|\log(kr)|,&kr\le1,\\ (kr)^{-1/2},&kr\ge1.\end{cases}
\]
On \(B_b\) we have \(|\Phi_k(x-y)|\le C_kD_k(r)\) and \(|\nabla_y\Phi_k(x-y)|\le C_k(1+r^{-1})D_k(r)\). This follows from the logarithmic singularity of \(H_0^{(1)}\), its \(O(r^{-1})\) derivative at zero and the usual large-argument outgoing decay for both. The product rule and \(b\le r/2\) now give
\[
     \|\chi\Phi_k(x-\cdot)\|_{H^1}\le C_kD_k(r)/\sqrt J,\qquad
     |w(x)|\le \frac{C_k H}{J}D_k(r).                                  \tag{1}
\]
For finite-energy distributional sources the representation follows first from the fundamental solution and then from uniqueness of an entire outgoing difference. This derivation treats complex data by duality with the conjugate of the kernel as appropriate. [Hankel limiting forms](https://dlmf.nist.gov/10.7) · [Large-argument derivative expansion](https://dlmf.nist.gov/10.17)

**What worked.** Testing the supported source with a second localized kernel recovers a full inverse logarithm. Bounding the field only from its \(H^1\) norm gives a square-root loss incompatible with critical planar arrays. The estimate is uniform even when many irregular soft walls lie inside an individual room.

## Experiment 2. Close the interactions at finite mesh size

Set \(b=\epsilon/16\) and \(\epsilon\) small enough that \(J=\log(b/(2a_\epsilon))\ge A/(2\epsilon)\). For each \(i\) solve its isolated room scattering problem for local incoming data \(h_i\) on \(B_{4b}(c_i)\). Use the maximum of the local sup norms as a product norm. The Banach space may be taken as bounded solutions on these open balls since locally uniform convergence preserves the equation. For \(x\in B_{4b}(c_i)\),
\[
\sum_{j\ne i}D_k(|x-c_j|)
 \le 2\sum_{m=1}^{\lceil L_0/\epsilon\rceil+1}D_k(3m\epsilon/4)
 \le C_{k,L_0}/\epsilon.
\]
The final estimate is the integral comparison for a decreasing positive function with an integrable logarithm at zero. Hence (1) makes the distributed transfer \(h\mapsto(\sum_{j\ne i}w_j[h_j])_i\) have norm at most \(C_{k,L_0}/A\). For \(A\) large enough, \(h_i=I+\sum_{j\ne i}w_j[h_j]\) has its unique geometric-series solution with all local sup norms at most two. The resulting finite sum \(I+\sum_jw_j[h_j]\) has the true zero wall traces and outgoing correction, so it gives the physical field.

If \(x\) lies outside the disjoint guard disks of radius \(4b=\epsilon/4\), take a nearest center \(c_i\). Then \(|x-c_j|\ge |c_i-c_j|/2\) for \(j\ne i\). The self-term is at most \(D_k(\epsilon/4)\), which is also bounded by \(C_k/\epsilon\). The same sum estimate and a larger fixed \(A_*\) give \(|\sum_jw_j(x)|<1/2\) everywhere outside the guards. The connected exterior of this disjoint family of closed disks consists of points joined to infinity by a nonzero-field path. A matching rival cannot first touch any such path because its soft trace is zero. Hence the unbounded joint exterior contains the exterior of every guard together. Any nonempty discrepancy component is confined to *one* of the guard disks. Its Dirichlet eigenvalue \(k^2\) cannot occur there when \(k\epsilon/4<j_{0,1}\), by the Faber–Krahn/Dirichlet monotonicity argument. [Discrepancy for arbitrary rivals](finitely-many.md)

More generally, allow arbitrary centers separated by \(16b\), fixed small \(b\), and different room radii \(a_i\), with \(J_i=\log(b/(2a_i))\) sufficiently large. The proof needs only
\[
 C_k \left(\max_i\sum_{j\ne i}\frac{D_k(|c_i-c_j|/2)}{J_j}
               +\max_i\frac{D_k(4b)}{J_i}\right)<c
\]
for a sufficiently small absolute \(c>0\), and \(4kb<j_{0,1}\). The isolated bounds require the largest \(a_i\) sufficiently small in fixed \(k\) units. For any bounded planar square grid, at most \(Cm\) points lie at grid distances in \([m\epsilon,(m+1)\epsilon)\) from a given site. The same proof with \(J\ge A/(2\epsilon^2)\) uses the integrability of \(rD_k(r)\) on bounded intervals. It yields a fully two-dimensional planar microarray of arbitrary soft rooms.

**What worked.** Disjoint local guards bound the volume cost for each discrepancy separately. The total enclosed area, number of rows or obstacles, and total wall length need no uniform bound in the general row-sum criterion. **Where it stops.** Absolute summability loses cancellations between the rooms. The proof only asserts sufficiently low critical loading and does not decide dense critical packing at arbitrary finite coupling. The previously established high-dimensional transfer bound used different local coercivity estimates. [Earlier \(N\ge3\) proof](soft-separated-small-solids.md)

## Experiment 3. The geometry can retain positive capacity

On the complete segment grid take actual closed disks of radius \(a_\epsilon/2\) as the solids. In one fixed larger disk with positive enclosure margin consider their relative Dirichlet capacity. Give each of the \(M_\epsilon\asymp L_0/\epsilon\) disks mass \(1/M_\epsilon\), uniformly on its circumference. For the Dirichlet Green kernel of the container on this compact inner region use the upper bound \(C+\frac{1}{2\pi}\log_+(1/|x-y|)\). The logarithmic self-energy of uniform unit mass on one small circumference is \(O(1+|\log a_\epsilon|)\), by scaling and integrability of the circle logarithm. Thus the sum of diagonal energies is \(O((1+A/\epsilon)/M_\epsilon)=O(1)\). For cross terms the distance is at least half the center spacing. The grid bound for the integrable logarithmic kernel makes their combined energy \(O_{\!L_0}(1)\) as well. Relative capacity is bounded below by the reciprocal of this uniformly bounded probability energy: pair a test \(\psi\ge1\) on the solids with that probability and use the Dirichlet Cauchy–Schwarz inequality for its Green potential. Projected lengths are at most \(M_\epsilon a_\epsilon\to0\). The same energy argument on a bounded square grid uses \(M_\epsilon\asymp\epsilon^{-2}\).

**What worked.** The family includes full-dimensional smooth physical obstacles whose total relative capacity stays positive. It resolves these actual unperturbed arrays from the one traveling-wave column at each sufficiently small, positive mesh size. **Where it stops.** Positive capacity alone does not identify an effective surface transmission coefficient or imply large scattering.
