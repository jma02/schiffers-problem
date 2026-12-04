# A three-eigenvalue cluster forced by the physical boundary signs

Let \(\Omega\) be a connected smooth planar chamber contained in the unit disk \(B\). Call a nodal domain outer-boundary attached if its closure meets the boundary of the unbounded complementary component of \(\overline\Omega\). Suppose \(\Omega\) has a physical two-plane of real Dirichlet modes at \(k^2\), every nonzero member has at least seven outer-boundary-attached nodal domains, and one member has at least eight nodal domains. These hypotheses use one complex traveling-plane field. The twelve alternating boundary signs for every phase and fourteen signs for one phase give these counts, since the planar alternating-star proof counts the domains containing the selected outer-wall sectors. [Pressure sign certificate](disk_dipole_phase_check.py) · [Boundary nodal count](winding-test.md)

Put \(t=j_{1,2}\), \(\mu=t^2\). For the following frequency bounds, the seventh chamber eigenvalue must satisfy the indicated strict lower bound:

| Chamber frequency ceiling | Necessary spectral condition |
|---|---|
| \(t+10^{-8}\) | \(\lambda_7(\Omega)>\mu-0.003\) |
| \(t+10^{-7}\) | \(\lambda_7(\Omega)>\mu-0.04\) |
| \(t+5\times10^{-6}\) | \(\lambda_7(\Omega)>\mu-6\) |

The eight-domain phase also gives \(\lambda_9(\Omega)\le k^2\) by Courant and the second independent phase. In the first row, three consecutive chamber eigenvalues must therefore fit inside an interval of width \(0.003001\) around \(\mu\). This uses the outer-wall counts for every phase; nine ordinary eigenvalue trials alone do not force the cluster.

## Experiment 1. Four closed curves and the part of the disk they leave outside

For any real unit disk dipole \(\phi\), rotate so that \(\phi=J_1(tr)\sin\theta/\sqrt N\), \(N=\pi J_0(t)^2/2\). For every \(s\in(0,m]\), \(m=0.225\), the level set \(\{|\phi|=s\}\) consists of four smooth simple closed curves. One lies in each open dipole nodal cell, and its bounded interior is the corresponding superlevel set. Indeed \(|J_1(tr)|\) has one interior maximum between consecutive zeros. Before \(tr=1\) the Bessel equation shows that \(J_1\) is increasing. For \(tr>1\), every critical point away from zeros of the positive radial amplitude is a strict maximum by the same equation. Both radial maxima exceed the chosen normalized level, as certified by the checker.

Every one of the four loops has length greater than 1. At radius 0.3 in each inner cell or 0.75 in each outer cell, the two points at level \(s\) have horizontal separation greater than \(1/2\), uniformly for \(s\le m\). Two disjoint paths along the loop connect these points. The area outside all four loops satisfies
\[
 |\{|\phi|\le m\}| < 1.095810 < 3\pi j_{0,1}^2/(t+5\times10^{-6})^2 .
\]
The checker integrates the explicit angular sublevel lengths over 8000 radial intervals, as in the [missing-material estimate](dipole-hole-gap.md).

For any nonzero physical phase \(f\), extended by zero to \(B\), at least one of the four loops must meet \(\{f=0\}\) at **every** \(s\le m\). Otherwise the four loops are each contained in a nodal domain of \(f\). At least three further outer-boundary-attached domains avoid all loops. None of these domains can be inside a loop: a loop lies compactly in the chamber and separates its interior from the unbounded complementary component. Each such nodal domain has area at least \(\pi j_{0,1}^2/k^2\) by Faber–Krahn. The sum of the three areas exceeds the total exterior area just computed. This argument allows an outer wall with folds deep inside the enclosing disk.

## Experiment 2. Coarea forces quantitative separation of a physical phase from every dipole

Set \(h=f-\phi\), allowing arbitrary nonzero scalar normalization of \(f\). On a loop of length \(L\), for almost every regular level the one-dimensional Sobolev estimate gives
\[
 \max |h|^2\le L^{-1}\int |h|^2\,d\ell+
                        \int |h||\partial_\tau h|\,d\ell .
\]
Indeed the variation of \(h^2\) along a full loop is at least twice its oscillation, and the mean of \(h^2\) is at least its minimum. At a point where \(f=0\) the squared difference equals \(s^2\). Sum the four right-hand sides, use \(L>1\), integrate in \(s\), and apply coarea. The plane-wave representation and Cauchy–Schwarz give \({\rm Lip}(\phi)\le t/(2\sqrt N)\). Therefore every such \(f\) and every unit dipole obey
\[
 0.003796875=\frac{m^3}{3}
 \le \frac{t}{2\sqrt N}
      \bigl(\|h\|_2^2+\|h\|_2\|\nabla h\|_2\bigr).
\]
The zero extensions of the smooth physical eigenfunctions are continuous and in \(H^1_0(B)\), so the one-dimensional representatives agree with the point values on almost every loop.

## Experiment 3. Apply the definite gap below the physical plane

Let \(g\) be one of the gains, \(\delta=(t+g)^2-\mu\), \(G=7.58^2-\mu\), and assume \(\lambda_7(\Omega)\le\mu-c\). Take the seven lowest orthonormal chamber modes and an orthonormal basis of the physical plane. The special eight-domain member has at least seven strictly lower chamber modes, so the nine are independent and orthogonal. Inside this span choose an \(L^2\)-unit vector \(v\) orthogonal to the eight strictly lower *disk* modes. Its disk projection is \(v=z+e\), where \(z\) is a disk dipole and all higher modes lie at least \(G\) above \(\mu\). Thus
\[
 \|e\|_2^2\le\delta/G,\quad
 \|\nabla e\|_2^2\le\delta(1+\mu/G),\quad
 \|z\|_2^2\ge1-\delta/G .
\]
Independently write \(v=p+w\) in chamber coordinates with \(p\) physical and \(w\) in the span of the seven lower modes. Its energy is at least \(\mu\) by disk orthogonality and at most \((\mu+\delta)\|p\|_2^2+(\mu-c)\|w\|_2^2\). Consequently \(\|w\|_2^2\le\delta/(c+\delta)\le\delta/c\) and \(\|\nabla w\|_2\le t\sqrt{\delta/c}\). In particular \(p\ne0\). Use in Experiment 2 the physical phase \(f=p/\|z\|_2\), dipole \(\phi=z/\|z\|_2\), and \(h=(e-w)/\|z\|_2\). The following computed upper bounds on its necessary coarea expression are all strictly smaller than \(0.003796875\).

| \(g\) | \(c\) | Certified upper bound |
|---:|---:|---:|
| \(10^{-8}\) | 0.003 | 0.003636 |
| \(10^{-7}\) | 0.04 | 0.003015 |
| \(5\times10^{-6}\) | 6 | 0.003100 |

**Verification.** Run the following with Python-FLINT 0.9.0. It checks the disk counts, loop lengths, sublevel area, three Faber–Krahn comparisons and the three integrated spectral bounds at 128-bit precision. [Arb checker](dipole_boundary_loops_check.py)

~~~sh
python -B scratchpad2/dipole_boundary_loops_check.py
~~~

**What worked.** The boundary sign argument counts seven domains that can be reached from the exterior. Four internal loops then leave at least three full nodal domains in a single explicitly measured portion of the disk. Integrating over the nested loops gives a practical lower bound on Sobolev separation, without needing a local bound on the unknown competitor's conormal.

**What remains.** This excludes an ordinary spectral gap below the physical pair. Chambers with three or more tightly clustered eigenvalues require an additional argument. An internal delta penalty supported on a dipole nodal circle can leave the two disk dipoles in place while moving other angular eigenvalues through their level, so multiplicity by itself is insufficient. The later [explicit continuation proof](dipole-explicit-unrestricted-gap.md) excludes that possibility on a much smaller interval. The larger excesses in this note remain conditional.
