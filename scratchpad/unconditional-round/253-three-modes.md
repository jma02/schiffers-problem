# What a second obstacle would require through \(kR=2.25\)

For every true planar obstacle in a disk of radius \(2.25/k\), its entire one-wave list fits in one polygon with at most three Dirichlet modes through \(k^2\). The admissible class is the same as in the [2.23 singleton theorem](245-translated-enclosure.md). In the coordinates of the native disk and incident axis the polygon has at most two even modes and one odd mode. Both counts refer to reflection across the incident axis.

In particular, if two distinct candidates agree, every bounded discrepancy chamber carrying the two pressure phases has
\[
  \lambda_1 < k^2=\lambda_2=\lambda_3<\lambda_4 .
\]
The real and imaginary parts of its total field span the whole second eigenspace. Every nonzero real phase \(\Re(e^{i\alpha}U)\) has exactly two nodal domains there. Indeed it changes sign by orthogonality to the positive ground state. If it had three nodal domains, take the restrictions to two of them, extended by zero, and form a nonzero combination orthogonal to the ground state. Its Rayleigh quotient is exactly \(\lambda_2\), so it is a second eigenfunction by the variational principle. It vanishes on the third nodal domain, contrary to unique continuation. The zero-extension argument is the same truncation used in the [finite-list proof](../../finite_list_short.tex).

To obtain the bound, scale to \(k=1\) and use the polygon \((69/64)Q\) with \(Q\) as in the 2.23 certificate. Its eighteen upper or axial faces have the same contact cones as \(Q\). The coarse supports certified through 2.27 and 2.30 apply to every smaller native radius. At reporting radius \(9/4\), the 164 face pieces on the larger polygon close on 239,386 polar boxes, maximum depth eight. Every matching solid is strictly inside it. The symmetric spectral calculation on mesh \(1/12\) gives the two parity bounds on 5,243 upper cells. Disagreement requires at least three independent modes inside a chamber, including a strictly lower ground state. Zero extension into the polygon therefore gives the eigenvalue identities above. [Physical and spectral verifier](253-three-modes.py) · [Replay counts](253-replay.tsv)

**A measured symmetry eliminates the last rival.** Suppose the far field in these centered coordinates is unchanged by reflection across the incident axis. The reflected native obstacle has the same data and lies in the same disk. The existing uniqueness result for candidates in two disks of respective radii at most \(3.34/k\) implies that the native is symmetric. Reflection permutes the full list; that list has at most two members by the theorem through \(2.367\). Since reflection fixes the native, it must fix a possible second member too. [Disk comparison](221-two-disks.md) · [Size-two bound](231-list-two.md)

Two symmetric candidates have symmetric total fields and symmetric unbounded common exterior. Choose a bounded discrepancy chamber that carries the two quadratures. Reflection sends it either to itself or to a disjoint chamber of the same shape. The latter would supply six trial modes in the polygon. In the former the positive ground state is even by simplicity, and the two physical quadratures are even by field symmetry. This would supply three even modes in a polygon with at most two. Thus measured reflection symmetry gives one-wave uniqueness through \(kR=2.25\), with arbitrary admissible rivals.

For general data, one chamber with this exact double eigenvalue is still possible according to the count. Excluding it would extend full uniqueness to 2.25. The second eigenvalue of a disk is already double, so the multiplicity condition alone cannot supply a contradiction.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/253-three-modes.py --jobs 12
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/253-three-modes.py --spectrum
```
