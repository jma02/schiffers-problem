# One-wave native disk identification through 2.18

A planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls is determined by the complex far field of any one prescribed traveling plane wave if it fits in a closed disk of radius \(109/(50k)=2.18/k\). Matching obstacles have unrestricted size, location and number of components. A supporting point that maximizes the gauge of a polygon can touch a given face only inside the cone over that face. This lets the contact tests use all the sides of the polygon simultaneously. [Verifier](204-face-cones.py) · [Earlier bound of 2.172](197-radius.md)

## Contact in a face cone

Scale to \(k=1\), center the native disk at zero, and take the incidence along \(+x\). Write the open polygon as \(P=\{x:v_i\cdot x<b_i\ \forall i\}\), including all reflected faces. Every face lies strictly beyond the radius-\(5/2\) disk. Suppose a compact rival \(K\) meets the complement of \(P\). Choose \(p\in K\) maximizing \(g(x)=\max_i v_i\cdot x/b_i\). At an active index \(i\),
\[
g(p)\ge1,\qquad v_i\cdot p\ge b_i,\qquad
(b_i v_j-b_jv_i)\cdot p\le0\quad\text{for every }j .
\]
The line \(v_i\cdot x=v_i\cdot p\) supports the entire rival and strictly separates the native disk from its outer half-plane. The half-plane belongs to the unbounded joint exterior, so the native field agrees with the rival field on the fluid side of the local wall at \(p\). The native field \(U\) satisfies \(U=U_\tau=0\) and \(U_{\tau\tau}=sU_{v_i}\) for some \(s\ge0\), where \(\tau=(v_{i,y},-v_{i,x})\). A tie in the maximum gives the same conditions for each active index. Reflection in the incidence axis gives the lower-face tests. [Supporting-wall proof](187-sliver-radius.md)

For each active face the verifier computes its vertices by rational line intersections and keeps the cone inequalities given by the adjoining lines. In the interval calculation it enlarges each closed cone bound from zero to the strict level \(2^{-40}\). The long cones are subdivided by coordinate strips with the same outward overlap on both sides of each division point. Every original cone, including its boundary, is therefore covered.

The previously proved enclosures for \(kR\le2.30\) and \(kR\le2.27\) put every rival strictly inside \(r=32\) and provide the coarse support bounds denoted by \(\mathrm{OUTER}\) in the driver. They apply because the radius-\(109/50\) disk lies inside both larger disks. All subsequent real trace energies, optical balance bounds and Fourier tails are evaluated at the exact rational \(109/50\). The finite-dimensional phase and multiplier choices include additional values near the positivity threshold of the monopole quadratic form. A floating-point solve selects the witnesses. The squared real-energy test checks the positivity of the form, its strict separating inequality, and the contribution of every Fourier order using outward enclosures. The disk trace inequality includes native obstacles touching the reporting circle by the same dilation limit. [Coarse supports and farthest-contact guard](186-list-two.md) · [Real-phase interval argument](182-real-jets.md)

| Face | Normal | Cap | Strips | Greatest depth | Boxes checked |
|---:|:---|---:|---:|---:|---:|
| 0 | (-1, 0) | 35/8 | 1 | 8 | 15,259 |
| 1 | (5/16, 1) | 263/64 | 15 | 10 | 144,027 |
| 2 | (-1/2, 1) | 499/128 | 1 | 8 | 1,948 |
| 3 | (3/16, 1) | 123/32 | 1 | 7 | 2,440 |
| 4 | (3/32, 1) | 475/128 | 1 | 7 | 2,478 |
| 5 | (-9/32, 1) | 231/64 | 1 | 9 | 6,142 |
| 6 | (-11/32, 1) | 117/32 | 1 | 10 | 8,711 |
| 7 | (-9/16, 1) | 513/128 | 1 | 9 | 3,769 |
| 8 | (1/4, 1) | 507/128 | 1 | 9 | 5,315 |
| 9 | (-5/8, 1) | 265/64 | 1 | 6 | 719 |
| 10 | (-11/16, 1) | 137/32 | 1 | 6 | 726 |
| 11 | (-3/4, 1) | 567/128 | 1 | 6 | 1,787 |
| 12 | (-1, 1) | 657/128 | 1 | 7 | 5,130 |
| 13 | (-1/16, 1) | 229/64 | 1 | 7 | 2,102 |
| 14 | (1, 0) | 351/64 | 13 | 8 | 164,083 |
| 15 | (-5/32, 1) | 457/128 | 1 | 6 | 1,260 |
| 16 | (0, 1) | 463/128 | 1 | 8 | 2,678 |
| 17 | (3/8, 1) | 279/64 | 14 | 10 | 186,157 |

All 57 strips closed with zero unresolved boxes. Together they checked 554,731 boxes and proved \(K\subset P\). With every face of \(P\) now available as a support bound for the whole rival, the verifier next tests the single additional upper line
\[
             x/8+y<479/128
\]
and its reflection. The upper-line check covered 1,593 boxes and closed at depth 10. Call the trimmed polygon \(P'\).

## Spectral conclusion

On \(P'\) the integer cut-cell certificate at mesh \(1/28\) uses 22,524 upper-half cells. Reflection in the incidence axis splits the Dirichlet form into even and odd subspaces. Their eigenvalue counts through one are bounded above by two and zero, respectively. A distinct rival would give a bounded connected discrepancy inside \(P'\). Its physical pressure supplies two independent real Dirichlet modes at one, and the simple ground state lies strictly below one. Their zero extensions contradict the count by min–max. [Parity and exact inertia](205-symmetric-count.md) · [Discrepancy argument](197-radius.md)

Run from the repository root. The default replays all 57 strips, the final trim and its spectral count. The option `--replay-outer` also replays the two previously proved coarse enclosures. Individual face strips can be replayed independently, for example with `--row 17 --strip 6`.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/204-face-cones.py
~~~
