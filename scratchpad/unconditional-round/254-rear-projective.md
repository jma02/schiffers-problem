# Unsigned rear graph exclusion through native radius 2.235

Take unit wavenumber, incidence \(e^{ix}\), the fitted spline \(Y\) of 237, the preliminary polygon \(Q\) of 245 and \(d=1/16\). At native radius \(a=447/200\), an upper supporting contact maximizing \(y-Y(x)\) with \(y\ge Y(x)+d\) is excluded throughout
\[
       (x,y)\in Q,\qquad -89/32\le x\le-21/16.
\]
On \([-21/8,-19/8]\) the same exclusion holds in the larger polygon \((69/64)Q\). Reflection gives the corresponding lower guard. Both conclusions use the existing shifted graph, independently of the sign of any measured coefficient. They cover all fourteen complete bands numbered 17 through 30 in 245. A global enclosure also needs the complementary abscissas, polygon caps and signed graph comparison. [Graph and enclosure](245-translated-enclosure.md) · [Larger polygon](253-three-modes.md) · [Interval verifier](254-rear-projective.py)

With \(v=(-Y',1)\) and \(\tau=(1,Y')\), each contact imposes the complex readings
\[
 U=U_\tau=0,\qquad (1-\rho)U_{\tau\tau}-\rho U_v=0,\qquad
 \frac{-Y''}{1+(Y')^2-Y''}\le\rho\le1.
\]
The geometric bound includes the normal-derivative singular case. The verification uses the curvature of each quadratic piece up to both endpoints. For a chosen panel \([l,r]\) and polygon scale \(b\), its offset rectangle has lower edge \(d\) and upper edge the following number rounded upwards to a multiple of \(1/1024\):
\[
 \min_{(u,v,c)\in Q,\,v>0}\max_{x\in\{l,r\}} (bc-ux)/v-
              \min\{Y(l),Y(r)\}.
\]
Here \((u,v,c)\) denotes the defining row \(ux+vy\le c\). This bound follows from linearity of the cap and concavity of the graph. An exact slope-and-height bound verifies that the upper supporting tangent puts the native disk strictly on its inner side. The spatial proof covers the entire resulting offset rectangle, including any surplus above the polygon.

At zero extra lift near \(x=-5/2\), the rank-two witnesses in 251 show that the smallest eigenvalue of **each individual** unsigned row can stay strictly negative. All such rows must be evaluated at the same physical monopole, which has rank-one homogeneous second moment. Using the 21 rows in the accompanying file, the present test certifies
\[
 \min_{h\ne0}\max_j \frac{h^t H_j h}{\|h\|^2}>2^{-12},
 \qquad h=(1,\Re(b_0-c),\Im(b_0-c)),\quad c=-9/8-3i/8
\]
throughout the stated domain and all admissible curvatures. The homogeneous test includes every nonzero vector in \(\mathbb R^3\), including its chart at infinity. For a physical contact each normalized phase-optical energy row would instead have \(h^tH_jh\le0\). [Single-row obstructions](251-rear-lift.md) · [Common-monopole comparison](230-projective-monopole.md) · [Integer energy rows](254-rear-rows.json)

The verifier uses the order-24 four-corner graph interpolation of 244 with the projective completed-energy calculation of 250. For slope magnitude bounded by \(m\), the discarded four primitive reading columns have growth factors \((1,2(1+m),4(1+m^2),2(1+m))\). Multiplying the forward fourth-moment table entry \(T_{2,4}\) by \(\max(1+m,1+m^2)^2\) makes the forward test valid with these curved directions. The table for the omitted native driving term remains at its original bound. A diagonally regularized six-real-reading Gram solve proposes a fixed real-affine wall multiplier for each energy row on a spatial and curvature cell. The test verifies the proposed multipliers with outward arithmetic at all four spatial corners, inflated by quadratic interpolation errors, and both curvature endpoints. On each projective chart box one row must exceed the threshold at every one of those vertices. Concavity of the completed lower form in the spatial readings and in the curvature transfer separately extends this to the whole cell. [Graph interpolation and tail proof](244-paired-graph.md) · [Forward projective checker](250-forward-projective.md)

The fourteen checks accepted **833 spatial tiles and 3,341 curvature intervals**. On accepted tiles the curvature searches visited 154,665 projective chart nodes including their intermediate refinements. The per-panel replay records the exact abscissas, upper offsets, counts and polygon scales. The API call `run(i,j,n,widen)` covers the \(j\)-th of \(n\) equal subintervals of the full panel \(i\); its default scale is one. The call `verified_panel(i)` reproduces the recorded stronger polygon on panels 19–21. [Replay table](254-rear-replay.tsv)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/254-rear-projective.py --all --jobs 3
```
