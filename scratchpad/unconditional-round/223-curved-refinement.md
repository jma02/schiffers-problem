# A fitted concave support at native electrical radius 2.22

A bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls is uniquely determined by the complete complex far field of one prescribed traveling plane wave if it lies in a closed disk of radius \(111/(50k)=2.22/k\). Matching rivals may be disconnected and may have arbitrary size or location. Scale the wavenumber to one, center the native disk, and direct the incident wave along the positive horizontal axis. The enclosure uses a preliminary polygon, a concave upper graph, and its downward reflection.

## The preliminary polygon

Start with the eighteen primary upper and axial rows of the fitted 2.20 polygon. Increase each axial cap by \(136/1024\), the upper cap with normal \((-1,1)\) by \(112/1024\), and the other upper caps by \(96/1024\). Include the reflections to form a reference polygon \(P\). Take its homothetic enlargement \(Q=(65/64)P\). The proof first shows that every rival lies strictly inside \(Q\).

Indeed, a maximizing face of the gauge of \(Q\) has exactly the same closed contact cone as for \(P\), because both polygons are centered at the origin and differ by a common dilation. If a rival reaches the complement of \(Q\), a supporting point in one such cone must reach the enlarged cap. The verifier excludes this event on every cone. At rows 2, 5, 6, 7 and 9 it checks the enlarged cap directly. The other thirteen rows use the smaller reference caps, giving stronger exclusions in the same cones. The initial farthest-point and coarse supports come from the earlier 2.30 and 2.27 certificates. [Simultaneous face argument](204-face-cones.md) · [Conditioned monopole](208-conditional-monopole.md) · [Starting caps](208-fitted-polygon.py)

A further test restores the reference right cap \(x<719/128\). Maximizing \(x\) over a rival gives an axial supporting contact. By reflection assume \(y\ge0\). Inside the corresponding reference face cone, the completed physical check already excludes the reference cap. On its complement the contact must lie above the cone's upper edge, since the lower edge inequality holds throughout \(x>0,\ y\ge0\). Check this remaining region inside \(Q\) with an outward pad on the upper cone edge. Both tests include that edge.

## The comparison graph

On the interval from \(-9/2\) to \(179/32\), the spline knots are the endpoints, the interior quarter-integers, and the interior breakpoints of the 2.21 convolution spline. Its initial height and slope are \(28140/32768\) and \(27844/32768\). On each of the 65 intervals its second derivative is the corresponding signed integer in the coefficient table divided by 32,768. Integrate each constant second derivative twice, preserving the height and first derivative at each knot. Continue the end quadratics to the relaxed axial faces and call this reference graph \(S\). The final support is \(Y(x)=S(x)-\max(x-179/32,0)^2/8\). This increases the forced positive curvature at contacts in the short interval next to the front cap. Every second derivative of the resulting graph is nonpositive. [Rational coefficient table](223-spline.json) · [2.21 convolution spline](216-curved-graph.md)

At a nonnegative maximum of \(y-Y(x)\) on a matching rival, put \(v=(-Y',1)\) and \(\tau=(1,Y')\). The supporting-line separation, the tangent and normal derivative symbols, and the infinite Fourier tails are checked outward on each full polar box. On each applicable one-sided spline panel, the contact must satisfy
\[
 U=U_\tau=0,\qquad U_{\tau\tau}=sU_v,\qquad
 s\ge\frac{-Y''}{1+(Y')^2}.
\]
This follows by differentiating the local zero graph at a regular contact and by second-order Taylor expansion at a singular one. The complete argument and its curved-normal interval enclosure carry over from the 2.21 graph. Its strict support separation also places the native disk inside the reflected graphs. [Curved-contact proof](216-curved-graph.md)

The 164 preliminary pieces closed on 987,052 polar boxes through depth 11. The axial trim closed on 91 boxes through depth 5.

The physical abscissa partition uses the spline knots, the reference axial endpoints and the interior multiples of \(1/8\). Its 99 inner panels check possible upper contacts in \(P\). A complementary calculation covers \(Q\setminus P\) to the restored right cap, using 100 panels. On an inner abscissa panel the upper edge of \(P\) has height \(\min_i(c_i-u_i x)\) over the reference upper rows. The complementary verifier keeps all polar boxes whose upper ordinate reaches an outward lower bound on this height. It keeps the full vertical range on the additional leftmost panel. The graph height is positive on the abscissa range, so the upper rows control membership at any upper contact. The two tests overlap along the reference boundary and either may test a larger region.

For each quarter-integer \(t\) from \(-5\) to \(6\), take the reference upper tangent \(y\le S(t)+S'(t)(x-t)\) and its reflection. Since \(Y\le S\), concavity of \(S\) places the entire curved enclosure in the intersection of these half-planes with \(Q\). On this rational polygon the exact cut-cell test at mesh \(1/24\) gives two even modes and zero odd modes through one on 16,904 upper cells. Distinct matching obstacles would produce a discrepancy chamber with two independent real quadratures at one and a strictly lower ground state. Extending these trials by zero would give three modes through one. [Parity count](205-symmetric-count.md)

The principal graph checks closed on 1,022,986 boxes through depth 12. The 99 panels use 106 pieces because panel 96 is divided into eight closed rational subintervals. The 100 complementary panels closed on 74,805 boxes through depth 7. All four stages together checked 2,084,934 boxes, with zero unresolved leaves.

The spline was found by optimizing a piecewise-quadratic graph against sampled conditioned-monopole margins. A local linear program varied its height, slope and curvature together. At the former limiting abscissa \(x=35/16\), the fitted height drops by about 0.00170 while the slope changes from −0.24756 to −0.28374 and the second derivative from −0.09375 to −0.13150. The certificate uses the rationalized spline and independently verifies every tested separating inequality. [Verifier](223-curved-refinement.py) · [Preliminary weights](223-pre-weights.json) · [Graph weights](223-graph-weights.json)

Run the complete certificate from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/223-curved-refinement.py
```

The default checks the rational panel identities, replays the farthest-point and coarse supports, then checks the eighteen preliminary face checks, the axial trim, both graph regions and the spectrum. Use `--row I` with optional `--strip J` and `--part N` for individual face pieces. The options `--panel I` and `--band I` replay an inner or complementary graph panel. Use `--panel 96 --part N` for one of its eight subintervals. The remaining independent stages are `--geometry`, `--coarse`, `--trim` and `--spectrum`. Every native obstacle in a smaller disk also fits in the certified disk, including the closed-circle endpoint by the trace dilation limit.
