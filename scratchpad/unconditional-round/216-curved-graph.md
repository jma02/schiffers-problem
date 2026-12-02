# Curved supporting graphs for a single traveling wave

A bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls is uniquely determined by the complete complex far field from one prescribed traveling plane wave if it fits in a closed disk of radius \(221/(100k)\). Matching rivals may be disconnected and have unrestricted size and location. The 164 face pieces of the preliminary polygon closed on 869,583 polar boxes through depth 10. The 97 curved graph panels closed on 515,870 boxes through depth 11. All 1,385,453 boxes were processed with zero unresolved leaves, and the final spectral comparison gives at most two modes through one.

Scale the wavenumber to one and take the incidence in the positive horizontal direction. The preliminary polygon \(Q\) relaxes the eighteen supports of the 2.20 fitted polygon. Add \(112/1024\) to each axial cap, \(80/1024\) to the cap with upper normal \((-1,1)\), and \(64/1024\) to each other cap. The final trim of the old polygon is omitted in \(Q\). If a rival reaches outside \(Q\), choose a point maximizing the largest normalized face inequality. At that point an active face gives a supporting line and the inequalities of its face cone. The verified polar exclusions cover all eighteen cones, including their boundaries. [Simultaneous face proof](204-face-cones.md) · [2.20 support table](208-conditional-monopole.md)

## A support with known curvature

From the 2.20 polygon, including its old trim, take the oblique upper rows \(u x+y\le c\) with \(-3/4\le u\le3/8\). Let \(L(x)=\min(c-ux)\) over just these rows and set
\[
              Y(x)=\frac12\int_{x-1}^{x+1}L(t)\,dt+\frac{11}{512}.
\]
This concave graph has a continuous first derivative. Its second derivative is constant on each interval between the breakpoints of \(L\) shifted by \(\pm1\). The values of \(Y,Y'\), and the one-sided values of \(Y''\) at rational abscissas are rational. Integrating the original affine pieces by the trapezoid formula is exact.

Consider a compact rival \(K\subset Q\) that meets the upper graph or lies above it. Select \((x,y)\in K\) maximizing \(F(x,y)=y-Y(x)\). Then \(F(x,y)\ge0\), and the line with normal \(v=(-Y'(x),1)\) through this point supports the entire rival. Indeed, \(F\) is convex, so \(F(z)\ge F(x,y)+v\cdot(z-(x,y))\) for every \(z\). The verifier checks on each abscissa panel that \((Y-xY')/|v|>5/2\). At each abscissa in the native disk, canceling the horizontal term of the strict tangent bound places the disk point strictly below the graph. The support line at the selected point strictly separates the native disk from the exterior supporting half-plane. The native field agrees with the rival field on the exposed side of its local wall.

Write \(\tau=(1,Y')\). At this contact the native total field \(U\) satisfies
\[
    U=U_\tau=0,\qquad U_{\tau\tau}=sU_v,\qquad
    s\ge\frac{-Y''}{1+(Y')^2}.
\]
When a real quadrature has a nonzero gradient, its analytic zero graph \(y=W(x)\) agrees locally with the wall. The function \(W-Y\) has a local maximum, so \(W'=Y'\) and \(W''\le Y''\). Differentiation along the wall gives \(U_{\tau\tau}=-W''U_y\) and \(U_v=(1+(Y')^2)U_y\). At a panel endpoint the second-derivative bound holds on each side separately. When the full gradient vanishes, Taylor expansion along the \(C^1\) zero wall gives \(U_{\tau\tau}=0\), which allows any finite \(s\) above the indicated lower limit. Reflection of the incident experiment in the horizontal axis supplies the lower-graph proof for the same obstacle class.

## Outward bounds for varying normals

The abscissa subdivision includes every breakpoint and each interior multiple of \(1/8\) between the two axial caps. On one closed panel, bound \(-Y'\) on the intersection of the panel with each full polar box, using its affine dependence on \(x\). Write this resulting interval as \(N\). For \(v=(N,1)\) the actual polar coefficients in the derivative symbols lie in
\[
      \beta=\cos\theta-N\sin\theta,\qquad
      \eta=-\sin\theta-N\cos\theta.
\]
Right of \(-21/8\), the verifier also uses the tighter guard \(-x+|y|<665/128\). The verified upper and lower row 11 bounds \(-3x/4+|y|<575/128\) imply it for \(x\ge-45/16\). The interval tests use these coefficients and the same enclosed \(N\) in the incident normal derivative. Tail coefficients are bounded by the largest normal length on the entire panel. The row selection uses a single nominal normal at the panel midpoint. Every accepted separating inequality uses the interval normal. The conditioned-monopole test starts its curvature range at an exact dyadic lower bound for \(s/(1+s)\) and checks both endpoints of each accepted subinterval. It retains all positive angular orders through 24 and bounds the infinite tail. [Curved-graph verifier](216-curved-graph.py) · [Affine monopole certificate](208-conditional-monopole.md)

A finite collection of tangents bounds the spectrum of the curved region from above in eigenvalue count. For each half-integer \(t\) from \(-5\) through \(6\), concavity gives \(Y(x)\le Y(t)+Y'(t)(x-t)\) for every real \(x\). These rational half-planes, their reflections, and the preliminary polygon give the cut-cell checker a rational polygon containing the entire curved region. The exact parity bounds at mesh \(1/24\) are two even modes and zero odd modes on 16,874 upper cells. A bounded discrepancy would supply two independent real Dirichlet modes at one and a strictly lower ground state. Extending these modes by zero contradicts the count on the enclosing polygon. [Cut-cell count](205-symmetric-count.md)

## Independent fitted-polygon endpoint

At \(kR\le881/400=2.2025\) a separate straight-line certificate suffices. Starting with the 2.20 polygon, increase caps numbered \(0,2,4,6,7,13,14,16\) by \((16,3,2,2,3,2,8,4)/1024\), respectively. Apply the simultaneous scaled-polygon argument to its eighteen primary rows, then check its inherited trim against all those rows. The additional upper supporting lines are
\[
  -\tfrac54 x+y < 6124/1024,\quad
   \tfrac32 x+y < 10526/1024,\quad
   3x+y < 18694/1024 .
\]
Each line is checked against the eighteen strict primary supports, the trim, and their reflections. The 164 primary pieces and one trim check closed on 1,145,877 polar boxes, reaching depth 12. The three further supports closed on 2,625 boxes, reaching depth 6. The resulting cut-cell comparison at mesh \(1/44\) gives \([2,0]\) on 55,138 upper cells. The default command replays all 168 exclusions and the exact spectrum.

For both endpoints the native disk may have arbitrary center. Translation to the origin and rotation of the incidence direction preserve the comparison. Containment in the larger reporting disk gives the same bound for every smaller radius. The coarse strict enclosure and the radial cutoff at 32 use the earlier bounds verified at 2.27 and 2.30. All subsequent traces for each endpoint use that endpoint's rational radius. [Initial enclosure](204-face-cones.md) · [Circle-touching limit](208-conditional-monopole.md)

Run either verifier from the repository root. The first command replays the curved graph at \(221/100\); the second replays the straight-line polygon at \(881/400\).

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/216-curved-graph.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/216-shared-supports.py
```

The defaults begin with the inherited farthest-point exclusion and the two coarse-support verifiers, also available as `--coarse`. Both accept `--row I`, optional `--strip J` and `--part N`, and `--spectrum`. The curved verifier accepts `--panel I`. The straight-line verifier offers `--trim` and `--bevel I`. The multiplier arrays choose witnesses. Each selected witness and its Fourier tail are bounded outward in the execution.

## Diagnostic at 2.22

The first loss found among the selected low-margin sites is on graph panel 68, \(69/32\le x\le 9/4\). At \(x=35/16\) its graph has \(Y=894631/262144\), \(-Y'=507/2048\), and \(-Y''=3/32\). The minimum physical curvature coordinate is \(\rho=393216/4844569\). At this coordinate, floating-point optimization of the order-16 homogeneous matrix gave smallest eigenvalues of approximately \(0.0637\) at 2.21, \(0.0013\) at 2.2125, and \(-0.1924\) at 2.22. The released outward contact tests at five fine boxes on the same panel excluded them at 2.211 and left all five unresolved at 2.212. With the normal and curvature held fixed at 2.22, moving the model contact upward by \(1/32\) gave a positive optimization margin of about \(0.0124\) at this site. These local results identify a contact bound for further work. An unresolved box permits no conclusion about a physical rival.

The spectral side allows a local change at this site. Lift the entire arc on \([69/32,9/4]\) by \(1/32\), preserving its slope and curvature there. Start with the old upper tangent lines moved down by \(1/256\). Move each line back up just enough to contain the lifted arc, reflect the lines, and retain the preliminary polygon. Every cap is rational because the maximum of an affine functional on the quadratic arc occurs at an endpoint or at its rational stationary point. This polygon contains the radius-2.22 disk and the lifted arc. Its exact upper counts are two even modes and zero odd modes on 16,872 upper cells. On the same mesh, moving the other lines down by only \(1/512\) gave an inconclusive odd-mode bound of one. To obtain uniqueness at 2.22 one still needs wall exclusions for that radius, including where the raised arc joins the other supports. [Reproduce the spectral check](222-local-lift.py)
