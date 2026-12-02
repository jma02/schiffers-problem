# How many modes actually fit in the larger enclosure?

Normalize \(k=1\). The seven-support polygon of the \(2.33\) two-candidate proof contains a five-dimensional space in which every nonzero function has Dirichlet Rayleigh quotient strictly below \(173/200=0.865\). The \(2.35\) polygon contains the old polygon (the verifier compares all seven caps at their common normals) and still has at most five Dirichlet eigenvalues at or below one. Thus its count at one is **exactly five**, including multiplicity. This identifies the limitation on the last rival. A single chamber requires only three modes. Refining the spectral computation on this enclosure can never prove that three modes do not fit. This statement is about the polygon and supplies no example of two obstacles with matching data. [Enclosing polygons](206-native.md) · [Trial-space verifier](207-inner-modes.py)

## Testing a curved enclosure at \(kR=2.18\)

For an ellipse centered at \((c,0)\) with semiaxes \(L,B\), a possible rival whose largest elliptic radius is \(t\ge1\) touches the dilated ellipse at \((c+tL\cos\theta,tB\sin\theta)\). Its wall has inward supporting curvature at least
\[
 \frac{LB}{t(L^2\sin^2\theta+B^2\cos^2\theta)^{3/2}}
\]
at a regular contact. This strengthens the nonnegative curvature test for a straight support. The bound follows by writing the two tangent graphs over their common tangent line. At contact the rival's height minus the enclosing graph's height has a local maximum. If its field gradient vanishes, the second tangential derivative also vanishes along its \(C^1\) wall, as in the flat-support proof. [Supporting-wall conditions](197-radius.md)

I tested an ellipse with \(c=0.9,L=5.6,B=3.66\). In an exploratory sweep the additional curvature condition excluded the sampled contacts left by the old \(2.172\) polygon with its support levels increased by \(0.095\). A continuum enclosure does not follow from that sweep. Even if it did, the proposed region is already too large. Intersect the ellipse with the old polygon relaxed by just \(0.035\) at each support. The verifier constructs a three-dimensional trial space of Rayleigh quotient **strictly below \(0.987\)** in this smaller region. The same obstruction holds with the larger relaxation. This rules out using that particular curvature enclosure and a three-mode count to prove uniqueness. The [face-cone certificate](204-face-cones.md) establishes the \(2.18\) result with a different polygon.

## Which contacts still matter at \(kR=2.19\)?

The \(2.18\) polygon's zero-pressure and two-phase tests leave open contacts on three faces at \(2.19\). On nine polar cells surrounding each of the points below, the [positive-curvature checker](207-curvature.py) certifies that a sufficiently curved supporting wall is impossible. These statements cover the full cells and a continuum of curvature parameters, with each face normal fixed. Use \(\tau=(v_y,-v_x)\), \(U_{\tau\tau}=sU_v\) and \(\rho=s/(1+s)\) in this table; the value of \(s\) uses the listed, unnormalized normal \(v\).

| Face normal | Point | Excluded range |
|---|---|---:|
| \((5/16,1)\) | \((27/8,391/128)\) | \(s\ge1/7\) |
| \((-9/32,1)\) | \((-7/16,1785/512)\) | \(s\ge1/3\) |
| \((1,0)\) | \((351/64,0)\) | \(s\ge1/7\) |

The checker constrains the existing real quadratic test to the indicated interval \([\rho_{\min},1]\). Its witnesses still verify both endpoints of every accepted curvature subinterval. Integer comparisons of squared radii and interval determinants with the two angular boundary rays verify that each listed point is strictly inside its initial rectangle. The three calculations close by depths zero, one and two respectively. They leave the smaller-curvature ranges open. A proof for \(2.19\) would still need a global enclosure that handles all contacts and admits fewer than three modes. The trial-space test above eliminates one natural candidate for that enclosure.

## Checking a lower mode count

Take 128 rays from the origin, with rational directions splitting each quadrant into 32 sectors. On each ray round the radial multiplier downward to place a boundary node inside every required half-plane and the ellipse if present. Connect the nodes in cyclic order. Convexity puts the resulting polygon inside the domain. Divide the radial segments into 32 equal parts and triangulate each intervening quadrilateral. The 8,064 triangles have disjoint interiors, positive orientations and integer vertices in a common coordinate unit \(H^{-1}\). Continuous affine functions on this mesh that vanish on its rim extend by zero to the Dirichlet form domain.

A floating-point eigensolve chooses trial vectors only. Round every nodal value to an integer. For a triangle with twice its integer-coordinate area \(d>0\), let \(X_i,Y_i\) denote the sums of the three nodal values of trial \(i\) times the cyclic edge differences in \(y,-x\). Its stiffness and mass entries are
\[
 K_{ij}=\frac{X_i X_j+Y_i Y_j}{2d},
 \qquad
 M_{ij}=\frac{d}{24H^2}
 \left[\left(\sum_p u_{ip}\right)\left(\sum_p u_{jp}\right)+\sum_p u_{ip}u_{jp}\right].
\]
For each target \(\mu\), the checker sums outward integer bounds for every entry of a common positive multiple of \(K-\mu M\). In every row, the upper bound for the diagonal plus the sum of all off-diagonal absolute bounds is strictly negative. Thus the matrix is negative definite on the trial coefficients, proving linear independence and the strict quotient bound throughout the span. The phase and shape of a scattering obstacle play no role in this lower count.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/207-inner-modes.py polygon
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/207-inner-modes.py ellipse
OPENBLAS_NUM_THREADS=1 uv run --offline --with-requirements requirements.txt python -IB scratchpad/unconditional-round/207-curvature.py
~~~
