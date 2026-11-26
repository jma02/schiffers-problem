# A diameter threshold for the first one-wave ambiguity

Fix one traveling plane wave at wavenumber \(k>0\) and its complete complex far field in dimension \(n\ge2\). If two distinct admissible smooth sound-soft solids with connected exterior have these data, their discrepancy contains a connected Dirichlet chamber \(C\) with \(\lambda_3(C)\le k^2\). The real and imaginary parts of its native total field supply two independent modes at \(k^2\). Its positive ground state lies strictly below them. The same spectral condition holds for each bounded nonzero chamber charged by the single-wave comparison tree. In the plane every such chamber satisfies
\[
                         k\,\operatorname{diam}(C)>7.47 .
\]
In three dimensions \(k\,\operatorname{diam}(C)>\pi\sqrt7\). Both bounds allow nonconvex chambers, irregular interfaces, and candidates with several material components. [Discrepancy and path witnesses](one-candidate-carries-a-finite-list-path.md) · [Third-eigenvalue and volume condition](third-dirichlet-eigenvalue-finite-list.md)

In particular, if every connected component of the open hidden region of a planar measurement has diameter at most \(7.47/k\), that measurement identifies its obstacle. The hidden region can have arbitrarily large total diameter. If only some components satisfy the test, discard their volumes before applying the tree's volume bound. More explicitly, suppose every charged chamber lies in a bounded open set \(G\), with connected components \(G_i\). Let \(I\) contain just those components whose diameters exceed the relevant threshold divided by \(k\). With \(W_{n,k}=k^{-n}\min_{|V|=1}\lambda_3(V)^{n/2}\), a list of \(L\) candidates satisfies
\[
 \lceil\log_2L\rceil\ \le\ \sum_{i\in I}\left\lfloor |G_i|/W_{n,k}\right\rfloor.
\]
A path realizing the lower bound on depth gives disjoint charged chambers, each connected and costing at least \(W_{n,k}\). For example, the open interior of the complement of the measured unbounded nonzero chamber contains every such charge.

## The convex hull gives a dimension-independent method

Write \(D=\operatorname{diam}(C)\), \(K=\operatorname{int}\operatorname{conv}(\overline C)\), \(\nu=n/2-1\), and let \(j_{\nu,1}\) be the first positive zero of \(J_\nu\). The hull contains \(C\) and still has diameter \(D\). The strict fundamental gap inequality on the full-dimensional convex domain \(K\) gives
\[
 k^2\ \ge\lambda_3(K)\ \ge\lambda_2(K)
 > \lambda_1(K)+3\pi^2/D^2
 \ \ge\ j_{\nu,1}^2\bigl(|B_1|/|K|\bigr)^{2/n}+3\pi^2/D^2 .
\]
The last step is Faber–Krahn. The isodiametric inequality \(|K|\le |B_1|(D/2)^n\) therefore gives the all-dimensional explicit test
\[
                       kD>\sqrt{4j_{\nu,1}^2+3\pi^2}.
\]
It gives \(7.26233\ldots\) in the plane and \(\pi\sqrt7=8.31187\ldots\) in space. Known upper bounds for both the volume and diameter of the convex hull can be used in the preceding, stronger inequality. [Andrews and Clutterbuck, fundamental gap](https://arxiv.org/abs/1006.1686) · [Amato, Bucur and Fragalà, rigidity and quantitative gap](https://arxiv.org/abs/2407.01341)

## Two polygonal enclosures give the planar improvement

Normalize \(D=1\). Orient a regular hexagon \(H\) with its six vertices at angles \(j\pi/3\), centered at zero, of inradius \(1/2\) and circumradius \(1/\sqrt3\). Every diameter-one set fits inside \(H\) after a rigid motion. Indeed, on three successive unit directions \(u_i\) spaced by \(\pi/3\), let \(m_i\) be the midpoints of the scalar projection ranges. Rotating the three directions by \(\pi/3\) reverses the sign of \(m_0-m_1+m_2\), since the next midpoint is \(-m_0\). For some rotation the three midpoints consequently agree with the projections of a single center, using \(u_0-u_1+u_2=0\). The three centered unit-width strips enclose the set and intersect in \(H\). [Pál's universal hexagon in the Lebesgue covering problem](https://arxiv.org/abs/1502.01251)

Write \(e_j=(\cos(j\pi/3),\sin(j\pi/3))\) for the directions of the hexagon's vertices. From each opposite pair of directions one can choose a sign such that \(x\cdot e_j\le1/2\) throughout \(C\), since the sum of the two opposite support values is at most one. Up to hexagon symmetries, the three chosen directions are either \(S=\{5,0,1\}\) or \(S=\{0,2,4\}\). Hence \(C\) is contained in one of two open polygonal enclosures
\[
             P_S=H^\circ\cap\bigcap_{j\in S}\{x:x\cdot e_j<1/2\}.
\]
Openness of \(C\) permits strict inequalities. Both polygons are symmetric about the horizontal axis. Their reflection-even Dirichlet spectrum below \(7.47^2\) contains at most two modes, counted with multiplicity. Indeed each even subspace embeds by zero extension into the even subspace of the radius-\(1/\sqrt3\) disk. In that disk the third even eigenvalue is \(3\min\{j_{2,1}^2,j_{0,2}^2\}>75\), by separation in polar coordinates. The first radial mode and first cosine dipole account for the two lower modes. [Disk Bessel-zero brackets](../Schiffer_Ansh/scratchpad/soft-angular-threshold-margin.md)

The first odd eigenvalue of \(P_S\) equals the first Dirichlet eigenvalue of its upper half, by odd reflection. The accompanying certificate places both of these strictly above \(7.47^2\). Thus each whole polygon has at most two eigenvalues at or below this threshold. Domain monotonicity gives \(\lambda_3(C)>7.47^2\) in the normalized geometry.

## Finite certificate for the two upper halves

Use the equilateral grid of side \(h=1/(m\sqrt3)\) on \(H\), with \(m=112\). Label a grid vertex by integers \((i,j)\) in the basis \(h(1,0),h(1/2,\sqrt3/2)\). The upper half of \(H\) has \(j\ge0\) and \(\max(|i|,|j|,|i+j|)\le m\). Keep a triangle whenever, for each of the three cuts, at least one of its vertices lies in the retained closed half-plane. Their union covers the open upper half of \(P_S\). Indeed an affine functional reaches its minimum at a vertex. Taking the interior of the union gives an open outer approximation \(T_S\). Every point of the open half-polygon has a neighborhood in that union. The comparison also works if a union has components touching only at vertices, by applying the triangle estimate on each component.

On \(T_S\), the Crouzeix–Raviart first discrete Dirichlet eigenvalue \(\lambda_h\) gives
\[
                \lambda_1(T_S)\ \ge\ \frac{\lambda_h}{1+0.1893^2h^2\lambda_h}.
\]
For this mesh the discrete matrix after division by the diagonal mass is exactly \(12m^2(4I-A)\), where \(A\) is adjacency on interior edges sharing a triangle. Indeed each triangle has area \(\sqrt3 h^2/4\), and its basis functions are one minus twice the opposite barycentric coordinates. The three local squared masses are one third of the area, their mutual mass products are zero, and local stiffness entries are \(4/\sqrt3\) on the diagonal and \(-2/\sqrt3\) off it. Boundary edge values are set to zero. [Liu, guaranteed eigenvalue bound](https://www.sciencedirect.com/science/article/abs/pii/S0096300315003628) · [Explicit triangle interpolation constant and bound](https://www.sciencedirect.com/science/article/pii/S0022039623006009)

In both cases there are 54,218 interior edges. For \(\tau=55.808\) the verifier constructs a positive integer vector \(w\) and checks all entries of \( [12m^2(4I-A)-\tau I]w\) are strictly positive, using integer arithmetic after clearing denominators. The symmetric matrix has nonpositive off-diagonal entries and is then positive definite. For instance, scale rows and columns by \(w\) to obtain a strictly diagonally dominant symmetric matrix with positive diagonal. Thus \(\lambda_h>55.808\), and
\[
       \sqrt{\frac{55.808}{1+0.1893^2\,55.808/(3\cdot112^2)}}>7.4702>7.47.
\]
The conjugate-gradient iteration only searches for the integer vector. All inequalities on that vector are checked independently of convergence, roundoff, or the choice of integer candidate.

Run the [certificate verifier](verify_chamber_diameter.py) with `python3 scratchpad/verify_chamber_diameter.py` from the repository root. It requires NumPy for the search step.


On running the verifier, the two minimum integer entries of \(w\) were 21,813 and 19,528. The corresponding minimum cleared residuals were 38,364,301,824 and 51,700,912,128.

For scale, a planar Reuleaux triangle of diameter \(7.47/k\) has area \((\pi-\sqrt3)(7.47/k)^2/2>2.15\pi j_{0,1}^2/k^2\); its minimum enclosing disk has \(kR=7.47/\sqrt3>4.30\). A hidden region known to lie within this triangle passes the diameter test even though its area and circumradius exceed the explicit two-nodal-volume and first-disk-dipole thresholds. This is a comparison of enclosure certificates and does not require realizing a Reuleaux triangle as an exact hidden set.

The punctured disk of radius \(j_{1,1}/k\) carries the zero-free, independent Dirichlet pair \(J_1(kr)e^{i\theta}\). Removing the origin preserves its Dirichlet form since a point has zero planar Sobolev capacity. Its diameter gives \(kD=2j_{1,1}=7.66341\ldots\). Thus a universal lower bound that uses only these local chamber hypotheses cannot exceed this value. This Bessel solution extends across the entire plane and decays at infinity. A physical total with a traveling incident plane wave has different asymptotics. Global uniqueness for arbitrary large enclosures requires additional information.

The diameter-constrained optimization of ordered Dirichlet eigenvalues has an attained minimum among convex bodies of constant width. Bogosel, Henrot and Lucardesi study the local behavior of the disk and numerical minimizers. The certificate here gives a global lower bound for the third eigenvalue and needs no identification of an optimizing body. [Diameter-constrained Dirichlet shape optimization](https://arxiv.org/abs/1801.01417)
