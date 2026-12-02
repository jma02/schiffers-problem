# A projective monopole exclusion at native radius 2.24

Take unit frequency, native disk center zero and incidence \(e^{ix}\). At native electrical radius \(a=56/25\), a rival cannot have a maximizing upper contact for the fitted graph \(Y\) anywhere in the polar patch below. At the exact interior anchor, a rank-two second moment satisfies all normalized native phase tests, the optical identity and the three complex wall readings in the sense specified below. Every pair of individual quadratic tests misses a common monopole there. A finite family excludes all physical monopoles with a uniform positive margin. A new native-disk uniqueness endpoint would require coverage of the remaining exposed contact regions and a complete enclosure. [Fitted graph](223-curved-refinement.md) · [Patch verifier](230-projective-monopole.py) · [Rank-two witness](230-mixed-column.py)

## Region and certified margin

Use the quadratic spline panel \(69/32\le x\le9/4\), with \(Y''=-4309/32768\). Its interior anchor has
\[
 x_*=\frac{141}{64},\qquad Y(x_*)=\frac{22861270409}{6710886400},
 \qquad Y'(x_*)=-\frac{2996741}{10485760}.
\]
Put \(v=(-Y'(x),1)\) and \(\tau=(1,Y'(x))\). At a maximizer of \(y-Y(x)\) with nonnegative excess, the upper supporting line separates the native disk, and the three complex readings
\[
 C_\rho=(U,U_\tau,(1-\rho)U_{\tau\tau}-\rho U_v)
\]
vanish for some \(\rho\in[28331/262144,1]\). The lower endpoint rounds the panel's curvature bound down. The interval includes the compactified endpoint, and the Taylor contact alternatives include singular zero points. The test covers every position in the specified cells with this varying normal. Reflection gives the corresponding lower exclusion. [Curved-wall regularity and comparison](216-curved-graph.md)

Set \(r_i=5/2+(59/2)i/2^{14}\) and \(\theta_j=\pi(2j/2^{15}-1)\). Take the closed cells \([r_i,r_{i+1}]\times[\theta_j,\theta_{j+1}]\) with \(861\le i\le867\) and \(21579\le j\le21585\). Exact squared-distance comparisons and interval sine and cosine signs locate \((x_*,Y(x_*))\) strictly inside the central cell. The patch remains inside the spline's abscissa panel.

For the complex physical outgoing monopole \(b_0\), choose the common center \(c=-9/8-3i/8\) and homogenize with \(h=(1,\Re(b_0-c),\Im(b_0-c))^t\). Let \(H_j\) be the lower form obtained by completing the positive-order squares for energy row \(j\), using the verifier's real-affine wall multipliers on the relevant curvature subinterval. For every position and curvature above,
\[
 \boxed{\displaystyle \min_{h\in\mathbb R^3\setminus\{0\}}\ \max_j
   \frac{h^t H_j h}{h^t h}>\frac1{64}.}                                      \tag{1}
\]
This holds for the exact completion as well as its conservative tail lower bound. Every physical contact must satisfy \(h^t H_j h\le0\) for each row, contrary to (1).

The row parameters are \(\lambda=L/32\), \(\eta=E/256\), \(\phi=\pi K/256\) for integer triples \((L,E,K)\) in the verifier. The energy is \((1-\eta)D_\phi+(1+\eta)D_{\phi+\pi/2}+\lambda O\), with the signed optical balance \(O=0\). The three complex wall multipliers are real-affine functions of the monopole. Orders 1 through 24 are completed with their positive definite sine and cosine matrices. A fourth-moment Hankel majorant bounds the discarded tail for each of the three homogeneous columns, using \(\|\sum h_i d_i\|^2\le3\sum h_i^2\|d_i\|^2\). Each row's rotated coordinates are then transformed back to common centered physical axes. [Native energies](180-quadrature-budget.md) · [Completion and tails](208-conditional-monopole.md)

To prove (1), divide by a signed coordinate of largest magnitude and cover the three charts \((1,u,v),(u,1,v),(u,v,1)\) on \([-1,1]^2\). A homogeneous quadratic has bidegree at most \((2,2)\) on each chart. Its nine Bernstein coefficients are outward enclosed using the coefficients \((-1,0,1)\) of \(u\) and \((1,-1,1)\) of \(u^2\). Midpoint de Casteljau subdivision propagates lower bounds. A chart box closes when one common row has all nine coefficients above \(3/64\) at both curvature endpoints. The squared norm on each chart is at most three. For fixed row, multiplier and \(h\), the completed energy is concave in \(\rho\), since its negative square costs use positive inverse matrices and the readings are affine in \(\rho\). The subtracted tail majorants are convex in \(\rho\) on \([0,1]\). The same row covers the whole curvature interval. Finite coverage gives the strict minimum in (1). Different chart boxes can use different energy rows. Twelve fixed native energy rows certify the 49 spatial cells. The verifier accepts 463 spatial and curvature subboxes after testing 42,926 projective chart boxes, including intermediate refinements.

## A binary obstruction at the same contact

Set \(\rho=1/8\) at the exact anchor. Then \(s=\rho/(1-\rho)=1/7>-Y''/(1+(Y')^2)\). Construct finite outgoing coefficient columns \(m,g\) through order ten in the cosine and sine convention \(w_0=1\), \(w_n=2\) for \(n>0\). In each, prescribe all orders at least two as the exact dyadics in the verifier. Solve for the monopole and the two first dipoles by Cramer's rule. The right-hand side for \(m\) cancels the incident plane in \(C_\rho\), and that for \(g\) is zero. The determinant stays strictly away from zero. Both columns \(m\pm tg\), each with its incident plane, therefore satisfy the three wall equations exactly for every real \(t\). Their monopoles differ whenever \(t\ne0\).

Give the columns equal probabilities. Choose \(t>0\) by
\[
 t^2=-\frac{O(m)}{\sum_j w_j |g_j|^2}.
\]
Then the optical equality holds exactly in mean. The interval computation gives \(1.0000000055<t^2<1.0000000060\). With \(Q,C\) from the native identities, the explicit averaged coefficients satisfy
\[
 \mathbb E Q+|\mathbb E C|<-1.098.
\]
Indeed \(\mathbb E |b_j|^2=|m_j|^2+t^2|g_j|^2\), \(\mathbb E b_j^2=m_j^2+t^2g_j^2\), and \(\mathbb E b_j=m_j\). Thus the mean energy for **every** real optical multiplier and every normalized phase row \(|\eta|\le1\) is at most this strictly negative quantity. These are averaged inequalities. The strict projective margin (1) excludes a monopole satisfying every individual comparison. [Moment and normalization formulas](180-quadrature-budget.md)

For an arbitrary normalized row, let \(H\) be its completed lower form in **unshifted** coordinates \(h=(1,\Re b_0,\Im b_0)\), allowing any affine wall multipliers and any valid lower completion. Its mean is bounded above by the same negative energy, because the wall corrections vanish at each atom and minimization can only reduce the result. Put
\[
 z=(1,\Re m_0,\Im m_0)^t,\qquad d=(0,t\Re g_0,t\Im g_0)^t,
 \qquad Z=[z\ d],\qquad X=ZZ^t .
\]
The common second moment \(X\) has rank two. In particular the verifier proves
\[
 \lambda_{\min}(H)\ \le\ \frac{\operatorname{tr}(HX)}{\operatorname{tr}X}
 \ \le\ \frac{\mathbb E Q+|\mathbb E C|}
 {1+|m_0|^2+t^2|g_0|^2}<-0.3982 .                                           \tag{2}
\]
This also holds for every convex combination of such rows.

Take any **two** rows \(H_1,H_2\). Each \(B_j=Z^t(H_j+0.3982 I)Z\) is a real two-by-two matrix of negative trace. At \((\cos\theta,\sin\theta)\) its quadratic form equals \(\operatorname{tr}(B_j)/2\) plus the dot product of a fixed two-vector with \((\cos2\theta,\sin2\theta)\). Choose a unit direction whose dot products with both fixed vectors are nonpositive. For example, choose a perpendicular to the first nonzero vector and its sign to handle the other. Both quadratic forms are then strictly negative. Since \(Z\) is injective, \(h=Z(\cos\theta,\sin\theta)^t\ne0\), and both Rayleigh quotients are below \(-0.3982\). Strictness permits perturbation to \(h_0\ne0\) and scaling to a finite monopole \(h_0=1\). Thus any binary choice of normalized rows with one affine wall multiplier per row misses a common monopole at this anchor. This projective exclusion requires at least three separate tests.

Run both certificates from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/230-projective-monopole.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/230-mixed-column.py
~~~
