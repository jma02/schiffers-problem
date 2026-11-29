# Exact prescribed-frequency central doublets near the band 16, 18 and 20 insertions

Take each printed wall as an exact decimal Fourier polynomial $s_*(t)=j+h(t)$, where $s=k|x|$, $j=j_{1,1}$, and $k=12.092744389588$. For each wall there is a real perturbation
$$
s(t)=s_*(t)+d_0+d_c\cos(2t)+d_s\sin(2t)
$$
whose central Dirichlet eigenvalues satisfy $\lambda_2=\lambda_3=1$ in dimensionless coordinates, hence $\lambda_2=\lambda_3=k^2$ in physical coordinates. The table gives rigorous upper bounds, rounded outwards. The Hausdorff distance is in physical coordinates.

| Printed wall | $\lVert h\rVert_\infty$ | Complex trial trace $e$ | $\sqrt{d_c^2+d_s^2}$ | $\lvert d_0\rvert$ | Physical Hausdorff distance |
|---|---:|---:|---:|---:|---:|
| [Band 16, grid 288](counterexample_peripheral_band16_288.json) | 0.007022 | $8.404\,10^{-16}$ | $3.362\,10^{-14}$ | $5.883\,10^{-14}$ | $7.645\,10^{-15}$ |
| [Band 18, grid 224](counterexample_peripheral_band18_224.json) | 0.007008 | $6.862\,10^{-16}$ | $2.745\,10^{-14}$ | $4.803\,10^{-14}$ | $6.242\,10^{-15}$ |
| [Band 18, grid 320](counterexample_peripheral_band18_320.json) | 0.007008 | $7.276\,10^{-16}$ | $2.911\,10^{-14}$ | $5.093\,10^{-14}$ | $6.618\,10^{-15}$ |

The enclosed doublet concerns the interior of the insertion. For the two band-20 insertions and the surrounding thirteen-obstacle geometry, a [subsequent continuation argument](complex-wall-escape-for-the-band20-doublets.md) proves the exterior plane-wave trace on each enclosed doublet is nonzero somewhere.

## Rational data for the printed walls

The [trial coefficients](counterexample_peripheral_band_doublet_trials.json) come from the second column of the order-44 Fourier–Bessel elimination at zero displacement, with the wall exactly as printed in the corresponding file. The [checker](counterexample_peripheral_band_doublet_certificate.py) reads these decimal coefficients as rationals. Its [Laurent series calculation](counterexample_peripheral_dipole_certificate.py) verifies the bounds uniformly in angle. Reproduce all enclosures with standard Python from the repository root.

~~~sh
python scratchpad/counterexample_peripheral_band_doublet_certificate.py
~~~

The trial $F$ has fundamental component $J_1(s)e^{it}$. Let $H$ be the sum of the absolute values of all real Fourier coefficients of $h$, and let $E$ be the exact rational upper bound computed for $\|F(j+h(t),t)\|_\infty$. For each row $H$ and $E$ are bounded by the second and third columns. On $|s/J-1|\le0.0025$, $J=3.8317059702075123156$, the checker bounds the modulus of the radial derivative of $F-J_1(s)e^{it}$ by $D<0.000771$ in all three rows. The wall Laurent substitution uses the smaller radius $0.0024$. The calculation includes the errors from the replacement $|J-j|<10^{-18}$, Bessel truncation, polynomial evaluation and coefficient rounding. The existing order-44 checker for the earlier candidate retains its original bounds.

## Enclosing an exact doublet at the prescribed frequency

We use the [two-eigenline enclosure for the original insertion](exact-doublet-within-the-peripheral-candidate.md). The following bounds account for the larger wall amplitude. Set $\rho=40E$. Every unit real quadrature of $F$ has norm above $0.9$ by orthogonality of its fundamental component on $1<s<2.3$. Harmonic lifting of the trace costs at most $7E$ in $L^2$, by the maximum principle and the area bound. Spectral projection onto $[1-9E,1+9E]$ is injective on the corrected two-dimensional trial space. Comparison with disks of radii $j\pm0.01$ isolates the second and third levels throughout. Changing the mean by $\pm30E$ bounds the base eigenvalues by domain dilation, since $(1\pm30E/(j+0.01))^2$ strictly bracket $1\pm9E$. Thus for each $(d_c,d_s)$ in the disk of radius $\rho$, a unique continuous choice of mean pins the average of the two levels to one, with $|d_0|\le B=\rho+30E$.

On the perimeter write $d_c+id_s=\rho e^{2i\varphi}$, $u=t-\varphi$. Use the two exact trial energies $\kappa_\pm^2$, with $\kappa_\pm=1-(d_0\pm\rho/2)/j$. For the respective real and imaginary quadratures $F_\pm$ of $e^{-i\varphi}F$, add the third harmonics
$$
G_\pm(s,t)=F_\pm(\kappa_\pm s,t)
-\frac{\rho J_1'(j)}{2J_3(j)}J_3(\kappa_\pm s)\chi_\pm,
\qquad (\chi_+,\chi_-)=(\cos3u,\sin3u).
$$
The fundamental radial shift has leading value $y_0=\rho(\cos2u\mp1/2)$, with $y_0\cos u=\rho\cos3u/2$ for the plus branch and $y_0\sin u=\rho\sin3u/2$ for the minus branch. Put
$$
a=(B+\rho/2)/(J-10^{-18}),\quad
b=a(H+B+\rho),\quad Y=3\rho/2+b,\quad T=H+Y .
$$
Then $a$ bounds $|\kappa_\pm-1|$, $b$ bounds the difference between $y_0$ and the actual shift $\kappa_\pm s-s_*(t)$, and $T$ bounds distance from $j$ along the radial integration segment. The Bessel equation gives $J_1''(j)=-J_1'(j)/j$. Combined with $|J_1'''|\le1$, this bounds the radial slope error by
$$
D+T(0.41/(J-10^{-18})+T).
$$
Since $J_3(j)>0.4$, $|J_3'|\le1$, and $|J_1'(j)|<0.41$, each $G_\pm$ has trace at most
$$
E_* = E +Y[D+T(0.41/(J-10^{-18})+T)] +0.41b
        + (0.41\rho/2)T/0.4 .
$$
In all three rows the verifier gives $E_*<0.03266\rho$. Both trials still have $L^2$ norm above $0.9$, by the same annulus bound and $|\kappa_\pm-1|<10^{-9}$. Lifting their traces therefore locates an eigenvalue within $(1+a)^2\,7E_* /(0.9-7E_*)<0.2540\rho$ of each center. The centers are separated by more than $0.5219\rho$. This gives two simple perimeter eigenvalues and a nonzero projection of the plus corrected trial onto the second eigenline. That continuous projected vector reverses sign as $\varphi$ goes from $0$ to $\pi$. A real line bundle on a disk restricts to an orientable bundle on its perimeter, so the two levels must meet in the interior. Their pinned mean is one. The physical displacement bound is $(B+\rho)/k=110E/k$.

## The fitted physical walls

The independently fitted degree-40 walls use the same owners as their corresponding degree-18 records. Their own decimal wall arrays define different domains. The direct enclosure above also holds on the degree-40 walls. A tighter enclosure uses the explicitly stored rational three-control offset $c=(c_0,c_c,c_s)$ to construct a second trial on $s_*+c_0+c_c\cos 2t+c_s\sin 2t$. The per-row physical distance from the original printed wall is bounded by $(|c_0|+\sqrt{c_c^2+c_s^2}+110E_{\rm centered})/k$.

| Fitted insertion | Direct trial trace upper bound | Physical doublet distance using direct trial | Physical doublet distance using a centered trial |
|---|---:|---:|---:|
| [Band 16, grid 288, degree 40](counterexample_peripheral_band16_288_fit40.json) | $9.845\,10^{-16}$ | $8.956\,10^{-15}$ | $6.313\,10^{-15}$ |
| [Band 18, grid 224, degree 40](counterexample_peripheral_band18_224_fit40.json) | $2.125\,10^{-13}$ | $1.933\,10^{-12}$ | $7.522\,10^{-14}$ |
| [Band 18, grid 320, degree 40](counterexample_peripheral_band18_320_fit40.json) | $9.205\,10^{-16}$ | $8.374\,10^{-15}$ | $1.2930\,10^{-16}$ |

### Exact exclusion for the printed degree-40 band-18 fit at grid 224

Let $c$ be the offsets of this row, approximately $(4.401\,10^{-14},7.673\,10^{-13},-1.970\,10^{-13})$ in the dimensionless radial variable. The checker proves a trace bound $E_{\rm centered}<6.664\,10^{-16}$ at the recentered wall. In the two quasimodes from the previous section, set $d_0=-c_0$ and $\rho=\sqrt{c_c^2+c_s^2}$, choosing the angle to give the reverse traceless displacement. Both trials now lie on the **original printed fitted wall**. Mean pinning is unnecessary for this evaluation. If $\rho/2>|d_0|$, the squared trial frequencies lie on opposite sides of one. Write $\eta_E=(1+a)^2 7 E_* /(0.9-7E_*)$. Min–max isolation and the two trial intervals give
$$
1-\lambda_2\ \ge\ \frac{d_0+\rho/2}{j}(2-a)-\eta_E,\qquad
\lambda_3-1\ \ge\ \frac{2(\rho/2-d_0)}{j}-\eta_E .
$$
The verifier uses rational upper and lower bounds on $\rho,j$. Both lower bounds are positive, with $1-\lambda_2>1.3940\,10^{-13}$ and $\lambda_3-1>1.8535\,10^{-13}$.

For any radial graph at distance at most $\epsilon (j-0.01)$ from the printed graph in dimensionless sup norm, domain dilation bounds it between $(1-\epsilon)\Omega$ and $(1+\epsilon)\Omega$. Choose $\epsilon$ equal to one third the smaller certified spectral margin. Dirichlet scaling keeps $\lambda_2<1<\lambda_3$. In particular **every physical radial perturbation of at most $1.4685\,10^{-14}$ still excludes $k^2$** for this stored fit. Equality of the two full far fields would, by exterior uniqueness and continuation, give zero trace of the native total field on the insertion. That field solves Helmholtz throughout the insertion, so the spectral exclusion would force it to vanish there. Unique continuation would then force the total field to vanish in the exterior, contradicting the incoming plane wave. This particular printed insertion therefore has a different full far field from the native configuration. The separate existence enclosure places a doublet within $7.522\,10^{-14}$ physical distance.

### The final grid-320 fit and the refined degree-18 trials

For the [preferred grid-320 fit, degree 40](counterexample_peripheral_band18_320_fit40.json), the refined dimensionless center offset is approximately $(2.4483,11.6630,-2.7778)\,10^{-16}$. Its physical displacement is below $1.19391\,10^{-16}$. The rational trace verifier gives $E_{\rm centered}<1.0890\,10^{-18}$. Thus **an exact prescribed-frequency central doublet lies within $1.2930\,10^{-16}$ physical distance**. Applying the reverse displacement proves the printed wall itself excludes the prescribed energy. The same two calculations apply to the refined degree-18 witnesses below. Upper bounds are rounded upwards and lower bounds downwards.

| Exact printed wall | Lower bound on $1-\lambda_2$ | Lower bound on $\lambda_3-1$ | Physical radial exclusion radius | Physical distance upper bound to a doublet |
|---|---:|---:|---:|---:|
| [Band 16, grid 288, degree 18](counterexample_peripheral_band16_288.json) | $2.2930\,10^{-16}$ | $1.5482\,10^{-16}$ | $1.6310\,10^{-17}$ | $9.331\,10^{-17}$ |
| [Band 18, grid 224, degree 18](counterexample_peripheral_band18_224.json) | $2.6108\,10^{-17}$ | $2.2170\,10^{-16}$ | $2.7503\,10^{-18}$ | $7.652\,10^{-17}$ |
| [Band 18, grid 320, degree 18](counterexample_peripheral_band18_320.json) | $9.2257\,10^{-18}$ | $2.0986\,10^{-16}$ | $9.7188\,10^{-19}$ | $7.133\,10^{-17}$ |
| [Band 18, grid 320, degree 40](counterexample_peripheral_band18_320_fit40.json) | $1.1628\,10^{-16}$ | $3.7186\,10^{-16}$ | $1.2249\,10^{-17}$ | $1.2930\,10^{-16}$ |

The [refined trial generator](counterexample_peripheral_precise_trial.py) begins with the zero-offset 44-mode elimination. It evaluates a Taylor expansion of the Bessel equation about $J$ in extended precision, eliminates all angular outputs except $\pm1$, and adjusts the three radial controls against the resulting three real residuals. All complex coefficients and offsets used in the proof are stored as decimal rationals in the witness file. The acceptance calculation uses the full Laurent trace bound, including the modes beyond 44, and is independent of the accuracy of the numerical generator. For verification of the final fit alone, run the following standard-library command.

~~~sh
python scratchpad/counterexample_peripheral_band_doublet_certificate.py --only counterexample_peripheral_band18_320_fit40.json
~~~

## Band 20 at grid 304

For the [degree-40 fitted physical insertion](counterexample_peripheral_band20_304_fit40.json), the refined centered trace is below $1.086\,10^{-18}$. An exact prescribed-frequency doublet lies within **$5.319\,10^{-17}$ physical distance**. The original printed wall satisfies $1-\lambda_2>5.6000\,10^{-17}$ and $\lambda_3-1>1.2164\,10^{-16}$ in scaled variables. Physical radial perturbations of size at most $5.8993\,10^{-18}$ still exclude $k^2$ by the same dilation bound. The direct zero-offset trial on this file by itself certifies a doublet within $5.531\,10^{-15}$ physical distance.

For the [degree-18 insertion with those owners](counterexample_peripheral_band20_304.json), the centered trace is below $1.008\,10^{-18}$, and an exact doublet lies within $4.395\,10^{-17}$ physical distance. Here the reverse mean obeys $-d_0>\rho/2$. Both squared trial frequencies exceed one. The centers are separated by more than twice their spectral radius, so the lower interval encloses $\lambda_2$. In particular
$$
\lambda_2-1\ \ge\ 2(-d_0-\rho/2)/j-\eta_E.
$$
The verifier gives $\lambda_2-1>1.3931\,10^{-17}$. The first eigenvalue remains below one by comparison to the inner disk. Dilation excludes $k^2$ under every physical radial perturbation of size at most $1.4676\,10^{-18}$.
