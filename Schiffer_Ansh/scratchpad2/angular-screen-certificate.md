# A nearly blocked circle excludes a one-wave rival with explicit tolerances

Let \(W\) be a filled \(C^2\) Jordan obstacle sufficiently Hausdorff-close to the unit disk. Take \(7\le k\le7.5357\) and any one traveling incident plane wave. Enclose \(W\) in its concentric disk \(B_R\), with \(R=\max(1,\sup_W|x|)\), and give lengths below in units of \(R\). Let \(K\) be a proposed distinct soft rival with connected exterior. On some circle of normalized radius \(0.465\le b\le0.475\), either of the following geometric tests excludes equality of the far fields.

* At least \(99.99\%\) of directions have a point of \(K\) on their ray at a radius in \([b-0.00005,b+0.00005]\).
* The angular circle has a partition into intervals of lengths at most \(0.000002\) radians. In **each** interval at least one quarter of its angles have a point of \(K\) on their ray between radii \(b-0.00001\) and \(b+0.00001\).

The radii and angular coverage tolerances are fully numerical. The allowable filled-Hausdorff distance for the true wall is qualitative. Arbitrarily many unequal, irregularly spaced material components and additional material anywhere are allowed. The same criteria may use the entire complement of the candidate discrepancy chamber, so true folds can also supply marked directions. The proof below additionally yields a multilayer geometric bound on torsion anisotropy.

## 1. Comparing the low spectrum to the disk cut by a circle

Work in \(B=B_1\), and let \(\Omega\subset B\) be any open chamber, using Dirichlet zero extensions. Write \(f(\theta)=v(b,\theta)\) for the trace of \(v\in H^1_0(\Omega)\). Let \(P\) be the Dirichlet-energy orthogonal projection onto \(H^1_0(B\setminus S_b)\), \(S_b=\{|x|=b\}\). The difference \(v-Pv\) is the harmonic extension of \(f\) in the inner disk and the outer annulus, with zero exterior rim. For Fourier order \(n\) the absolute inner multiplier is at most 1. Outside the circle, the multiplier of order zero is \(\log r/\log b\); every nonzero order has smaller multiplier by convexity of \(\sinh\) on the positive half-line. Integration and Parseval give
\[
 \|v-Pv\|_2^2\le A(b)\int_0^{2\pi}|f|^2\,d\theta,\qquad
 A(b)=\frac{b^2}{2}+\int_b^1(\log r/\log b)^2r\,dr
     =\frac{1-b^2(1+2L)}{4L^2},\quad L=-\log b.
\]
The bound is attained by a constant trace. The radial multiplier of the constant trace increases pointwise with \(b\), so \(A(b)\le A(0.475)<0.198\) on this band.

Suppose \(\lambda_9(\Omega)\le K_0^2\). The span of the first nine orthonormal Dirichlet eigenfunctions satisfies \(\|\nabla v\|_2\le K_0\|v\|_2\). For every unit vector therein,
\[
 \|v\|_\infty^2\le\frac{eK_0^2}{4\pi}.
\]
Indeed Cauchy–Schwarz bounds point evaluation squared by the spectral projector diagonal. For \(s>0\) this diagonal is at most \(e^{sK_0^2}\) times the killed heat kernel diagonal, which is bounded by the free Gaussian \((4\pi s)^{-1}\) by Dirichlet domination. Choose \(s=K_0^{-2}\). The same essential bound holds for the trace by truncation.

Let \(M\) be the angles whose rays hit \(B\setminus\Omega\) in \(|r-b|\le h<b\). Radial integration from a zero gives
\[
 \int_M |f(\theta)|^2\,d\theta
 \le \frac{h}{b-h}\int_{|r-b|\le h}|\partial_r v|^2\,dx.
 \tag{1}
\]
This holds first for compactly supported smooth chamber functions, which vanish at each such hit, and then by energy approximation and continuity of the trace. In particular no uniform boundary continuity of eigenfunctions or uniform thickness at the ray hits is required.

If \(|M^c|\le2\pi\epsilon\), the maximum and (1) give the first inequality below. Alternatively suppose \(|I\cap M|\ge p|I|\) on each interval of an angular partition of mesh \(\ell\). Averaging \(|f(x)|^2\le2|f(y)|^2+2|f(x)-f(y)|^2\) over \(y\in I\cap M\) and integrating \(x\in I\) bounds the trace on \(I\) by its marked mass times \(2/p\), plus \(2\ell/p\) times its squared fractional seminorm with kernel \(|x-y|^{-2}\). The sum of local seminorms is at most the full circle seminorm with kernel \([4\sin^2((x-y)/2)]^{-1}\). The latter equals \(4\pi^2\sum_n|n||f_n|^2\), or \(2\pi\) times the inner harmonic extension's Dirichlet energy, at most \(2\pi\|\nabla v\|_2^2\). Thus the alternative estimates for unit spectral vectors are
\[
 \|v-Pv\|_2^2\ \le\
 \begin{cases}
 A(b)K_0^2\left[h/(b-h)+(e/2)\epsilon\right],\\[2mm]
 2A(b)K_0^2p^{-1}\left[h/(b-h)+2\pi\ell\right].
 \end{cases}                                                     \tag{2}
\]
The second applies to any unit vector of Dirichlet energy at most \(K_0^2\), including nonspectral trials. The first uses the spectral subspace to obtain the uniform heat bound.

For \(K_0=7.536\), the respective squared errors in the two examples are at most \(0.002735\) and \(0.003062\). Both are below \((1-7.536/8)^2=0.003364\). Consequently \(P\) injects the nine-dimensional span into the cut disk, decreases its gradient norm, and gives every projected vector Rayleigh quotient below \(8^2\).

Yet the cut disk has at most eight eigenvalues through \(8^2\). The inner disk has at most one since \(8b\le3.8<j_{1,1}\). The outer annulus has at most one radial mode in each angular order. Indeed the second radial eigenvalue is at least \(4\pi^2/(1-b)^2-1/(4b^2)>136\) by \(u\mapsto\sqrt r\,u\) and interval comparison. Order four is already absent. At \(b_0=0.465\),
\[
 J_4(8b_0)Y_4(8)-Y_4(8b_0)J_4(8)>0.00643 .
\]
The order-four solution with this determinant profile starts from zero at \(b_0\) with positive derivative, and ends positive at 1. It has at most one zero after \(b_0\), since two Dirichlet zeros there would contradict the second radial bound on the annulus by Sturm comparison. Thus it has no interior zero and its first eigenfrequency exceeds 8. Increasing the inner radius or angular order only raises the ground energy. Orders \(0,1,2,3\) give at most \(1+2+2+2=7\) additional modes. This contradicts the projected span. All constants, determinant signs and mode counts in this computation are certified by [the Arb checker](angular_screen_check.py).

## 2. Applying the chamber test to the actual scattering problem

Uniformly on the compact frequency and incidence set, a matching rival for a sufficiently near-disk true wall would be strictly buried. The discrepancy chamber carries an eigenspace of real dimension at least two. Fourteen cyclic signs of one actual boundary conormal projection force eight nodal domains of a physical mode, hence at least seven strictly lower eigenfunctions on that connected chamber. In total \(\lambda_9\le k^2\). These implications allow folds of the true Jordan wall and disconnected rivals. On rescaling the enclosing disk, the chamber frequency is \(kR\le7.536\) for sufficiently close true walls. Every ray hitting \(K\) marks the complement of that chamber, and Section 1 gives the contradiction. [Uniform fourteen signs on the band](radial-transfer-chambers.md) · [Outer containment, pressure transfer and strict burial](hausdorff-one-wave-near-disk.md)

## 3. An independent multilayer bound for torsion anisotropy

This version permits comparison rings outside the certified spectral radii in Section 1. Let \(S=\bigcup_i S_{b_i}\) be finitely many concentric circles with disjoint thickness-\(h_i\) belts in \(B\). Let \(D_h\) consist of the disk of radius \(1-h_0\) with the closed belts deleted, and assume \(D_h\subset\Omega\subset B\). Thus angular irregularities may occur anywhere in those belts and in the rim collar. Write \(w,w_S,w_h\) for the torsions of \(\Omega,B\setminus S,D_h\), and \(T=\int w=\|\nabla w\|_2^2\), with analogous subscripts. At \(S_{b_i}\) let \(\beta_i\) be minus the sum of the two outward normal derivatives of \(w_S\), a nonnegative constant. All reference quantities are elementary. The torsion on \(a<r<c\) is
\[
 (a^2-r^2)/4+\frac{c^2-a^2}{4\log(c/a)}\log(r/a),
\]
and the inner disk has torsion \((c^2-r^2)/4\).

Integration by parts in the cut disk gives \(\int\nabla w\cdot\nabla w_S=T-\sum_i\beta_i\int_{S_{b_i}}w\,ds\). Using inclusion for \(T\ge T_h\) yields
\[
 \|\nabla(w-w_S)\|_2^2\le T_S-T_h+2\sum_i\beta_i\int_{S_{b_i}}w\,ds.       \tag{3}
\]
If all but a fraction \(\epsilon_i\) of rays hit missing material in belt \(i\), (1), disjointness, \(0\le w\le(1-r^2)/4\), and \(T\le\pi/8\) bound the sum on the right before its factor two by
\[
 \sqrt{\frac{\pi}{8}\sum_i\frac{2\pi\beta_i^2 b_i^2 h_i}{b_i-h_i}}
 +\sum_i 2\pi b_i\beta_i\,\frac{1-b_i^2}{4}\,\epsilon_i.
\]
For local densities \(p_i\) in angular partitions of mesh \(\ell_i\), another bound on the same sum is
\[
 \sum_i \beta_i b_i
       \sqrt{\frac{4\pi T}{p_i}
        \left(\frac{h_i}{b_i-h_i}+2\pi\ell_i\right)} ,
 \qquad T\le\pi/8,
\]
by the fractional trace estimate above. Angular averaging \(\mathcal A\) is an orthogonal \(L^2\) projection and \(w_S\) is radial, so \(\|w-\mathcal Aw\|_2^2\le j_{0,1}^{-2}\|\nabla(w-w_S)\|_2^2\). Any geometrically specified family making (3)'s bound tend to zero is therefore excluded on the closed band by [radial relaxed chamber rigidity](radial-transfer-chambers.md). This includes fixed finitely many rings with vanishing widths, rim collar, and uncovered fractions, or with a fixed positive marked fraction and mesh tending to zero on each ring. The permitted positive threshold in this multiring conclusion is qualitative. Equation (2) gives the separate single-ring threshold without needing that compactness constant.

## What worked and where the method stops

Measuring the trace on the reference circle allows comparison with a separated annulus by energy projection. Neither rotational symmetry of the obstacles nor convergence to a radial effective problem is necessary for the two numerical tests. Sparse material near only a few angles does not give (1) on a sufficiently large or sufficiently dense angular set. Away from the chosen radius band, a perfectly cut disk itself can already carry nine modes, so a count at frequency 8 cannot be assumed for arbitrary radii. John's [small rotational defect theorem](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/approximate-rotations-one-wave.md) gives exterior containment, and uniqueness with nonanalytic marks, for approximately rotational true walls in a compact \(C^1\) class. His [perforated disk limit](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/all-wall-phases-for-a-perforated-disk-limit.md) assumes convergence to the pure Dirichlet space of one disk. The ray criteria here test the geometry of the actual proposed rival at fixed positive tolerances, allowing every incident direction and arbitrary true folds.
