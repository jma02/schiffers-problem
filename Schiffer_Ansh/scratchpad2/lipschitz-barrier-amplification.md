# A thin Lipschitz barrier forces doubly exponential physical amplification

Work in the planar one-plane sound-soft setting of the [sealed-pocket pressure and passage theorem](marked-pocket-pressure-and-passage.md). The true Jordan hosts \(D_j\) converge smoothly to a reference with a smooth outer wall, with \(k_j\) in a compact positive band. Distinct strictly buried rivals \(K_j\) reproduce their full single-plane far fields. No global regularity bound is placed on the rivals. On one fixed coordinate patch take an interval \(-3a<x<3a\). The true wall is \(y=f_j(x)\), with the exterior above it; the rival has a facing wall \(y=g_j(x)\), with its free side above it, and
\[
  0 < f_j(x)-g_j(x)\le e_j\downarrow0,
  \qquad \|g'_j\|_\infty\le L .                                      \tag{1}
\]
The strip from \(g_j\) to \(f_j\) and a fixed neighborhood above \(f_j\) are free of rival material on the patch. These graph assumptions describe only the local facing side of the barrier. Other fluid components may lie immediately behind it. The lower wall can oscillate on arbitrarily short scales with arbitrarily large curvature. A fixed rigid chart on a smaller reference arc suffices for the uniformly smooth true walls.

For **every unit real phase** \(v_j=\Re(\alpha_j U_{K_j})\), put \(M_j=\|v_j\|_{L^2(D_j\setminus K_j)}\). There is \(b>0\) depending on the fixed geometry, slope bound and parameter band such that for sufficiently large \(j\),
\[
                        \log(1+M_j)\ge \exp(b/e_j).                 \tag{2}
\]
In particular this lower bound uses no prior on the interior resolvent, no information about the neck, and no restriction on the number of material components. If the marked-pocket Mosco hypotheses and the physical disk chains in the linked theorem hold, their number of steps must obey \(N_j\ge c/e_j\) for some \(c>0\). A fixed-length gate of free width comparable to \(h_j\), with chains of \(O(1/h_j)\) steps to the resonant pockets, therefore rules out matching if \(e_j/h_j\to0\). For example ordinary polynomial scales \(e_j=h_j^2\) work in fixed length units in the nearly closed, connected band construction at any prescribed nonround analytic reference. The result is uniform over any fixed compact positive frequency band and all incidences in that construction.

## Pressure input on an interior portion of the arc

Write \(G_j(I)=\{x\in I,\, g_j(x)<y<f_j(x)\}\). Restrict the physical phase to the local strip and extend by zero across both graphs. Each graph is a zero Dirichlet wall under exact matching. Choose a fixed smooth nonnegative test \(\phi\) supported in the patch, with \(|x|<a\), positive across an open subarc of the limiting upper wall. The two signs of the local Kato inequality give
\[
 0<b_0\le \int_{\partial D_j}\phi\,|\Re(\alpha_j q_j)|\,ds
 \le\langle(\Delta+k_j^2)|v_j|,\phi\rangle
 \le C\|v_j\|_{L^2(G_j((-a,a)))}.                                   \tag{3}
\]
The positive uniform bound holds because no real phase of a traveling plane total has both Dirichlet and Neumann values zero on an open arc. Use compactness of phases and parameters and convergence of the native pressure; the absolute-value lower bound survives even under weak signed measure convergence. In contrast, on the free exterior side of the true wall the actual physical field is exactly the native field by Rellich. Its gradient there stays uniformly bounded on a fixed compact patch by the smooth convergence of the hosts. As its trace is zero on \(f_j\), it has modulus \(O(e_j)\) throughout the exterior strip of vertical thickness \(O(e_j)\).

## Local continuation across a rough facing wall

Suppress \(j\), write \(e=e_j\), and divide the horizontal axis into cells of width \(e\) centered at \(x_m=me\). In the free side of the inner graph flatten and scale with \(x=x_m+eX,\ y=g_j(x)+eY\). The Jacobian has determinant \(e^2\) and shear \(g'_j\). The pulled-back real phase \(w\) satisfies
\[
 \nabla\cdot(A\nabla w)+(ke)^2w=0,
 \qquad A=\begin{pmatrix}1&-g'_j\\-g'_j&1+(g'_j)^2\end{pmatrix},
 \qquad Y>0,
\]
where \(k=k_j\) in this displayed local equation. Since the Dirichlet trace at \(Y=0\) is zero, extend \(w\) oddly through that line. For \(Y<0\) take \(A(X,Y)=R A(X,-Y) R,\ R=\mathrm{diag}(1,-1)\). These rules give the same weak divergence equation on the full scaled patch. Indeed the upper-half weak test becomes the difference of the two reflected tests, whose trace on the line is zero. The coefficient remains symmetric, measurable and uniformly elliptic solely in terms of \(L\).

Use concentric disks with center \((0,2)\) and radii \(1/2,3,6\) in the scaled coordinates. For cells at least \(7e\) from the chart ends these disks fit in the reflected region for all sufficiently large \(j\). The smallest disk lies entirely in the actual native exterior, since the upper graph is at height at most 1 in scaled coordinates. There \(|w|\le Ce\). The middle disk contains the full gap cell \(|X|\le1/2,\ 0<Y<(f_j-g_j)/e\). On the largest disk its reflected portions are controlled by the same actual upper-side strip and native-exterior values. The planar three-spheres inequality for divergence operators with bounded zeroth-order coefficients and measurable symmetric principal coefficients gives
\[
       \|w\|_{B_3}\le C\|w\|_{B_{1/2}}^\theta\|w\|_{B_6}^{1-\theta},
       \qquad 0<\theta<1 .                                           \tag{4}
\]
The three radii are fixed, and \((ke)^2\) is uniformly bounded. Thus the constants are common to every cell and \(j\). The two-dimensional coefficient hypothesis is essential for the present bounded-slope proof. [Alessandrini, Rondi, Rosset and Vessella, assumptions (1.19)–(1.21) and Theorem 1.10](https://arxiv.org/pdf/0907.2882#page=13)

Let \(T_m=G_j((x_m-e/2,x_m+e/2))\), \(Z_m=e^{-2}\|v_j\|_{L^2(T_m)}\), and \(z_m=1+Z_m\). The Jacobian shows that target-cell scaled norm is \(e Z_m\). The seed norm is at most \(Ce\). On \(B_6\) the part over the upper wall and its reflection have scaled norm at most \(Ce\). Its other contributions arise from at most 15 neighboring gap cells: the physical projection has \(|x-x_m|\le6e\), and reflection has the same horizontal coordinate. Hence the largest norm is at most \(Ce\max_{|i-m|\le7}z_i\). After cancellation, (4) gives a constant \(C_1\ge1\) and \(\gamma=1-\theta<1\) with
\[
                      z_m\le C_1\big(\max_{|i-m|\le7}z_i\big)^\gamma .       \tag{5}
\]
The outer graph need not be parallel to the inner one; the upper bound on their height difference is sufficient for the seed and outer estimates.

## Iteration on macroscopic length

By (3), the sum of squared norms over the \(O(1/e)\) cells meeting \((-a,a)\) is at least a fixed positive constant. Some such cell has \(Z_m\ge c e^{-3/2}\). Put \(Y_m=\log z_m-(\log C_1)/(1-\gamma)\). At this first cell \(Y_m\ge c'\log(1/e)>0\) for large \(j\), and (5) implies that some neighbor within seven indices has \(Y_i\ge Y_m/\gamma\). Starting from \(|x_m|\le a+e\), perform \(\lfloor a/(8e)\rfloor\) steps. The resulting centers remain in \((-3a,3a)\) with room for the six-radius disks. At the final cell
\[
 \log(1+M_j/e^2)\ge\log z_i
    \ge c'\log(1/e)\,\gamma^{-\lfloor a/(8e)\rfloor}.
\]
Since \(\log(1+M_j)\ge\log(1+M_j/e^2)-2\log(1/e)\) when \(e<1\), this proves (2). For a passage with physical access to every potentially resonant pocket use the separate lifted three-ball upper bound \(\log(1+M_j)\le C_2+C_3\,2^{N_j}\) from the [pocket theorem](marked-pocket-pressure-and-passage.md). Comparing exponents proves the asserted lower bound on \(N_j\) and the fixed-length-gate exclusion.

**What worked.** The exterior side of each individual thin cell gives a fresh absolute observation of the same physical column. Reflecting only the local Dirichlet cell turns its mass bound into a power of neighboring masses. Taking logarithms and iterating along a fixed arc gains an additional exponential compared to energy attenuation alone. The aperture can now close at an ordinary polynomial rate relative to the outer gap.

**Where it stops.** A barrier that repeatedly folds over every wall patch need not admit (1). An exceptionally long or narrow passage can require at least order \(1/e_j\) free propagation steps. The result leaves both possibilities available to a general connected rival.
