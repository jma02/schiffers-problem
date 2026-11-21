# Infinite real continuation monodromy for a rational sound-hard chart

Let \(0<b<1\) be real and take \(0<\epsilon<(1-b)^2\). Consider the exterior map
\[
 f(t)=t+\frac{i\epsilon}{t-b}.
\]
It is regular and injective on the closed unit exterior because for two different points there its divided difference differs from 1 in absolute value by at most \(\epsilon/(1-b)^2\). At every prescribed plane-wave direction, outside a countable set of positive frequencies, the actual sound-hard total field pulled back by \(f\) has **infinitely many distinct continuations on the real parameter plane** about its inner pole \(b\). Here a real parameter point is one complex number \(t\), with the two physical complex characteristics specialized to \((f(t),\overline{f(t)})\). The statement concerns the field on the parameter plane, which itself already resolves the finite algebraic branching of \(f^{-1}\).

## Experiment 1. Continue the measured solution along an arbitrary fixed inner path

Write \(f^*(t)=\overline{f(\bar t)}\), \(h(t)=f^*(1/t)\), and introduce independent complex variables \(x,y\). The characteristic equation for the pulled-back field \(G(x,y)=V(f(x),h(y))\) is
\[
 G_{xy}=q(x,y)G,\qquad q(x,y)=-k^2 f'(x)h'(y)/4,\qquad
 G_x(t,t)=G_y(t,t).
\]
The last condition is the physical zero radial derivative, analytically extended from the unit circle. The physical slice is \((x,y)=(t,1/\bar t)\). Analyticity of the coefficients and the analytic Neumann wall give an initial holomorphic germ about any \((a,a)\), \(|a|=1\).

Fix any finite piecewise analytic path \(\gamma\) from \(a\) into the open unit disk avoiding 0 and all finite poles of \(f\). It can include loops. Let \(\hat\gamma=1/\overline\gamma\) be its exterior reflection. In the independently physical quadrant \(x\) exterior and \(y\) interior the field is continued by the physical boundary representation. Both characteristic points are then outside the true solid in their respective coordinates. On each fixed compact path avoiding the characteristic boundary the analytic kernels continue on their logarithmic branches; no single-valued assertion in the entire product is needed. We need the two edge germs \(G(a,\gamma(v))\) and \(G(\hat\gamma(u),a)\). There is a direct way of reaching each edge without placing a singular layer kernel on the contour. Choose a nearby fixed \(c\) on the exterior side of \(a\), and choose \(y_0\) similarly just inside. \(G(c,y)\) is available along the interior path from \(y_0\) and \(G(x,y_0)\) is in the original bidisk for \(x\) from \(c\) to \(a\). Solving the elementary rectangular Goursat integral equation from these two characteristic edges gives \(G(a,y)\) along the path. The initial short edge is already in the wall bidisk. Exchanging the roles of the variables gives the second edge.

On the inner triangle let \(g(v)=G(a,\gamma(v))\), with path parameters in \([0,1]\). Set
\[
 K(u,v)=q(\gamma(u),\gamma(v))\gamma'(u)\gamma'(v)\quad (u\le v)
\]
and extend \(K\) to \(u>v\) by transposition. The symmetric Volterra solution
\[
 W(u,v)=g(u)+g(v)-g(0)+\int_0^u\int_0^v K(\xi,\eta) W(\xi,\eta)\,d\eta\,d\xi
\]
equals the actual analytic continuation \(G(\gamma(u),\gamma(v))\) on \(u\le v\). Near the initial point this follows by reflecting the analytic solution in the diagonal, since equality of its two characteristic derivatives makes the reflected solution \(C^1\) and gives the integral equation. More generally, the iterated rectangle integrals converge normally, with bounds \(C^j/(j!)^2\) on a fixed finite path. They define holomorphic germs on the chosen side, including one-sided through its diagonal: subdivide the ordered integrals along the path according to the interleaving of the two ordered lists of integration variables and the two endpoints. Each resulting simplex integral uses only analytic coefficients in the path coordinates, and defines a holomorphic germ in the two independent complex endpoints as long as their order is fixed. At equal endpoints use the side \(u\le v\); the middle path portion from \(\gamma(u)\) to \(\gamma(v)\) then has zero length and can be varied independently in a small regular disk. Normal convergence for those germs follows from bounding the two ordered lists on a path including both short endpoint pieces, with ordinary total path length bounded on a bidisk. Corners of a piecewise analytic path are handled by concatenating path pieces; one may use the complex coordinate itself for an endpoint variable. This argument gives local analytic continuation through each diagonal point of the actual triangle branch, without asserting that the artificially reflected function is holomorphic across that diagonal. Its symmetry enforces the Neumann derivative equality there. The construction agrees with its starting germ by analytic continuation. In particular it gives \(G(\gamma(u),a)\) by diagonal propagation followed by continuation to the other edge, as explained below.

The reflected edge \(W(u,0)=g(u)\) belongs to the auxiliary symmetric equation. To determine the corresponding edge of the true equation, keep the analytic diagonal Cauchy data produced by this construction.

Continuation across the diagonal with those Cauchy data has the explicit d'Alembert/Volterra representation on the other triangle. In original parameter coordinates set \(D(u)=W(u,u)\). The full true solution is obtained on \(v\le u\) with
\[
 G(\gamma(u),\gamma(v))
 =\frac{D(u)+D(v)}2-
 \int_v^u\int_v^\xi
 q(\gamma(\xi),\gamma(\eta))\,G(\gamma(\xi),\gamma(\eta))
 \gamma'(\xi)\gamma'(\eta)\,d\eta\,d\xi .
\]
Indeed this formula has the stated diagonal value and equal partials there, and differentiating in \(u,v\) gives the true equation. Picard iteration converges by ordered-simplex volumes, and the holomorphic endpoint construction applies as before. In particular \(G(\gamma(u),a)\) is now known from the actual lower triangle. Repeat the construction on \(\hat\gamma\), exchanging the initial edge and the variables, to get \(G(a,\hat\gamma(v))\). A final ordinary rectangle Goursat solution with these two edges yields \(G(\gamma(u),\hat\gamma(v))\), hence the analytic continuation of the physical field on the path \(u=v\). All constructions are compatible under restriction to shorter paths by uniqueness or continuation. The coefficients and the compact-path layer data depend analytically on real \(k>0\), using the physical direct problem, so each returned endpoint germ does too.

**What worked.** The Neumann relation determines the missing diagonal values from one exterior characteristic edge by an even reflection in path order. A second triangular Cauchy propagation produces the actual missing edge. Splitting the real continuation from its complex coordinates allows arbitrarily winding paths. **Where it stops.** The path may not cross a pole in either characteristic coordinate. The construction also provides no uniform norm bound as the winding number tends to infinity.

## Experiment 2. Compute the first nonzero period

The fixed-shape low-frequency expansion on the physical side and a fixed wall collar is
\[
 U_k=1+C(k)+ikX+k^2Y+o(k^2),
\]
where \(C\) is spatially constant, \(X\) is the single-valued uniform-flow potential, and \(Y\) is real with \(\Delta_tY=-|f'(t)|^2\) and zero radial derivative on the circle. The harmonic correction at infinity has at most quadratic polynomial and logarithmic growth. These facts and the error estimate follow by expanding the static Neumann layer inverse. [Wall expansion and estimates](low-k-limit.md)

The expansion also holds on every *fixed* continuation path from Experiment 1, with the static coefficient continued along that path. On outer characteristic paths away from the wall, use the same compact-path layer expansion, whose remainders and differentiated remainders are uniform because the factors stay separated from zero and their chosen logarithms stay bounded. On the initial small complex wall bidisk one can use the compact-strip weighted Fourier estimate on the physical collar followed by its Cauchy propagation, shrinking the strip to preserve the \(o(k^2)\) remainder as in the wall expansion. Alternatively interpolate a larger uniform weighted trace bound for the remainder with its \(O(k^3(1+|\log k|)^2)\) physical bound, retaining an exponential weight times \(o(k^2)\). The rectangular and triangular integrals on the fixed path have bounded solution operators as \(k\downarrow0\), and their kernel is exactly \(k^2\) times a fixed coefficient. The constant \(C(k)=O(k^2(1+|\log k|))\) makes only \(o(k^2)\) further forcing. All log charges independent of position therefore cancel from the period.

Write \(Y=-|f|^2/4+\Re H(t)\) in the physical exterior, allowing a real \(\log|t|\) term through a local choice of the harmonic primitive \(H\). Put \(P=tH'(t)\) and \(P^\#(t)=\overline{P(1/\bar t)}\). The derivative \(P\) is single valued in the exterior, has a pole of order at most two at infinity, and follows the conjugate Schwarz relation on the true wall
\[
 P+P^\#=\tfrac12t(f'h-fh').
\]
This is twice the equality of the real radial derivatives of \(\Re H\) and \(|f|^2/4\). Its right side is rational. \(P^\#\) is holomorphic throughout the punctured inner disk, hence in particular at \(b\). Thus
\[
 \mathop{\rm Res}_{b} H'=
 \tfrac12\mathop{\rm Res}_{b}(f'h-fh')
 =-\mathop{\rm Res}_{b}(f h')
 =\frac{i\epsilon}{b^2}-\frac{\epsilon^2}{(1-b^2)^2}.
\]
In the last identity \(h(t)=1/t-i\epsilon t/(1-bt)\). The single-valued particular solution \(-|f|^2/4\) has zero period. Each positive parameter loop around \(b\) avoiding zero therefore adds \(-2\pi\epsilon/b^2\) to \(Y\). For the actual field the difference of its endpoint values after \(m\ge1\) extra turns and zero extra turns has expansion
\[
       -\frac{2\pi m\epsilon}{b^2}k^2+o_m(k^2).
\]
This difference is not identically zero as an analytic function of real \(k>0\). Its zero set is discrete. Outside the countable union over positive \(m\), no power of the loop fixes the original analytic germ; the analytic continuations are all distinct by reversibility of continuation.

**What worked.** The imaginary part of a single residue identifies infinite real monodromy at deterministic frequencies for an explicit rational Jordan geometry, although its inverse map has degree only two. **Where it stops.** This obstructs a proof that assumes the physical field is single valued on a finite branched cover of the whole bounded physical plane solely from rationality of its exterior conformal map. It does not produce even one different equal-data obstacle. A specific compact barrier or a finite collection of physically accessible branches might still suffice to identify all or some rational ovals.
