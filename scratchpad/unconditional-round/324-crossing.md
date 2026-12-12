# Every crossing owner has a frozen surface source with a simple radiation zero

Let \(D_1,D_2\) be distinct matching smooth sound-soft solids for one traveling plane wave at \(k>0\) and let \(W=D_1\vee D_2\) be their filled union. At a crossing both owners are proper submatches of \(W\). Use the Lipschitz join supplied by the pair-frontier theorem. In the exterior Dirichlet background of each owner, the frozen physical conormal on the faces freed by that owner has a **first-order radiation zero of rank two on every open receiver aperture**. This holds at every size, with arbitrary other material components and bounded common-fluid pockets. There is also a free-space version using both physical conormals on each Jordan lobe below. Both versions vary the propagation wavenumber of fixed wall densities computed from the original experiment.

## All rooms of one owner together

Fix one owner \(K\), let \(E_K=\mathbb R^n\setminus K\), and put \(A=W^\circ\cap E_K\). Let \(L_K\) be the Dirichlet Laplacian of \(E_K\). Any \(u\in\ker(-\Delta_A-k^2)\) has a zero extension \(w\) in the form domain of \(L_K\), compactly supported in \(\overline W\). Its frozen source is the form-dual functional \(\sigma=(L_K-k^2)w\). For the physical real phases of \(U_K\), \(w\) is the corresponding real phase of \(U_K-U_W^0\) in \(E_K\), where \(U_W^0\) is the exterior pressure extended by zero into \(W\). In particular \(\sigma\) on every freed smooth face is the corresponding outward conormal of \(W\), which there is the conormal of the other owner. Faces covered by \(K\) do not contribute against Dirichlet tests. This follows directly from the Helmholtz equation for \(U_K\) in \(E_K\) and Green's formula for \(U_W\) on \(E_W\). Equivalently the source is defined by the form formula, which needs no conormal value at a switch. The physical restrictions to \(A\) belong to \(H^1_0(A)\): their zero extensions are globally \(H^1\) after extension by zero into \(K\), vanish quasi-everywhere on \(K\), and vanish outside \(W\). The Lipschitz outer wall gives zero trace, hence vanishing quasi-everywhere there as well.

Write \(R_K^+(s)\) for the outgoing resolvent of \(L_K-s^2\), and \(\mathcal A_K(s)\) for the far-field map of compact sources in that background. By outgoing uniqueness, for real \(s>0\),

\[
  R_K^+(s)\sigma=w+(s^2-k^2)R_K^+(s)w,\qquad
  \mathcal A_K(s)\sigma=(s^2-k^2)\mathcal A_K(s)w.               \tag{0}
\]

The compact-support identity defines the outgoing solution even for form-dual \(\sigma\); only the compact volume source \(w\) is needed on the right. The volume-source far field is continuous in \(s\) near \(k>0\) by cutoff exterior resolvent continuity for the smooth obstacle. The first derivative on the left at \(k\) is therefore \(2k\mathcal A_K(k)w\).

This derivative map is injective on the **whole** complex Dirichlet eigenspace of \(A\). If it vanishes on an open aperture, angular analyticity and Rellich make \(v=R_K^+(k)w\) vanish throughout the connected \(E_W\), where the source is zero. Its zero extension into \(K\) is locally \(H^1\) with the variational Dirichlet condition. It vanishes off \(W\), so the same Lipschitz trace argument gives \(v|_A\in H^1_0(A)\); local cutoffs suffice since \(W\) is bounded. Testing \((L_K-k^2)v=w\) against the zero-extended \(u\), and testing the Dirichlet eigenfunction equation on \(A\) against \(v|_A\), now gives \(\|u\|_{L^2(A)}^2=0\). This argument neither separates rooms nor assumes that any room has connected complement. On every open ball of \(A\) the two physical quadratures are independent by continuation in \(E_K\) to the traveling incidence at infinity. The claimed rank follows. By finite dimensionality the first derivative has a positive smallest singular value on the entire eigenspace for the fixed geometry and aperture, using \(L^2(A)\) to normalize \(u\).

This applies separately to the two owners. The two derivatives use different Dirichlet backgrounds. The earlier strictly nested frozen-source sum rule identifies an integral over all propagation frequencies with the trapped mass. Here a local first derivative already separates the entire eigenspace and permits a crossing join with touching walls. [Pair-join geometry](../../finite-list/finite_list.tex#L9385) · [Strictly nested frozen-source sum rule](116-delay.md)

## Free-space test with the physical traces on both edges

Fix \(k>0\) and one prescribed traveling plane wave in the plane. Assume two \(C^2\) sound-soft Jordan solids have the same full complex column and their walls meet in precisely two transverse switches. Let \(C=D_1^\circ\setminus D_2\) be one private lobe. Its exposed arc \(A\subset\partial D_1\) and buried arc \(B\subset\partial D_2\) bound a Lipschitz Jordan domain. Write \(q_i=\partial_{\nu_i}U_i\) for the actual native complex conormal, with normal out of the solid. For real \(a=(a_1,a_2)\), set \(q_i(a)=a_1\Re q_i+a_2\Im q_i\), and define

\[
 S_a(s,\omega)=\int_A e^{-is\omega\cdot x}q_1(a)(x)\,d\ell
              -\int_B e^{-is\omega\cdot x}q_2(a)(x)\,d\ell.
\]

The physical conormals stay fixed at \(k\); only the Fourier test radius \(s\) changes. The two arc sources have identical patterns at \(s=k\). Their **first radial derivatives differ for every nonzero clock** \(a\). In fact the real rank of \(a\mapsto\partial_s S_a(k,\cdot)\) is two on every nonempty observation arc. The same statement holds for the other lobe. Thus two individually matching arc patterns cannot keep matching to second order, even at a large wavenumber. This is a test from the two candidate geometries and their calibrated traces. It requires no second physical frequency. The on-shell rank dichotomy was already known. [On-shell lobe theorem](78-switch-current.md)

## Injectivity at a single sphere

Let \(C\) be any bounded Lipschitz domain with connected exterior \(\mathbb R^2\setminus\overline C\). Write \(X=\ker(-\Delta_C-k^2)\) for its complex Dirichlet eigenspace. For \(u\in X\), let \(\widetilde u\) be its zero extension and let the wall source be \(\sigma_u=(-\Delta-k^2)\widetilde u\), the outward conormal acting on wall traces. Green's identity gives

\[
     \widehat{\sigma_u}(s\omega)
       =(s^2-k^2)\widehat{\widetilde u}(s\omega),\qquad
     \left.\partial_s\widehat{\sigma_u}(s\omega)\right|_{s=k}
       =2k\int_C e^{-ik\omega\cdot x}u(x)\,dx.                 \tag{1}
\]

Restriction of the last integral to any nonempty observation arc is injective on \(X\). Indeed vanishing on the arc gives vanishing on the whole circle by analyticity. For the outgoing fundamental solution \(G_k\) of \(-\Delta-k^2\), the volume potential \(v=G_k*\widetilde u\) has zero far field. Rellich and connectedness make \(v=0\) in \(\mathbb R^2\setminus\overline C\). Since \(v\in H^2_{\rm loc}\) and \(C\) is Lipschitz, its restriction belongs to \(H^1_0(C)\). Testing \((-\Delta-k^2)v=u\) against \(u\) gives \(\int_C |u|^2=0\) by the Dirichlet eigenfunction equation tested against \(v\). This proves injectivity without an approximation theorem.

In a physical lobe \(u=a_1\Re U_2+a_2\Im U_2\) belongs to \(X\). At \(A\) its outward lobe conormal agrees with \(q_1(a)\) by exterior continuation and at \(B\) it equals \(-q_2(a)\). The switches contribute no point source by the weak Dirichlet identity (the individual native fields have bounded gradients there). The two real functions defining \(u\) are independent by continuation to infinity in \(E_{D_2}\) and the traveling incidence. Formula (1) proves the claim.

For an observation arc \(I\), let \(\beta_{C,I}\) be the smallest singular value of \(u\mapsto\widehat{\widetilde u}(k\,\cdot)|_I\) on \(X\), using \(L^2(C)\) and \(L^2(I)\). It is positive when \(X\ne0\), and can be calculated from a Gram matrix of the geometric eigenspace. For every sufficiently small nonzero \(\epsilon\), uniformly on \(X\),

\[
   \|\widehat{\sigma_u}((k+\epsilon)\,\cdot)\|_{L^2(I)}
        \ge k\beta_{C,I}|\epsilon|\|u\|_{L^2(C)} .
\]

This follows by finite-dimensional operator-norm continuity in (1). One may choose \(\dim_{\mathbb C}X\) fixed directions in \(I\) with independent evaluation rows at \(k\) and then use the same small detuning at all those directions. The earlier off-shell interpolation for arbitrary chambers allowed different detunings and an unspecified order at the sphere. Connected exterior here gives the first derivative and one common detuning. [General off-shell interpolation](316-pair-source-support.md)

## If a chamber has holes, the missing slope must occur in a hole

For a bounded Lipschitz chamber with finitely many complementary holes, keep the same notation. If the far-field derivative in (1) vanishes for a nonzero \(u\), the volume potential \(v\) vanishes in the unbounded complementary component, and Green's formula now gives exactly

\[
               \|u\|_{L^2(C)}^2
                  =\sum_{\text{inner walls }\Gamma}
                    \langle \partial_{\nu_C}\bar u,\ v|_\Gamma\rangle .
                                                               \tag{2}
\]

Here the pairing denotes the complex-bilinear distributional action. In particular \(v\) is nonzero in some complementary hole. It is homogeneous there. For \(s>0\) the potential of the frozen source satisfies

\[
           G_s*\sigma_u=\widetilde u+(s^2-k^2)G_s*\widetilde u .
\]

At an exterior point its \(s\)-derivative at \(k\) is \(2kv\). Consequently the far-field slope on any open observation arc, together with near-field slopes on one open ball per hole, is injective on \(X\). Indeed zero measurements give zero in each hole by unique continuation, contradicting (2). This covers a piecewise smooth Dirichlet room of a more complicated switching pair whenever its native conormal is assembled from the physical traces. An arbitrary bounded component of the common fluid need not be such a Dirichlet room.

The hole qualification is essential even for a genuine regular scattering illumination. Set \(k=1\) and fix an angular order \(l\ge1\). Let \(R_a\) solve the radial Bessel equation of order \(l\) with \(R_a(a)=0,\ R'_a(a)=1\). Its next zero \(b(a)>a\) exists by Bessel oscillation, is simple, and varies continuously with \(a>0\) by ODE dependence and simplicity. \(R_a>0\) on \((a,b(a))\). The continuous integral

\[
               I(a)=\int_a^{b(a)} r R_a(r)J_l(r)\,dr
\]

has opposite signs at successive positive zeros \(a=j_{l,n},j_{l,n+1}\) of \(J_l\). There \(R_a=J_l/J_l'(a)\), and the derivative signs alternate. Thus \(I(a)=0\) for some intermediate \(a\). The two real annular eigenfunctions \(R_a(r)\cos(l\theta),R_a(r)\sin(l\theta)\) have identically zero Fourier restriction at unit radius by the angular Bessel integral. Both frozen conormal patterns vanish to at least second radial order. Under the single regular incident field \(J_l(r)e^{il\theta}\), the physical total for the radius-\(a\) soft disk is a nonzero complex constant times \(R_a(r)e^{il\theta}\), by separation of variables and the outgoing scattered-wave condition. It vanishes also at \(b(a)\), so the disks have the same far field. This illumination is a smooth Herglotz wave. The example establishes a precise failure of the first-derivative conclusion in an annular room.

## A pressure-moment check using both arc traces

For the Jordan lobe put \(Y=(\Re U_2,\Im U_2)^t\). Let \(q\) be its two-vector of outward real conormals, assembled from \(q_1\) on \(A\) and \(-q_2\) on \(B\). Identify vectors with complex numbers; \(n\) denotes the outward lobe normal. For every holomorphic polynomial \(f\),

\[
       \int_{\partial C} f(z)\bar n\,qq^t\,d\ell
          =2k^2\int_C f'(z)YY^t\,dx.                              \tag{3}
\]

The scalar divergence-free stress \(2\nabla u\otimes\nabla u-(|\nabla u|^2-k^2u^2)I\) has trace \(2k^2u^2\) and Dirichlet traction \(|\partial_nu|^2n\). Contract it with the gradient of the real vector field represented by \(f\), whose symmetric gradient is \((\Re f')I\). Repeat with \(-if\) and polarize in the two real clocks. Integration off small disks at the switches gives (3) since the physical gradients are bounded. This uses the standard conformal Rellich identity. [Nested-wall conformal pressure](../../Schiffer_Ansh/scratchpad/conformal-pressure.md)

In particular the traces compute \(M=\int_C YY^t\succ0\) and \(M_h=\int_C hYY^t\) for every real harmonic polynomial \(h\). When \(h>0\) in \(C\), two geometric bounds test those numbers together:

\[
     M_h\succ0,\qquad
     \operatorname{tr}(M^{-1}M_h)
        \le \int_C h(x)\,P_{k^2}(x,x)\,dx ,
\]

where \(P_{k^2}\) is the Dirichlet eigenprojection on \(C\). The normalized two phases \(M^{-1/2}Y\) are an orthonormal pair in that eigenspace, proving the inequality. It is an equality when the eigenspace has dimension two, and strict when the dimension is larger since \(h>0\). The heat-kernel majorant \(e^{tk^2}K_C(t;x,x)\) can replace the spectral diagonal for any \(t>0\).

The radial splitting is forced by a collision and does not supply a second measured column. The conormal moment tests and the first derivative leave open whether a single prescribed plane can produce the original crossing pair.
