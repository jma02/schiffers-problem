# A wall integral decides whether the fields agree in one trapped pocket

Let \(D,E\) be bounded \(C^2\) sound-soft solids with connected exteriors, verified against the same full far field at one prescribed traveling wave and wavenumber \(k>0\) in \(\mathbb R^n\), \(n\ge2\). Let \(P\) be a specified bounded connected component of their joint exterior. At each point of the reduced boundary \(\partial^*P\) select a solid whose wall passes through the point and denote its complex exterior conormal by \(q\). The normals for the native fields point from material into fluid. Any measurable tie rule works, for example selecting \(D\) wherever both walls occur. All inputs come from the two verified candidates and their original one-wave fields.

Define the following function of a receiver direction without making another scattering measurement:
\[
             H_P(\omega)=\int_{\partial^* P}
                         e^{-ik\omega\cdot y}q(y)\,d\mathcal H^{n-1}(y).
\]
Then
\[
                U_D=U_E\ \hbox{in }P
                  \quad\Longleftrightarrow\quad H_P\equiv0.                \tag{1}
\]
The pocket may have holes; other pockets can carry independent disagreements. The test singles out the specified pocket even in those cases.

## The two wall patches on its outer boundary

Put \(O\) equal to the unbounded component of \(\mathbb R^n\setminus\overline P\). Its frontier is contained in \(\partial P\). Take a path from a point in \(P\) to a distant point in \(O\), wholly in the connected exterior of \(D\). It reaches \(\partial O\) at a point outside \(D\). This point must be on \(\partial E\), since \(\partial P\subset\partial D\cup\partial E\). A small wall chart misses \(D\). Its entire connected fluid side belongs to \(P\), since it meets \(P\); its opposite side belongs to \(O\), since it meets \(O\) and is connected and disjoint from \(\overline P\). This gives an open smooth patch of \(\partial O\) owned by \(E\) alone. Interchanging the candidates gives a patch owned by \(D\) alone. This reasoning uses no continuation across a hole.

## The surface source and its sign

Every bounded pocket has finite perimeter. Its frontier lies in the finite union of compact \(C^2\) walls, whose \(\epsilon\)-neighborhood has volume \(O(\epsilon)\). The interior distance cutoffs \(\min(1,\operatorname{dist}(\,\cdot\,,P^c)/\epsilon)\) converge to \(\mathbf1_P\) in \(L^1\) with uniformly bounded integrated gradient. On the reduced boundary the outer unit normal \(\nu_P\) points into any incident material wall at almost every selected point: the density blowup of \(P\) is a half-space contained in that wall's exterior tangent half-space, hence the half-spaces are equal. The smooth pure patches just found are subsets of \(\partial^*P\). [Reduced boundaries and the Gauss–Green formula](https://web.ma.utexas.edu/users/maggi/Maggi_extract.pdf)

Use the outgoing fundamental solution of \(L=-\Delta-k^2\) with \(L\Phi_k=\delta\). Under agreement let \(u\) be the common field in \(P\). Its trace on all pocket walls is zero, and \(\partial_{\nu_P}u=-q\) on \(\partial^*P\). Thus
\[
                   L(\mathbf1_Pu)=-q\,\mathcal H^{n-1}|_{\partial^*P}.
\]
For example the distribution is evaluated on a test function \(\phi\) by the integral of \(\phi\,\partial_{\nu_P}u-u\,\partial_{\nu_P}\phi\). This identity on a finite-perimeter pocket follows by extending one candidate's field on its exterior to a local \(W^{2,p}\) function across its smooth wall, with \(p>n\), and applying Gauss–Green. Dirichlet \(W^{2,p}\) regularity on compact \(C^2\) charts gives the extension; its value and gradient are continuous. One may first smooth the extension, using uniform convergence of first derivatives and \(L^p\) convergence of second derivatives. Values and gradients from the other candidate agree on the closure of \(P\) by continuity. The outgoing potential of this source is the compactly supported function \(\mathbf1_Pu\) by free-space uniqueness. Its far field is \(-c_{n,k}H_P\) with a nonzero constant, proving necessity.

For sufficiency build the outgoing potential \(V\) of the displayed surface source from the selected native conormals. If \(H_P=0\), Rellich and continuation give \(V=0\) in \(O\). On the pure \(D\)-patch, \(V\) has the interior Cauchy data of \(U_D\). To check this locally without a jump-sign convention, take a small pure chart. The distributions \(L V\) and \(L(\mathbf1_P U_D)\) on that chart are both the negative of the native conormal times wall area, by integration by parts on its smooth half-chart. Their difference solves Helmholtz throughout the chart, and is zero on the \(O\) side. It vanishes across the chart by continuation. Therefore \(V=U_D\) on an open subset of \(P\), and hence throughout connected \(P\). Apply the identical argument on the pure \(E\)-patch to obtain \(V=U_E\) there as well. This proves (1). Rellich was needed only on \(O\).

## One common direction, or an exact scalar for each pocket

There are at most countably many open joint-fluid components for each pair and finitely many pairs in the full smooth list. A nonzero \(H_P\) is real analytic on the receiver sphere, so its zero set is closed, has empty interior and has surface measure zero. Consequently a residual full-measure subset of **any** open aperture gives a single direction \(\omega_*\) at which \(H_P(\omega_*)\ne0\) simultaneously for every disagreeing pocket of every pair. Every agreeing pocket gives zero at every such direction. Which directions belong to this set depends on the list.

A deterministic nonnegative scalar is \(\int_{S^{n-1}} |H_P(\omega)|^2\,d\omega/|S^{n-1}|\). Equivalently use the double wall integral with integrand \(q(y)\overline{q(z)}\,K_n(k|y-z|)\), where
\[
 K_n(t)=\Gamma(n/2)(2/t)^{n/2-1}J_{n/2-1}(t),\qquad K_n(0)=1 .
\]
The formula follows by averaging the plane exponential over the unit sphere. Finite surface mass justifies Fubini. The scalar vanishes exactly in the agreement case.

## Exact local test for weighted component layers

For arbitrary complex weights let \(v_D=\sum_i a_i w_i^D\) and \(v_E=\sum_j b_j w_j^E\), where \(w_i\) denote the native outgoing wall layers. Each field is Helmholtz on its own exterior. On a chart of its \(i\)-th wall \(v_D=a_i(U_D-u^{\rm inc})+\sum_{\ell\ne i}(a_\ell-a_i)w_\ell^D\), so it has the same local exterior \(W^{2,p}\) extension used above, as does \(v_E\). At each reduced-boundary point take the selected owner's exterior value \(v\) and derivative \(\partial_{\nu_P}v\). For \(\phi_\omega(y)=e^{-ik\omega\cdot y}\) put
\[
 H_{P,a,b}(\omega)=\int_{\partial^*P}
        [\phi_\omega\,\partial_{\nu_P}v-v\,\partial_{\nu_P}\phi_\omega]\,d\mathcal H^{n-1}.
\]
Then \(H_{P,a,b}\equiv0\) if and only if \(v_D=v_E\) on this very pocket. Indeed the bracket on arbitrary smooth test functions defines a compact surface distribution of order at most one. Under agreement it is \(L(\mathbf1_P v_D)\) by the same Gauss–Green identity. Conversely its outgoing potential vanishes on \(O\) when the pattern is zero, and on either pure patch its source agrees locally with \(L\) of the corresponding native field set equal to zero on the \(O\) side. The patch proof applies verbatim. This can test individual angular relations from the component patterns on any specified joint pocket, even when the native totals agree elsewhere. For unit weights the two scattered layer sums differ by the native total difference. Adding the common incident plane to both yields the Dirichlet single-layer formula (1); the common plane's added bracket has zero far field by the same compact-source identity.

For each pair one can restrict the weights to any fixed finite-dimensional linear space, including its space of angular relations. If all the spaces so tested have dimension at most \(h\), then a common generic \(h\)-tuple of receiver directions in any aperture detects **all** their weighted discrepancies on every pocket simultaneously, for all choices of coefficients. For one pocket take a basis of its \(m\le h\) independent analytic output patterns. Evaluation at points of the aperture spans the dual of that basis space by analytic continuation, so its determinant on the first \(m\) directions is a nonzero analytic function. Outside its zero set those readings test the entire output space injectively. Discard the countable union of these null, nowhere-dense exceptional sets across pockets; zero-dimensional outputs need no test. This simultaneous conclusion concerns the derived wall integrals.

These tests distinguish the continuations of two already verified candidates. A strictly nested comparison has no trapped joint-fluid pocket to test.
