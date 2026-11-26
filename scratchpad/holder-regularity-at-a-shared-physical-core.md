# One native wave separates nested analytic walls with a common physical core

Every filled real-analytic Jordan region \(C\) is the common physical continuation core of a strictly nested continuum of analytic sound-soft Jordan obstacles that are **pairwise distinguished by every single incident traveling plane wave, at every positive frequency**. For this family the exact far field recovers the parameter as a Hölder exponent of the gradient at the core. A second consequence concerns the earlier dense-corner family with this core. Every member, at every scale, is distinguished from any reference whose native continuation is one-sided \(C^1\) on an open core arc. This applies to all the explicit \(C^1\) lacunary disk-chart examples. [Annular midpoint construction](distinct-analytic-walls-with-the-same-physical-core.md) · [Disk-chart examples and continuous characteristic traces](physical-natural-boundary-determines-the-analytic-wall.md)

## Recovering boundary regularity from one quadrature

Let \(C\Subset O\) be filled inside a bounded Jordan domain. Write \(\psi\) for a univalent map from \(R^{-1}<|t|<R\) onto \(O\setminus C\) taking the inner end to \(\partial C\), and let \(K(O)\) be the obstacle with wall \(\psi(|t|=1)\). The map extends homeomorphically to the edges and analytically and conformally through the inner edge. Write \(r=R^{-1}\). In the inner half-annulus the Schwarz function of the wall is
\[
 S(\psi(t))=\psi^\#(1/t),\qquad \psi^\#(v)=\overline{\psi(\bar v)}.
\]
It extends continuously to the core. The map \(p\mapsto \overline{S(p)}\) carries core-edge arcs homeomorphically to outer-edge arcs. When \(\partial O\) has no open regular real-analytic arc, the pointwise physical obstruction theorem identifies \(C\) as the unreachable set of the traveling total field at each wave. The following regularity test uses any nonzero real quadrature \(u\) of the continued field.

* If \(u\) has one-sided \(C^1\) regularity up to a core arc \(J\), every open subarc of its corresponding outer arc contains a regular \(C^1\) subarc. The same assertion holds with \(C^{1,\beta}\) in both places, for \(0<\beta<1\).
* If \(\psi\) has a \(C^{1,\alpha}\) extension up to an open outer-edge arc, then \(u\) is one-sided \(C^{1,\alpha}\) up to the corresponding core arc, for \(0<\alpha<1\). Continuity of the first derivatives also transfers in this direction.

Fix a short inner sector at \(J\) and use characteristic coordinates \(z=x+iy,\ w=x-iy\). In the next formulas \(V\) is the complexification of the **chosen real quadrature**. On a fixed local determination its Goursat representation has the form
\[
 V(z,w)=f(z)+g(w)+L(z,w),
\]
where \(f(z)=V(z,\bar a),\ g(w)=V(a,w)\) for opposite anchors at an ordinary point near the physical wall. With \(\lambda=k^2/4\), the entire kernel \(P(v,h)=\sum_{j\ge0}(-\lambda vh)^j/(j!)^2\) gives
\[
 L(z,w)=-V(a,\bar a)P(z-a,w-\bar a)
 +\int_a^z P_v(z-x,w-\bar a)f(x)\,dx
 +\int_{\bar a}^w P_h(z-a,w-y)g(y)\,dy .
\]
Use \(L_i,g_i\) for the determination at the physical inner endpoint \(w=\bar z\), and \(L_e,g_e\) for the one at the reflected exterior endpoint \(w=S(z)\). Both use the same first trace \(f\) along the inward spoke. The inner traces \(f,g_i\) extend continuously to their respective core sectors by the scalar Volterra equations. The proof uses finite-length paths in the inner sector and a chord in an ordinary exterior endpoint disk for the outer history, so it also applies to a Jordan outer boundary of infinite length. The exterior \(g_e\) is holomorphic on that endpoint disk. [Goursat representation](../Schiffer_Ansh/scratchpad/analytic-soft-all-waves-inner-probes.md) · [Continuous endpoints and fixed histories](physical-natural-boundary-determines-the-analytic-wall.md)

The two functions \(L_i,L_e\) and all their first partials extend continuously to these local closed endpoint boxes. Indeed, after the compact earlier histories the paths in each inner coordinate may use a circular segment and radial segment in the regular inner chart. These paths have uniformly bounded length and depend continuously on their endpoint. In the outer coordinate one uses a chord in its ordinary disk. Differentiating once adds analytic kernel derivatives and endpoint terms involving the value of \(f\) or \(g\). Once their first derivatives are continuous too, the same computation gives bounded continuous second partials of \(L\). Thus first partials are Lipschitz on smaller such boxes in the regular sector charts. Earlier compact histories stay fixed and are holomorphic functions of the endpoint parameters.

Write \(D_z u=(\partial_xu-i\partial_yu)/2\) for the physical Wirtinger derivative. Differentiating the physical expression at \(w=\bar z\) and the zero identity at \(w=S(z)\) gives
\[
 A(z)S'(z)=-D_z u(z)+(L_i)_z(z,\bar z)-(L_e)_z(z,S(z)),
 \qquad A(z)=g_e'(S(z))+(L_e)_w(z,S(z)).                 \tag{1}
\]
The function \(A\) is holomorphic inside the sector and continuous at its core edge. Its boundary values cannot be zero on an open arc. In fact zero boundary values allow extension by zero across that analytic arc, by Morera in a flattened chart. The identity theorem would give \(V_w(z,S(z))=0\) back to the physical wall along the same spoke. Differentiating its zero identity then also gives \(V_z=0\) there. Vanishing of both Cauchy data on a wall arc forces the chosen quadrature to be identically zero. A traveling wave has independent real quadratures since a constant phase relation in the exterior would contradict its plane-wave asymptotics. Thus \(A\ne0\) on a relatively open dense part of the core arc.

If \(u\) is one-sided \(C^1\), equation (1) extends \(S'\) continuously to each smaller arc where \(A\ne0\). In particular the restriction of \(S\) there is a \(C^1\) parametrization. Injectivity implies that its derivative cannot vanish identically on an interval, so every such interval contains a regular subarc. If \(u\) is one-sided \(C^{1,\beta}\), the identities
\[
 f'(z)=D_z u(z)-(L_i)_z(z,\bar z),\qquad
 g_i'(\bar z)=D_{\bar z}u(z)-(L_i)_w(z,\bar z)
\]
first give continuous derivatives up to the edge. The first partials of \(L_i,L_e\) are now Lipschitz. On a smaller closed arc and sector where \(A\ne0\), the preceding \(C^1\) result makes \(S\) Lipschitz as well. In (1) the coefficient and both history terms are consequently Lipschitz. Division by \(A\) gives the asserted \(\beta\)-Hölder derivative for \(S\).

Conversely a \(C^{1,\alpha}\) outer chart gives \(S\in C^{1,\alpha}\) on the corresponding closed inner sector. The differentiated wall identity gives \(f'=-(L_e)_z(z,S)-A S'\), hence continuous \(f'\). Its transposed identity gives continuous \(g_i'\), using the ordinary exterior first trace at the conjugate of the reflected point. A second application of the same two equations now gives \(\alpha\)-Hölder derivatives, since the first partials of every history term have become Lipschitz. Restricting the Goursat representation to the physical diagonal gives the claimed \(C^{1,\alpha}\) regularity. The first continuity step alone proves the \(C^1\) version.

## An ordered continuum with a different measured exponent at each wall

Normalize the exterior conformal coordinate \(F:\widehat{\mathbb C}\setminus C\to\{|\zeta|>1\}\cup\{\infty\}\) at infinity. Fix \(\epsilon>0\). For \(0<\alpha<1\) let the Jordan outer boundary of \(O_\alpha\) in this coordinate be the radial graph
\[
 b_\alpha(\theta)e^{i\theta},\qquad
 b_\alpha(\theta)=3-\alpha+\epsilon\sum_{j\ge1}
 2^{-j(1+\alpha)}(1+\cos(2^j\theta)).
\]
For increasing \(\alpha\) the first term strictly decreases and the other summands are nonincreasing. The closures of the outer domains are therefore strictly nested. Their harmonic midpoint walls are strictly nested by the maximum principle on the smaller annulus, as in the earlier construction.

The radial profile belongs to \(C^{1,\alpha}\). Indeed its termwise derivative is absolutely convergent. To bound an increment at distance \(h\) split its series at \(2^j=1/|h|\), bounding the lower terms by \(\epsilon |h|\sum 2^{j(1-\alpha)}\) and the upper terms by \(2\epsilon\sum 2^{-j\alpha}\). Both bounds are \(O(|h|^\alpha)\). Its derivative fails to belong to \(C^{0,\beta}\) on every open interval, for every \(\beta>\alpha\) with \(\beta<1\). Take a smooth nonnegative nonzero cutoff \(\chi\) supported in that interval. At \(N=2^j\) the Fourier coefficient of \(\chi b_\alpha'\) has a leading term of modulus \((\epsilon/2)N^{-\alpha}\widehat\chi(0)\). All other frequencies of \(b_\alpha'\) differ from \(N\) by at least \(N/2\); their coefficients have summable absolute values. Rapid decay of \(\widehat\chi\) makes their total \(O(N^{-M})\) for every fixed \(M\). A globally \(\beta\)-Hölder function has Fourier coefficients \(O(N^{-\beta})\), by subtracting its translate through \(\pi/N\). This contradicts the localized coefficient. Since the polar angle is a regular coordinate on this positive radial graph, and \(F^{-1}\) is conformal on its neighborhood, the physical outer boundary contains no regular \(C^{1,\beta}\) subarc.

In particular, each outer boundary contains no regular analytic arc. Each midpoint obstacle consequently has the same full natural continuation core \(C\) for every wave. Kellogg–Warschawski regularity gives the annular map and inverse \(C^{1,\alpha}\) up to this outer edge. Indeed a disk Riemann map of the entire Jordan domain \(O_\alpha\) has this regularity and a regular inverse. Composing its inverse with the annular map gives a conformal map between collars taking circle to circle. This map and its inverse extend holomorphically through the circles by Schwarz reflection, which proves the annular assertion. [Kellogg boundary regularity including the inverse](https://www.cambridge.org/core/journals/glasgow-mathematical-journal/article/on-kelloggs-theorem-for-quasiconformal-mappings/49DB5DA8799F666FF954C0E39AA09DB2)

Each nonzero real quadrature of the continued total is therefore \(C^{1,\alpha}\) up to the entire core and fails to be \(C^{1,\beta}\) on **every** open core arc whenever \(\alpha<\beta<1\). Indeed any such additional physical regularity would give a regular outer \(C^{1,\beta}\) subarc by (1). Equal far fields give equal physical continuations throughout the common core exterior. Distinct parameters have different exponents there, proving the claimed single-wave separation and recovering \(\alpha\) from the germ. The proof applies at shell resonances as well.

Finally, the earlier annular family whose outer radial function has a corner at each angle of a dense set has no regular \(C^1\) outer subarc. Its continued total field lacks one-sided \(C^1\) regularity on every open core arc. Every \(C^1\)-to-core reference with this same core is therefore separated from **all** those midpoint walls at each wave. Arbitrary analytic rivals with the same one-sided regularity profile remain possible under this criterion.
