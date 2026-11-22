# Three-dimensional audit of the illuminated reflected rays

Use \(D\subset\mathbb R^3\) smooth, bounded, strictly convex, with both principal curvatures positive, and one prescribed incident plane wave \(e^{ikd\cdot x}\). Write \(\nu_p\) for the outward normal, \(\beta=-d\cdot\nu_p>0\) at an illuminated point, and \(a=d+2\beta\nu_p\). For every compact subset \(J\) of the illuminated boundary there exists \(k_J\) such that the physical scattered field satisfies
\[
                |w_k(p+ta)|<1,\qquad p\in J,\quad t>0,\quad k\ge k_J .
\]
Thus at those \(k\) a strictly enclosing arbitrary smooth sound-soft rival is excluded. The bound is uniform on each fixed \(J\); no uniform conclusion through grazing incidence enters this statement.

## Sources and hypotheses

The two Ecevit citations in the original planar argument treat two dimensions. For three dimensions use the physical normal-current expansion in Anand–Boubendir–Ecevit–Reitich, Theorem 2.1 with its differentiated remainder, and Theorem 3.1 at \(m=0\) for the illuminated leading coefficient. Their field is the acoustic Dirichlet plane-wave solution in \(\mathbb R^3\), with outward normal and incident phase \(+ikd\cdot x\). For \(b=k^{-1}e^{-ikd\cdot y}\partial_\nu U\) this gives \(b_0=2i\,d\cdot\nu\) on compact illuminated patches. The positive-side classical expansion of the Fock function and its derivatives makes \(b-b_0=O(k^{-1})\) in every fixed tangential derivative norm on these patches. On compact open-shadow patches \(b=O(k^{-\infty})\) in the same sense. At glancing a bound \(O_j(k^{j/3})\) suffices for any \(j\)-th tangential derivative; it follows from the differentiated transition expansion. The original Melrose–Taylor Theorem 9.27 is a glancing-neighborhood result. Citing it alone as a global symbol bound leaves out the illuminated and shadow regions. The three-dimensional current theorem explicitly states the remainder control and calculates the leading illuminated coefficient. [Three-dimensional current expansion](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_147.pdf) · [Melrose and Taylor](https://doi.org/10.1016/0001-8708(85)90093-3)

## Near the physical wall

Put the origin at \(p\), remove the incident phase there and use true normal coordinates \(d=(\alpha,-\beta),\ a=(\alpha,\beta)\), where \(\alpha\in\mathbb R^2,\ |\alpha|^2+\beta^2=1\). The wall is \(y=(s,f(s))\) with \(D^2f(0)=-\mathrm{II}<0\) and \(f\le0\). The exact layer has a minus sign, \(w=-\int\Phi_k\partial_\nu U\), and the tangential Fourier representation in two variables is
\[
 \Phi_k(X,Z)=\frac{ik}{8\pi^2}
       \int_{\mathbb R^2} e^{ik(X\cdot v+Z\gamma(v))}\frac{d^2v}{\gamma(v)},
 \quad \gamma(v)=\sqrt{1-|v|^2},\quad \Im\gamma\ge0,\qquad Z>0 .
\]
For \(x=ta\), the phase after inserting the incident factor of the current is
\[
 t(\alpha\cdot v+\beta\gamma)+s\cdot(\alpha-v)-f(s)(\beta+\gamma).
\]
It has a critical point \((s,v)=(0,\alpha)\) of critical value \(t\). With
\[
 A=2\beta\,\mathrm{II},\qquad G=I+\alpha\alpha^{\mathsf T}/\beta^2
       =(I-\alpha\alpha^{\mathsf T})^{-1}
\]
its four-by-four Hessian there is \(\bigl(\begin{smallmatrix}A&-I\\-I&-tG\end{smallmatrix}\bigr)\). The Schur complement is negative definite, the signature is zero, and the absolute determinant is \(\det(I+tGA)>0\), including at \(t=0\). The leading stationary coefficient is
\[
 \frac{-ik^2}{8\pi^2}\left(\frac{2\pi}{k}\right)^2
                 \frac{-2i\beta}{\beta}\det(I+tGA)^{-1/2}
       =-\det(I+tGA)^{-1/2}=-B(t).
\]
The eigenvalues in this determinant are positive since \(GA\) is similar to \(G^{1/2}AG^{1/2}\).

The local remainder after division by \(e^{ikt}\) is \(O(k^{-1})\) in \(C^1(0\le t\le1)\). In the central frequency neighborhood use the parameter Morse lemma including \(t=0\). Outside this neighborhood integrate in \(s\) along the real vector \((\alpha-v)/|\alpha-v|\). On a sufficiently small spatial cutoff the modulus of that directional phase derivative is \(\ge c(1+|v|)\), including for complex evanescent \(\gamma\). The phase has nonnegative imaginary part. Repeated integration by parts absorbs the cost \(O(k(1+|v|))\) of a \(t\) derivative, and \(1/|\gamma|\) is integrable near the circle \(|v|=1\). These estimates are first applied for \(t>0\); the uniform integrability and stationary expansion then extend the factored field and derivative to zero.

For the complementary source integral the distance stays bounded below on \(0\le t\le1\), uniformly on compact \(J\). A physical stationary point of \(L(y)=d\cdot y+|x-y|\) satisfies either \((x-y)/|x-y|=d\) or the reflection law. The backward incident ray out of \(x\) misses \(D\), since every \(x-ud,\ u\ge0\), has height \((t+u)\beta\) relative to the supporting plane at \(p\). At \(t=0\) the only intersection is \(p\). A second illuminated reflected stationary point would give a second strict minimizer of the convex function \(L\) over \(\overline D\). Indeed at any such point its gradient is the strictly inward normal \(2(d\cdot\nu)\nu\), whose scalar product with every other point displacement into the closed strictly convex body is positive. For \(t=0\) the same minimum at \(p\) follows from the triangle inequality, with equality only along the backward incident ray. Glancing stationary points would require the incident direction itself. Thus off the local cutoff, on the glancing and illuminated pieces, the tangential phase gradient is bounded below. Repeated nonstationary integrations then gain \(k^{-2/3}\) per derivative. Deep-shadow contributions have rapidly decreasing density. These arguments cover derivatives in \(t\) of the far-away source pieces.

On the wall the exact value is \(w=-1=-B(0)\) after phase removal. The \(C^1\) remainder therefore becomes \(O(t/k)\) on \([0,1]\). Both principal curvatures and \(\beta\) are bounded below on \(J\), implying \(1-B(t)\ge c_Jt\). This proves the strict near-wall bound, including at distances much smaller than \(1/k\).

## Extend to infinity

Set \(\tau=1/t\) for \(t\ge1\). The exact three-dimensional kernel \(e^{ik|ta-y|}/(4\pi |ta-y|)\) contributes amplitude \(1/(4\pi t|a-\tau y|)\), and the phase minus \(t\) extends smoothly to \(\tau=0\). The supporting plane gives \(|a-\tau y|\ge\beta\). At \(\tau=0\) the limiting stationary phase is \((d-a)\cdot y\). Its only illuminated critical point is \(p\), by strict positive curvature and the injective Gauss map; the antipodal normal is in the shadow. Its ordinary surface Hessian at \(p\) for \(\tau\ge0\) is \(A+\tau G^{-1}>0\). The two-dimensional positive signature contributes \(i(2\pi/k)\) to the leading term. Including the minus layer, \(b(0)=-2i\beta+O(k^{-1})\), and the radial amplitude gives \(-\beta/[t\sqrt{\det(A+t^{-1}G^{-1})}]=-B(t)\), matching the wall-side calculation. The usual compact-parameter remainders are \(O(k^{-1}t^{-1})\) after removing \(e^{ikt}\). The nonstationary and shadow estimates remain uniform at \(\tau=0\). Since \(\sup_{p\in J,t\ge1}B(t)<1\), the ray bound follows.

**What worked.** The wall-side Fourier representation avoids taking ordinary distance stationary phase at zero source separation. The exact Dirichlet trace is what makes the uniform derivative remainder useful arbitrarily close to the wall. The two physical choices of stationary direction and both signs of the Hessian give the same reflected coefficient in the overlapping regimes.

## What multiple rays exclude

Write \(S_D=\overline D+[0,\infty)d\), the closed forward shadow including \(D\). The union of the open reflected rays from *all* illuminated points is exactly \(\mathbb R^3\setminus S_D\). The supporting-plane argument already proves one inclusion. Conversely take a point \(x\notin S_D\). A minimizer \(p\) of \(L\) over \(\overline D\) cannot have zero gradient, since this would give \(x=p+ud\), \(u\ge0\). It is consequently on the smooth wall with \(d-(x-p)/|x-p|\) a strict inward normal. Tangential equality of two unit vectors then forces \(d\cdot\nu_p<0\) and \((x-p)/|x-p|=a(p)\). The strict-minimum argument proves uniqueness.

For a **fixed** competitor \(K\) with a point outside \(S_D\), select its reflected ray and use the threshold for that one source point. A farthest meeting with \(\overline K\) on the ray is approached from the unbounded common exterior and would force a zero of the total field. The two obstacles are distinguished at every sufficiently large \(k\). Unlike the strictly enclosing result, the threshold here can depend on \(K\) through how near the ray's reflection point lies to glancing.

There is a simultaneous, competitor-independent support test. For any fixed \(0<\eta\le1\), every equal-data rival at \(k\ge k_0(D,d,\eta)\) satisfies
\[
        h_K(e)\le h_D(e)\qquad (|e|=1,\ e\cdot d\le-\eta),
       \qquad h_D(e)=\max_{\overline D} e\cdot x .
\]
Indeed \(S_D\) lies in the supporting halfspace \(e\cdot x\le h_D(e)\), and its only point on the supporting plane is the unique support point of \(D\). All points of the closed opposite halfspace except this point are therefore on reflected rays \(p+ta\). Such a ray must have \(e\cdot a>0\): equality would require \(e\cdot p=h_D(e)\), hence \(\nu_p=e\) and \(e\cdot a=\beta>0\). From \(a=d+2\beta\nu_p\) it follows that \(2\beta>\eta\). A single compact illuminated source set \(\{\beta\ge\eta/2\}\) therefore supplies the uniform threshold. If \(h_K(e)=h_D(e)\) for even one of these normals, the rival must touch the support plane at precisely that same point. Its \(C^2\) wall has the same outward normal, and the epigraph of the larger local wall graph is in the unbounded common exterior because the ray from the contact along \(e\) lies there. The Dirichlet contact theorem forces the whole true boundary to be a common component. Thus any distinct connected equal-data rival must satisfy strict inequality in *every* one of the tested directions. This conclusion imposes no curvature hypothesis on that rival.

In particular, for any distinct fixed pair of smooth positively curved sound-soft convex obstacles, only finitely many wavenumbers can have equal one-wave data at a prescribed direction. If \(K\not\subset S_D\) or \(D\not\subset S_K\), use the preceding test on the relevant fixed obstacle. Otherwise both forward shadows coincide, since each is the smallest closed forward-invariant set containing its obstacle. For each transverse coordinate in the interior of their common projection the two upstream endpoints then agree. This gives an exposed open common wall patch, with both bodies on its downstream side, and the Dirichlet contact theorem in the workspace propagates it over the complete connected boundaries at any coincident frequency. Either way, distinct bodies have no arbitrarily high coincident wavenumbers. For the remaining bounded wavenumbers a fixed discrepancy component forces \(k^2\) to belong to its discrete Dirichlet spectrum, which gives finiteness.

**What multiple rays leave.** Let \(D=B_1(0)\) and \(K=B_{0.9}(0.3d)\). Both are strictly convex, they overlap, and neither contains the other. Yet \(K\subset B_1(0)+0.3d\subset S_D\), so every single open reflected ray from \(D\) avoids \(K\). This is a counterexample to a geometric implication about ray coverage. It supplies no equal-data pair. Reciprocity of the fixed-pair *comparison* above uses a separate large-frequency threshold for \(K\) when treating \(K\) as the true obstacle. That threshold is unavailable for an arbitrary smooth competitor of uncontrolled curvature and size.
