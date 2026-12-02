# Torsional rigidity and the two physical quadratures

Let \(C\) be any bounded, connected nonzero chamber of the physical pressure for a sound-soft obstacle at wavenumber \(k\). Write \(T(V)=\int_V\tau_V\) for Dirichlet torsional rigidity, where \(-\Delta\tau_V=1\) and \(\tau_V\in H^1_0(V)\). For the ball \(B_0\) with \(\lambda_1(B_0)=k^2\),
\[
                   T(C)>2T(B_0).
                   \tag{1}
\]
This holds in every dimension \(n\ge2\), independently of the planar Pólya preprint. Consequently each measured hidden component \(G\) permits at most \(\lceil T(G)/(2T(B_0))\rceil-1\) simultaneous bounded chambers. This budget can replace any larger room budget in the list bound. In the plane \(T(B_0)=\pi j_{0,1}^4/(8k^4)\). [Area budget and finite-list reduction](225-hidden-area.md)

Indeed, a nonzero real projection \(w\) is an excited Dirichlet eigenfunction in \(C\), so both sign sets \(V_\pm=\{\pm w>0\}\) are nonempty. Their positive-part trials yield \(\lambda_1(V_\pm)\le k^2\). The Kohler–Jobin inequality \(\lambda_1(V)T(V)^{2/(n+2)}\ge \lambda_1(B_0)T(B_0)^{2/(n+2)}\) gives \(T(V_\pm)\ge T(B_0)\). Variationally \(T(V)=\sup_{h\in H^1_0(V)}(2\int h-\int|\nabla h|^2)\). Extending the maximizing sign-set torsions by zero gives \(T(C)\ge T(V_+)+T(V_-)\), with strict inequality. The two extensions have zero trace along an interior regular nodal patch of \(w\), while the unique maximizer \(\tau_C\) is strictly positive there. Such a patch exists between the two nonempty sign sets. For instance, an interior positive ball can be chosen touching \(\{w=0\}\) strictly inside \(C\), by approaching an interior frontier point of \(\{w>0\}\) and taking a ball of radius the distance to that sign frontier. The Hopf lemma gives a nonzero gradient at its contact. The same disjoint-extension argument across chambers gives \(T(G)\ge\sum_{C\subset G}T(C)\). [Brasco, *On torsional rigidity and principal frequencies*](https://www.numdam.org/articles/10.1051/cocv/2013065/)

There are cases where the torsion test works beyond the area range. For example, a rectangular component of length \(15/k\) and width \(13/(5k)\) has scaled area \(39>12\pi\), and \(k^4T(G)<15(13/5)^3/12<22\), below \(2k^4T(B_0)>26\). Compare the torsion to the barrier \(y(h-y)/2\) when the sides bounding the width are \(y=0,h\). The width Poincaré test also settles this rectangle. Its geometry illustrates the different information the two scalar bounds use. The test transfers to irregular enclosures by domain monotonicity.

## A planar bound from the means of the two phases

Let \(u,v\) be any real \(L^2(C)\)-orthonormal basis of the span of the two physical quadratures. Put \(p=k[(\int_Cu)^2+(\int_Cv)^2]^{1/2}\), which is unchanged by a basis rotation. Then
\[
 k^4T(C)>
 \frac{\pi^2}{8}
 \left(\frac1{2\pi}\int_0^{2\pi}
 \max\left\{p|\cos t|,\sqrt{(8\pi-p^2\cos^2 t)_+}\right\}\,dt\right)^2 .
 \tag{2}
\]
In particular, if both spatial means vanish then \(k^4T(C)>\pi^3\), about \(31.006\), compared with the universal two-sign charge near \(26.27\). For \(0\le p^2\le8\pi\), (2) implies \(k^4T(C)>\pi^3(1-p^2/(16\pi))^2\). A first-doublet model with both means zero is the angular dipole on a disk of radius \(j_{1,1}/k\). Removing the dipole's central common zero leaves its torsion unchanged. Formula (2) applies to candidates whose chamber means are known or bounded, without assuming a vanishing mean for arbitrary physical waves.

To prove (2), rotate the basis so \(k\int_C w_t=p\cos t\) for \(w_t=u\cos t+v\sin t\). The planar Payne–Rayner inequality on each sign gives
\[
 k^2\left(\int_C(w_t)_\pm\right)^2\ge4\pi\int_C(w_t)_\pm^2.
 \tag{3}
\]
For irregular sign components, (3) follows directly on the compact positive levels of either \(\pm w_t\) since \(w_t\) is continuous and zero on the frontier of \(C\). If \(A(s)\) is the superlevel area and \(I(s)\) its integral of \(\pm w_t\), coarea, the Helmholtz equation and the planar isoperimetric inequality give \(4\pi A(s)\le k^2 I(s)(-A'(s))\). Multiply by \(s\), use \(I'(s)=s A'(s)\) and integrate to get (3). The nonconstant analytic eigenfunction has critical set of measure zero, which justifies the absolute-continuity identities. [Payne and Rayner, *An isoperimetric inequality for the first eigenfunction in the fixed membrane problem*](https://doi.org/10.1007/BF01593198)

Set \(a_\pm=k\int_C(w_t)_\pm\), so \(a_+-a_-=p\cos t\). Adding (3) for the two signs gives \(a_+^2+a_-^2\ge4\pi\), as \(\|w_t\|_2=1\). Hence \(k\int_C|w_t|=a_++a_-\) dominates the maximum in (2). Set \(\rho=(u^2+v^2)^{1/2}\). Averaging over \(t\) gives the identity \(\operatorname{avg}\int_C|w_t|=(2/\pi)\int_C\rho\). Moreover \(\rho\in H^1_0(C)\) and \(\int_C|\nabla\rho|^2<2k^2\). The difference is the integral of \(|u\nabla v-v\nabla u|^2/\rho^2\); it is positive on some ball by independence and analytic continuation. The variational torsion bound \(T(C)\ge(\int_C\rho)^2/\int_C|\nabla\rho|^2\) proves (2). The simplified inequality follows from \(\sqrt{1-x}\ge1-x\) on \([0,1]\) and the angular average of \(\cos^2t\).

There is also a lower bound for a large mean. If \(q=k^2/\lambda_1(C)>1\), the spectral expansion of the torsion yields \(k^4T(C)\ge4\pi q^2+p^2\). Indeed (3) for a normalized positive ground state, replacing \(k^2\) by \(\lambda_1(C)\), bounds its spectral contribution below by \(4\pi q^2\). The two mutually orthogonal physical modes contribute exactly \(p^2\). For the ground state on a rough \(C\), the Payne–Rayner bound follows also by smooth connected inner exhaustion because the normalized positive ground states converge in \(L^2\) by compactness, simplicity and the min–max principle. This last estimate and (2) can be used together. A smaller chamber eigenvalue or sufficiently large means can raise the torsion charge. No uniform improvement of (1) for all possible means follows from these calculations.
