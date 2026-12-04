# Explicit boundary observation on a measurable part of a flat conformal edge

Let \(U\in H^1((0,1)\times(-1,1))\) solve \(U_{xx}+U_{yy}+V(x)U=0\) weakly, with zero trace at \(x=0\), and let \(K=\|V\|_\infty\). Real or complex fields are allowed. These hypotheses cover both a constant potential and \(V(x)=\mu a^2 e^{2x}\) in a logarithmic radial chart. Oddly reflect \(U\) and evenly reflect \(V\) across \(x=0\), writing \(u\) for the resulting solution in \((-1,1)^2\). Define
\[
 H=16(1+\sqrt K),\qquad C=6H,\qquad R=1/C,\qquad
 A=384(1+K)C^4\|u\|_{L^2((-1,1)^2)} .
\]
If \(A=0\), all conclusions hold for the zero field. Take \(|y_0|\le1/3,\ 0<\ell\le R/16\), \(I=[y_0-\ell,y_0+\ell]\), and measurable \(E\subset I\) of length at least \(\alpha |I|\), \(0<\alpha\le1\). With \(g(y)=u_x(0,y)\), put
\[
 \epsilon=\sqrt{2/|E|}\,\|g\|_{L^2(E)},\qquad
 \theta=\frac{\log 2}{\log(400/\alpha)}.
\]
For \(x\ge0,\ x+|y-y_0|\le2\ell\),
\[
       |U(x,y)|\le 5A\,x e^{\sqrt K x}\,
                 \min\{1,\epsilon/A\}^{\theta}.                 \tag{1}
\]
The same bound holds with \(\epsilon=2\|g\|_{L^1(E)}/|E|\). In particular it bounds the entire interior disk of radius \(\ell/4\) centered at \((\ell/2,y_0)\). For \(\alpha=10^{-12}\) the exponent exceeds \(1/50\). The admissible interval width \(R/8\) does not shrink with \(\alpha\).

## 1. Explicit tangential analytic radius

Let \(S_b(\xi)\) be the open square of coordinate half-width \(b\) centered at \(\xi\), and \(|\xi_x|,|\xi_y|\le1/3\). Tangential difference quotients commute with \(V(x)\); their interior estimates justify iterated tangential differentiation. For \(v=\partial_y^j u\) test with a squared cutoff equal to one on \(S_a(\xi)\), supported on \(S_b(\xi)\), with gradient at most \(1/(b-a)\) almost everywhere. Cauchy–Schwarz gives
\[
 \|\nabla v\|_{2,S_a}\le [\sqrt{2K}+2/(b-a)]\,\|v\|_{2,S_b}.
\]
At order \(m\), use \(m+4\) equal steps from half-width \(1/2\) down to \(1/4\). Every pure \(y\) derivative through order \(m+4\), and every derivative with one \(x\) derivative and total order at most \(m+4\), has \(L^2(S_{1/4})\) norm at most \([H(m+4)]^{m+4}\|u\|_2\). Odd reflection is a weak solution since the original trace is zero; no normal derivative of the reflected potential is taken.

For \(w=\partial_x\partial_y^m u\), the two needed second-normal terms are \(w_x=-\partial_y^{m+2}u-V\partial_y^m u\) and \(w_{xy}=-\partial_y^{m+3}u-V\partial_y^{m+1}u\). Thus \(w,w_x,w_y,w_{xy}\) obey the preceding bounds with an extra factor \(1+K\). The tensor product of the one-dimensional point estimates on intervals of length \(1/2\) gives \(|w(\xi)|\le2\sum_{i,j=0}^1\|\partial_x^i\partial_y^jw\|_{2,S_{1/4}}\). The same estimate applies to \(\partial_y^m u\). Now \((m+4)^{m+4}\le e^{m+4}(m+4)!\) and \((m+4)!\le m!4!2^{m+4}\). These inequalities yield
\[
   |\partial_y^m u(\xi)|+|\partial_y^m u_x(\xi)|\le A R^{-m}m! .
\]
Taylor expansion therefore defines both functions holomorphically in \(y\) on \(|z-y_0|<R\), for each fixed \(|x|\le1/3\). To identify the Taylor series with the real trace near an endpoint \(y_0=\pm1/3\), the same square proof works on the slightly larger central strip \(|\xi_y|\le 2/5\). In particular \(|g(z)|\le2A\) on the closed radius-\(R/2\) disk. All bounds were obtained from local \(L^2\) energy without a smoothness condition on \(V\) across the reflected wall.

## 2. Interpolation without a lower bound on the geometry of the observed set

Chebyshev's inequality supplies a subset of \(E\) of length at least \(\alpha\ell\) on which \(|g|\le\epsilon\), for either choice of \(\epsilon\). For any \(m\ge0\), greedily choose \(m+1\) points of this subset spaced by at least \(s=\alpha\ell/[4(m+1)]\). Indeed each selected point removes length at most \(2s\). Write \(y_j\) for these points in increasing order. At \(|z-y_0|\le2\ell\) the absolute sum of their Lagrange polynomials of degree \(m\) is at most
\[
       (3\ell/s)^m\frac{2^m}{m!}\le (200/\alpha)^m.
\]
Here the \(j\)-th denominator is at least \(s^m j!(m-j)!\). For the interpolation error use the contour formula on \(|w-y_0|=R/2\) with integrand
\[
        \frac{g(w)}{w-z}\prod_{j=0}^m\frac{z-y_j}{w-y_j}.
\]
Each numerator is at most \(3\ell\) and each denominator at least \(R/2-\ell\), so the ratio is at most \(3/7<1/2\). The contour radius divided by \(\min|w-z|\) is at most \(4/3\). Hence the complex supremum on the radius-\(2\ell\) disk is at most
\[
         \epsilon (200/\alpha)^m+2A\,2^{-m}.
\]
If \(0<\epsilon<A\), choose \(m=\lfloor\log(A/\epsilon)/\log(400/\alpha)\rfloor\). This gives \(5A(\epsilon/A)^\theta\). For \(\epsilon=0\) take \(m\to\infty\), and for \(\epsilon\ge A\) use the original bound \(2A\). Controlling the analytic remainder on the interpolation contour keeps the scarce-set amplification off that remainder.

## 3. Transfer the conormal estimate into the new half

For real fixed \(y\), set \(a(s,t)=u(s,y+it)\). Tangential analyticity gives the wave equation \(a_{ss}-a_{tt}=-V(s)a\), with initial value zero and initial velocity \(g(y+it)\). Use it on \(0\le s\le x,\ |t|\le x-s\) inside the holomorphic strip. The Taylor series for \(u,u_s\) converge uniformly on smaller disks, while the original equation gives \(u_{ss}=-u_{yy}-Vu\) almost everywhere. This justifies the one-dimensional forced wave formula with a bounded measurable \(V\), either by integration in the two characteristics or by approximation in the Bochner integral. Thus the solution is the half-integral of \(g\) on the initial characteristic segment minus the integral of \(Va/2\) over the characteristic triangle. If \(G=\sup_{|z-y_0|\le2\ell}|g(z)|\), the supremum on the horizontal slices of this triangle satisfies
\[
       M(s)\le sG+K\int_0^s(s-b)M(b)\,db .
\]
Iteration yields \(M(x)\le G\sinh(\sqrt K x)/\sqrt K\le Gx e^{\sqrt Kx}\), using \(Gx\) at \(K=0\). This proves (1).

For a lower-observation form let \(B_* = B_{\ell/4}((\ell/2,y_0))\). If \(\|U\|_{L^2(B_*)}\ge m_*>0\), (1) gives the explicit bound
\[
 \|g\|_{L^2(E)}
 \ \ge\ A\sqrt{|E|/2}
       \left(\frac{m_*}{5A\ell e^{\sqrt K\ell}|B_*|^{1/2}}\right)^{1/\theta}.
\]
On a physical rectangle obtained by isotropic rescaling by a length \(b\), use the dimensionless potential bound \(K=b^2\|V_{\rm phys}\|_\infty\), \(\|u\|_2=b^{-1}\|u_{\rm phys}\|_2\) for the reflected fields, and \(g(y)=b\,g_{\rm phys}(y_c+by)\). Any conformal-coordinate scale on the original normal derivative is applied separately.

## 4. Constants in the dipole edge chart

Take physical chart half-width \(b=10^{-15}\), \(\|V_{\rm phys}\|_\infty\le 100\), and let \(M\) be the physical one-sided \(L^2\) norm on \((0,b)\times(y_c-b,y_c+b)\). The normalized odd extension has norm \(\sqrt{2}M/b\). Hence \(K\le10^{-28}\), \(C<100\), and \(A\le10^{27}M\). In the two-sided square of physical half-width \(b/3\), use the reflected field and interpret second derivatives almost everywhere:
\[
 |U_{\rm phys}|\le A,\qquad
 |\nabla U_{\rm phys}|\le 2CA/b,\qquad
 |D^2 U_{\rm phys}|_{\rm F}\le 4C^2 A/b^2 .
\]
The second tangential derivative costs \(2C^2 A/b^2\), the mixed derivative costs \(CA/b^2\), and the differential equation bounds the second normal derivative by \((2C^2+K)A/b^2\). The chart conormal \(g_{\rm phys}=(U_{\rm phys})_x(0,\cdot)\) satisfies \(|g_{\rm phys}^{(j)}|\le A C^j j! / b^{j+1}\) for \(j=0,1,2\). All six physical norms are below \(10^{77}M\) when \(M>0\).

For physical interval half-width \(r=10^{-40}\), use \(\ell=r/b=10^{-25}<R/16\). Suppose \(\alpha=10^{-12}\), \(M\le 10^{100}\), \(0<s\le1\), and \(|g_{\rm phys}|\le 10^{-10000}s^{100}\) on a measurable subset of relative length at least \(\alpha\). Then \(\epsilon\le\sqrt 2\,10^{-10015}s^{100}\), and \(\theta>1/50\). On the physical disk of radius \(r/4\) centered at distance \(r/2\) inside the base, (1) gives
\[
 |U_{\rm phys}|\le 5e\,10^{-25}
        (10^{127})^{1-\theta}
        (\sqrt{2}\,10^{-10015})^\theta\,s^{100\theta}
       <10^{-95}s^2.
\]
The same implication holds with the coarser prior \(A\le 10^{800}\) if the conormal threshold is reduced to \(10^{-50000}s^{100}\). All these bounds concern derivatives in the conformal chart itself.

**What worked.** The interpolation powers depend explicitly on the observed length fraction, while the interior observation disk remains a fixed fraction of the whole short interval. The imaginary translation reduces the one-sided continuation to an ordinary wave equation. **What failed.** Truncating a Taylor polynomial first and then amplifying its remainder by the interpolation factor would impose an unnecessary width proportional to \(\alpha R\). The proof here uses the potential's independence of the tangent coordinate; the same constants have not been shown for general two-variable coefficients.
