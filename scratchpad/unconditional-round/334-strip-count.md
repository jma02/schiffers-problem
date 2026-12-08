# Counting one-wave candidates by the area outside an infinite strip

Let \(F\) be the attainable full complex far field of one prescribed traveling plane at \(k>0\) in the plane. Let \(H_F\) be the complement of the unbounded nonzero chamber of its exterior total field. This compact set, determined by continuation of the measured field from infinity, contains every candidate and its bounded chambers. In the variational regular-closed class one may equivalently use the greatest matching solid for area: regularizing the unbounded chamber changes its complement only on fluid zeros, a set of area zero. Fix any infinite strip \(S\) of full width \(0<w<\pi/k\) and put
\[
 \Lambda=\pi^2/w^2,\qquad \gamma=\sqrt{\Lambda-k^2},\qquad
 p(w,k)=\frac{3w^3\gamma}{\pi^2}
       =\frac{3w^2}{\pi}\sqrt{1-(kw/\pi)^2}.
\]

**Each bounded chamber requires strictly more than \(p(w,k)\) of area outside \(S\).** For \(b\ge1\) disjoint chambers in one field the price is \(b\,p(w,k)\). Consequently
\[
               |H_F\setminus S|\le p(w,k)
      \quad\Longrightarrow\quad\text{the full regular-closed list is a singleton}.
                                                                    \tag{1}
\]
Here the solids are compact with connected exterior and variational sound-soft walls. Neither the length of the material along the strip nor its total area occurs. The strip may be chosen after measuring \(F\); even an independently certified upper bound on \(|H_F\setminus S|\) suffices. For instance \(kw=\pi\sqrt{2/3}\) gives \(p(w,k)=2\pi/(\sqrt3\,k^2)\). [Common exterior and chamber count](../../finite_list_short.tex) · [Greatest variational solid](../one-chamber-nested-reduction.md)

For the one-sided \(C^{1,\mathrm{Dini}}\) class put \(B=\max\{0,\lceil |H_F\setminus S|/p(w,k)\rceil-1\}\). The full list has at most \(2^B\) members, of which at most \(1+B\) are connected. Indeed the comparison tree puts at least \(\lceil\log_2 L\rceil\) distinct bounded chambers in one matching field for a list of size \(L\), and at least \(L_c-1\) for its connected sublist. For (1) in the larger rough-wall class, any two distinct matching solids yield one bounded native chamber for at least one generator by the variational nested reduction. These uses of the one-chamber bound require different geometric hypotheses. [Comparison-tree theorem](../../finite_list_short.tex) · [Rough discrepancy modes](312-rough-recovery.md)

## A trace estimate in one unbounded direction

Write \(x\) along the strip, \(y\) across it. Let \(\Omega\) be the union of finitely many charged bounded open chambers. For its open vertical section \(\Omega_x\), let \(L_y(x)\) be the one-dimensional Dirichlet Laplacian on its interval components and let
\[
                  V(x)=(\Lambda-L_y(x))_+
\]
act as zero on the complement in \(Y=L^2(\mathbb R_y)\). This is a nonnegative finite-rank operator: only intervals of length greater than \(w\) contribute. The ordered eigenfunctions on an interval are its normalized sines. These formulas give measurable kernels. For instance enumerate rational points of the \(y\)-line, assigning each component to its first rational point and finding its endpoints by suprema over rational subintervals contained in \(\Omega_x\).

An interval of length \(l>w\), with \(t=l/w\), contributes
\[
       \frac{\pi^2}{w^2}\sum_{j<t}(1-j^2/t^2)
          \ <\ \frac{2\pi^2}{w^3}(l-w).
\]
For \(1<t\le2\) use \(1-t^{-2}<2(t-1)\). For \(t\ge2\) the sum is less than \(t\le2(t-1)\). An interval of length \(l\) has at least \((l-w)_+\) length outside the width-\(w\) band. Thus
\[
      \int_{\mathbb R}\operatorname{tr}_Y V(x)\,dx
            \ \le\ \frac{2\pi^2}{w^3}|\Omega\setminus S|.             \tag{2}
\]
The inequality is strict if its left side is positive. Information about the actual interval lengths may be retained before this last comparison.

Zero-extend the Dirichlet trials to the plane. For almost every \(x\) their slices belong to \(H^1_0(\Omega_x)\), by approximation by compact smooth tests on the chambers and subsequential convergence in the one-dimensional form norm. Therefore
\[
       \int (\Lambda\|u(x)\|_Y^2-\|\partial_y u(x)\|_Y^2)\,dx
            \ \le\ \int \langle u(x),V(x)u(x)\rangle_Y\,dx.            \tag{3}
\]
Suppose a trial space has dimension \(m\), all its Rayleigh quotients are at most \(k^2\), and at least one is strictly smaller. Orthonormalize in the Hilbert norm
\[
        \|u\|_{\mathcal H_\gamma}^2
              =\int_{\mathbb R}(\|\partial_xu(x)\|_Y^2+
                                          \gamma^2\|u(x)\|_Y^2)\,dx .
\]
The Rayleigh bound and (3) give \(\|u\|_{\mathcal H_\gamma}^2\le\int\langle u,Vu\rangle\). For any orthonormal basis the sum of the inequalities is strict: the original Rayleigh deficit is a nonzero nonnegative form on the finite-dimensional space.

Evaluation at \(x\) sends \(\mathcal H_\gamma=H^1(\mathbb R_x;Y)\) into \(Y\) with squared norm \(1/(2\gamma)\). The scalar evaluation representer is \(e^{-\gamma|x-\cdot|}/(2\gamma)\); tensoring with a unit vector of \(Y\) gives the vector-valued bound. Bessel's inequality against each eigenvector of \(V(x)\), then summation and integration, give
\[
   m< \sum_{i=1}^m\int\langle u_i,V u_i\rangle
          \ \le\ \frac{1}{2\gamma}\int\operatorname{tr}_Y V
          \ \le\ \frac{\pi^2}{w^3\gamma}|\Omega\setminus S|.          \tag{4}
\]
Each chamber has a simple real ground state strictly below \(k^2\) and two independent real pressure quadratures at \(k^2\). Their extensions from different chambers have disjoint supports and vanishing cross energies. Taking \(m=3b\) proves the claim, including cases where walls or their intersections have no smoothness.

## The individual ground states and the exact cutoff

The one-dimensional operator-valued Lieb–Thirring inequality bounds the sum of the square roots of the negative eigenvalue magnitudes of \(-\partial_x^2\otimes I_Y - V(x)\) by \(\tfrac12\int \operatorname{tr}_Y V(x)\,dx\). Here \(Y\) is separable and (2) supplies the trace integrability. By (3) its form is at most the Dirichlet form on \(\Omega\) shifted by \(-\Lambda\), on the zero-extended trial domain. Min–max thus gives
\[
 \sum_j(\Lambda-\lambda_j(\Omega))_+^{1/2}
   \ \le\ \tfrac12\int\operatorname{tr}_Y V
   \ \le\ \frac{\pi^2}{w^3}|\Omega\setminus S| .
                                                                    \tag{5}
\]
The second inequality is strict when the sum is nonzero. Equivalently apply min–max to the direct sum of the separate chamber spaces, including if two chamber frontiers meet. For \(kw\le\pi\), each chamber \(C\) contributes at least
\(\sqrt{\Lambda-\lambda_1(C)}+2\sqrt{\Lambda-k^2}\). At the cutoff \(kw=\pi\) the two threshold modes contribute zero, but the strictly lower ground state still forces
\[
              |\Omega\setminus S|>
                  \frac{w^3}{\pi^2}\sum_C\sqrt{k^2-\lambda_1(C)} .
\]
The ground-state gaps here depend on the chambers. [Hundertmark, Laptev and Weidl, Theorem 3.1](https://www.ma.imperial.ac.uk/~alaptev/Papers/hlw.pdf#page=4)

## A bound using one proposed geometry

Suppose \(K\) produces the data and a matching rival \(D\) protrudes from \(K\), so \(D\not\subset K\). If \(D\subset S\), the discrepancy \(C\) in the exterior of \(K\) forced by the protruding material satisfies \(C\setminus S\subset(\operatorname{conv}K\setminus K)\setminus S\). A point outside both \(S\) and \(\operatorname{conv}K\) can escape along one of the two rays parallel to the strip without meeting either obstacle. The discrepancy supplies the same three Dirichlet trials even if it contains further complex zero sets. Hence
\[
       |(\operatorname{conv}K\setminus K)\setminus S|>p(w,k).
\]
Equivalently if \(D\subset S\) is taken as the true solid, every distinct matching \(K\) failing to contain \(D\) pays this area. The bound complements the square-well estimate, which stays positive as \(w\downarrow0\). As \(kw\uparrow\pi\), (4) decreases only as \(\sqrt{1-(kw/\pi)^2}\), while the square-well expression is \(O((1-kw/\pi)^3)\): its admissible \(s\) differ from one by \(O(1-kw/\pi)\), and \(\cos(skw/2)=O(1-kw/\pi)\). No convexity or size restriction on the protruding geometry is used apart from the specified covering strip. [Convexity defect and independently oriented strips](334-width.md)

## Sharp leading area for a prescribed number of spectral modes

For every fixed integer \(m\ge1\), the leading area \(m w^3\gamma/\pi^2\) in (4) is optimal for \(m\) spectral modes as \(kw\uparrow\pi\). Fix \(w>0\) and send \(\gamma\downarrow0\), with \(k^2=\Lambda-\gamma^2\). Choose a smooth nonnegative fixed \(f\) of compact support with integral one. Widen the strip symmetrically to width \(l(x)=w+\delta f(x)\) in one window. The normalized first transverse profile
\[
  \varphi_x(y)=\sqrt{2/l(x)}\cos\big(\pi y/l(x)\big),
       \quad |y|<l(x)/2 ,
\]
is extended by zero. Its squared transverse derivative norm is \(\pi^2/l(x)^2\), \(\langle\varphi_x,\partial_x\varphi_x\rangle=0\), and \(\|\partial_x\varphi_x\|_2^2\le C_w\delta^2|f'(x)|^2\) for small \(\delta\). The moving endpoints contribute no delta terms to the first weak derivative because the profile vanishes there.

Use the longitudinal trial \(g_\gamma=e^{-\gamma |x|}\). Then \(\int(|g_\gamma'|^2+\gamma^2|g_\gamma|^2)=2\gamma\). The Dirichlet form of \(g_\gamma\varphi_x\) minus \(k^2\) times its mass is
\[
             2\gamma-\frac{2\pi^2}{w^3}\delta
                         +O_{w,f}(\gamma\delta+\delta^2).
\]
Here \(\int f=1\), \(g_\gamma^2=1+O_f(\gamma)\) on its support, and the derivative cost of the transverse profile is quadratic. Taking
\(\delta=(w^3/\pi^2)\gamma(1+\sqrt{\gamma w})\) makes the form strictly negative. The strict inequality permits compactly supported smooth approximation inside the widened strip. For each \(\gamma\), translate \(m\) copies of the localized trial and the widening windows far enough apart to give disjoint supports and place them in a bounded truncation of the strip with its ends rounded inside \(S\). All \(m\) trials have Rayleigh quotient strictly below \(k^2\), and the area outside \(S\) is exactly
\[
                  m\delta=(1+o(1))\,m w^3\gamma/\pi^2 .
\]
In particular take \(m=3b\). The example establishes optimality for the spectral count. A physical ambiguity would in addition need an exact eigenvalue with two traveling-wave quadratures on each discrepancy chamber. The construction supplies neither a matching obstacle pair nor sharpness for physical one-wave uniqueness.
