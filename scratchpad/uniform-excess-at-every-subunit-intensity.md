# A volume-proportional scattered intensity excess at every threshold below one

Let \(C\subset\mathbb R^n\) be a nonempty bounded open set and \(U\in H^1_0(C;\mathbb C)\) a weak solution of \(-\Delta U=k^2U\) at \(k>0\). For any unit vector \(d\), let \(p=e^{ikd\cdot x}\) and \(w=U-p\). At every \(0\le c<1\),
\[
        \frac1{|C|}\int_C (|w|^2-c^2)_+\,dx
                 >\frac{(1-c)^3}{256}.                            \tag{1}
\]
The explicit constant is independent of dimension and of the chamber's volume, multiplicity and boundary regularity. It bounds **integrated excess divided by chamber volume**. A separate estimate controls the volume of the superlevel set itself. At half intensity the stronger coefficient \(1/72\) is available. [Superlevel volume](volume-above-a-scattered-amplitude-threshold.md) · [Half-intensity estimate](a-universal-half-intensity-gap-for-one-wave.md) · [Directional energy estimate](anisotropic-energy-cost-of-a-finite-list-split.md)

## The gradient where scattering exceeds a slightly higher threshold

Write \(\mathbb E\) for integration over \(C\) divided by \(|C|\), \(\mathbb E_B h=\mathbb E({\bf1}_B h)\), and \(D=\nabla/k\), with \(D_d=d\cdot D\). Put
\[
 z=\bar p U,\quad y=z-1,\quad e=\mathbb E(|y|^2-c^2)_+,\quad
 \ell=(1-c)/2,\quad s=1-\ell,\quad B=\{|y|>s\}.
\]
Here \(|y|=|w|\), \(s-c=\ell>0\), and \(0<\ell\le1/2\).

The complex field \(z\in H^1_0(C)\) satisfies \(D\cdot Dz+2iD_dz=0\). Set \(t=(1-c/|y|)_+\) for \(y\ne0\) and \(\eta(y)=ty\), with \(\eta(0)=0\). Use \(t=0\) at \(y=0\) when \(c>0\) and \(t=1\) everywhere when \(c=0\). As a real map of the complex plane, \(\eta\) is Lipschitz and monotone. Its radial and tangential derivative eigenvalues for \(|y|>c\) are \(1\) and \(t\), so its differential is bounded below by \(tI\). The same bound holds in the Sobolev chain rule at the joining circle because the derivative of \(|y|\) vanishes almost everywhere on the level set and the tangential derivative of \(\eta\) is zero.

Use the admissible test \(\eta(y)-\eta(-1)\). The constant on the right side disappears because \(\mathbb E D_d z=0\), by zero extension. Taking real parts and using the same weight \(t\) on both factors of the drift term gives
\[
 \mathbb E(t|Dz|^2)\le M:=\operatorname{Re}\mathbb E(Dz\cdot\overline{D\eta(y)})
 \le2\bigl(\mathbb E(t|D_dz|^2)\,\mathbb E(t|y|^2)\bigr)^{1/2}
 \le2\sqrt{M e}.                                                   \tag{2}
\]
Indeed \(|y|(|y|-c)_+\le(|y|^2-c^2)_+\). Thus \(M\le4e\). On \(B\), \(t\ge1-c/s=\ell/s\ge\ell\), yielding
\[
                          \mathbb E_B|Dz|^2\le4e/\ell .            \tag{3}
\]

Write \(\gamma=1-c=2\ell\) and \(\|f\|_B=(\mathbb E_B|f|^2)^{1/2}\). Since \(s^2-c^2=\ell(s+c)\ge\gamma/4\), one has
\[
 \|1\|_B\le 2\sqrt{e/\gamma},\qquad
 \|z\|_B\le4\sqrt{e/\gamma},\qquad
 \|Dz\|_B\le2\sqrt{2e/\gamma}.                                     \tag{4}
\]
For the middle bound, use \(\|z\|_B\le\|1\|_B+\sqrt{e+c^2\|1\|_B^2}\) and \(\gamma+4c^2\le4\). The last bound is (3). Thus the excess controls the gradient energy on the exceptional set as well as its mass.

## A real phase on the disk where scattering is small

The disk \(|z-1|\le s\) lies in \(\operatorname{Re}z\ge\ell\). For real \(a,b\) take \(g(a+ib)=\arctan(b/\max\{|a|,\ell\})\). This bounded Lipschitz function gives the actual argument on the disk and obeys
\[
                   |D_{\!z}g|\le1/\ell,\qquad
                   |z|\,|D_{\!z}g|\le1 .                          \tag{5}
\]
Indeed its derivative norm is \(1/|z|\) for \(|a|>\ell\) and \(\ell/(\ell^2+b^2)\) for \(|a|<\ell\). The tangential bounds hold on the joining lines.

Set \(\chi(x)=kd\cdot x+g(z(x))\), \(J=\operatorname{Im}(\bar U DU)\). Testing the weak equation against \(\chi U\) and taking imaginary parts gives the stationary current identity \(\mathbb E J\cdot D\chi=0\). This is a zero-trace test even on irregular \(C\), because the map \(z\mapsto zg(z)\) is globally Lipschitz by (5) and vanishes at zero. On \(C\setminus B\), \(\chi\) is a phase of \(U\) and
\[
           J\cdot D\chi=|z|^2|D\chi|^2\ge\ell^2|D\chi|^2 .
\]
The equality holds almost everywhere on the joining level too, by locality of Sobolev derivatives. On \(B\), \(DU=p(Dz+idz)\) and (5) give
\[
                  |J\cdot D\chi|\le (|z|+|Dz|)^2 .
\]
Current conservation therefore bounds \(\mathbb E_{C\setminus B}|D\chi|^2\) by \(\ell^{-2}(\|z\|_B+\|Dz\|_B)^2\). On \(B\), directly using (5) gives \(\|D\chi\|_B\le\|1\|_B+\ell^{-1}\|Dz\|_B\). Finally \(g(z)-g(0)\in H^1_0(C)\), so \(\mathbb E D\chi=d\). Jensen's inequality and (4) give
\[
  1\le\mathbb E|D\chi|^2\le
  \left[(8+4\sqrt2)^2+(2+4\sqrt2)^2\right]\,e/\gamma^3 .
\]
Here \(\gamma\le1\) and the bracket equals \(132+80\sqrt2<256\). This proves the strict inequality (1). Boundedness of \(C\) suffices for all coordinate multipliers.

## Consequences for one prescribed traveling wave

In the sound-soft problem \(U\) on each bounded complex-nonzero chamber of a candidate is such a Dirichlet eigenfunction, including at irregular interfaces. Its two independent real quadratures and simple lower ground state give \(|C|\ge2v_k\), where \(v_k\) is the volume of a ball with first Dirichlet eigenvalue \(k^2\). Thus for \(0<c<1\) and \(b>0\) bounded chambers the candidate's finite exterior budget \(B_{c^2}=\int_E (|w|^2-c^2)_+\) satisfies
\[
 B_{c^2}>
  \frac{(1-c)^3}{256}\sum_C |C|
  \ \ge\ \frac{(1-c)^3}{128}\,b v_k .
\]
At \(c=0\) the chamber sum still satisfies the estimate, and the integral over a reporting ball containing all bounded chambers can serve as the budget. In the full original-wave list of \(L\ge2\) smooth obstacles, some inclusion-minimal candidate has \(b\ge\lceil\log_2 L\rceil\). Its budget therefore exceeds \((1-c)^3 v_k\lceil\log_2 L\rceil/128\). A certified upper bound on the budgets of all minimal members can reject a proposed list size or force a singleton. These budgets use a candidate's own exterior field at the stated incidence. The proof leaves open whether any distinct obstacles have the same prescribed column. [Chamber reduction](one-chamber-nested-reduction.md) · [A minimal candidate carrying a comparison path](one-candidate-carries-a-finite-list-path.md)

The endpoint \(c=1\) permits arbitrarily small mean excess in the Dirichlet eigenfunction problem of (1). For example, on a disk take independent real first-excited modes \(\phi_1,\phi_2\) and \(U=\varepsilon(\phi_1+i\phi_2)\). As \(\varepsilon\downarrow0\), dominated convergence gives \(\mathbb E (|U-p|^2-1)_+\to0\). The prescribed exterior scattering problem fixes the normalization of its own chamber mode.

## Testing a candidate against the best plane wave on a known region

The comparison plane in (1) can be chosen after the original experiment. Let \(G\) be an open reporting region in which some whole bounded chambers of a specified candidate lie. Put \(q(c)=(1-c)^3/256\), or use \(q(1/\sqrt2)=1/72\). With \(U_D\) always the original physical field, form
\[
 T_c(D,G)=\inf_{\substack{|\xi|=1\\ a\in\mathbb C\setminus\{0\}}}
 \int_{G\cap E_D}
       \big(|U_D(x)/a-e^{ik\xi\cdot x}|^2-c^2\big)_+\,dx .
\]
If \(b_G\) chambers lie wholly in \(G\), then \(T_c(D,G)\ge q(c)\sum_{C\subset G}|C|\ge 2q(c)v_k b_G\), with the sum over these chambers. Apply (1) to \(U_D/a\) on each chamber, sum, then take the infimum. Passing to the infimum permits a non-strict inequality. **Any one trial pair \((a,\xi)\) giving an integral below \(2q(c)v_k\) excludes every complete chamber in \(G\).** This can use an unmeasured direction as a comparison function because it is only evaluated pointwise against the original solution.

For a finite collection of disjoint regions containing all the chambers with each chamber wholly in one region, take separate fits and sum the resulting integer bounds. The components of the interior of the compact complement of the common unbounded nonzero chamber give such a decomposition (or one may use a single enclosing ball). In particular a tested candidate with zero allowed chambers contains every matching rival. If it admits no proper nested replacement, it is unique. This optimization uses a candidate's field, including its continuation wherever that region meets hidden fluid. [One-wave chamber containment](one-chamber-nested-reduction.md) · [Nested replacement test](finite-list-leaf-lengths.md)

At \(c=0\) the amplitude optimization is explicit. If \(Y=G\cap E_D\) is bounded and has positive volume, then
\[
 T_0(D,G)=|Y|-
 \frac{\displaystyle\max_{|\xi|=1}\left|\int_Y U_D(x)e^{-ik\xi\cdot x}\,dx\right|^2}
      {\displaystyle\int_Y|U_D|^2\,dx}.
\]
This follows by minimizing the squared error over the complex scalar \(1/a\), allowing its zero limit. On any bounded chamber and for any comparison direction, the plane and directional-derivative test gives a squared error at least \(|C|/2\) for every normalization. Hence \(T_0(D,G)\ge b_Gv_k\). In the plane the two-sign directional estimate improves this to \(T_0(D,G)\ge1.22882\,b_Gv_k\). Its non-strict projection inequality is enough because the certified minimum of the scalar directional bound exceeds \(1.22882\). Thus one sufficiently large Fourier coefficient of the **original** total field in \(Y\) can exclude a chamber without locating its boundary. [Directional bounds](anisotropic-energy-cost-of-a-finite-list-split.md)

For several prescribed columns, replace the complex line spanned by \(U_D\) on \(Y\) by the span \(S\) of all the corresponding physical totals. On each bounded connected component of their joint nonzero set, every member of \(S\) is a zero-trace eigenfunction or vanishes identically. The native quadratures still give the two-ball volume bound on that component. Consequently
\[
    |Y|-\max_{|\xi|=1}\|\Pi_S e^{ik\xi\cdot x}\|_{L^2(Y)}^2
           \ \ge\ b_G^{\rm joint}\,v_k ,
\]
where \(\Pi_S\) is the ordinary \(L^2(Y)\) orthogonal projection and the count is of whole bounded joint components in \(G\). Indeed the left side is the minimum simultaneous fitting error over one comparison plane and a linear combination of the measured totals; the preceding single-mode lower estimate holds for every such combination on each component. The projection uses the finite Gram matrix of the original columns on \(Y\). This yields a deterministic rejection test at the prescribed directions even when the totals are linearly dependent on \(Y\). [Joint chambers for prescribed columns](finite-list-for-prescribed-columns.md)
