# Three approximate angular marks per circle, with missing radii allowed

Let \(W\) be a filled \(C^2\) Jordan host sufficiently Hausdorff-close to the unit disk. Every \(7\le k\le7.5357\) and every single incident plane wave distinguishes it from a proposed distinct soft rival \(K\) satisfying the following geometric condition. Use the same enclosing-disk normalization as the [exact triple theorem](threefold-angular-spectrum.md).

For radii \(0.10<r<0.33\), apart from a measurable exception of **total radial length at most \(0.00015\)**, the circle at \(r\) contains three points of \(K\) whose three successive angular gaps all lie between **\(115^\circ\) and \(125^\circ\)**. Any such triple works independently at each good radius. Its orientation, the angular sizes of the gaps, the number of rival components, and the presence of additional material are unrestricted. The true wall needs no symmetry. The host Hausdorff threshold is qualitative.

## 1. A three-point Fourier estimate without exact angles

Write \(f(\theta)=\sum_n f_ne^{in\theta}\) for the restriction of a smooth zero-extended chamber test to a good circle. It vanishes at the three marked angles \(\theta_i\). We prove \(\sum_n n^2|f_n|^2\ge\sum_n p_n|f_n|^2\), where
\[
  p_0=0,\qquad p_{\pm1}=1.59^2,\qquad p_{\pm2}=1,\qquad
  p_n=4\quad (|n|\ge3).
\]
Let \(E\subset\mathbb C^3\) denote the orthogonal complement of the constant vector and \(P_E\) its projection. Write the three zero constraints as \(\mathbf1 f_0+A x+B y=0\), where \(x=(f_1,f_{-1})\), the two columns of \(A\) are \(e^{\pm i\theta_j}\), and \(y_n=\sqrt{n^2-p_n}\,f_n\) for \(|n|\ge2\). The \(n\)-th column of \(B\) is \((e^{in\theta_j})_j/\sqrt{n^2-p_n}\). The columns define a bounded map from \(\ell^2\), since their squared norms are summable. Put \(d=1.59^2-1\). A sufficient condition for \(d\|x\|^2\le\|y\|^2\) is positivity on \(E\) of \(AA^*-dBB^*\). Indeed \(P_E A\) is then invertible onto the two-dimensional space \(E\), and multiplying the inequality by its inverse and the adjoint of its inverse gives \(d\|(P_E A)^{-1}P_EB\|^2\le1\). The angular inequality follows.

The entries of the Hermitian matrix \(AA^*-dBB^*\) are \(H(\theta_i-\theta_j)\), where \(H\) is even and periodic. For \(0\le t\le2\pi\),
\[
 H(t)=2\cos t-dG(t),\qquad
 G(t)=\tfrac14+\tfrac23\cos t+\tfrac{19}{24}\cos(2t)
                -\tfrac12(\pi-t)\sin(2t).
\]
Indeed \(G(t)=(2/3)\cos(2t)+2\sum_{n\ge3}\cos(nt)/(n^2-4)\). Use \(1/(n^2-4)=[1/(n-2)-1/(n+2)]/4\) and \(\sum_{s\ge1}\sin(st)/s=(\pi-t)/2\) on the open period; continuity handles the endpoints.

With \(h_0=H(0)\), \(h_{ij}=H(\theta_i-\theta_j)\), the restriction in coordinates \((u,v,-u-v)\) has real diagonal \(2(h_0-h_{13}),2(h_0-h_{23})\) and off-diagonal \(h_0+h_{12}-h_{13}-h_{23}\). The first diagonal and the determinant are strictly positive on all **7,648** feasible interval boxes: the first two gaps have width \(0.1^\circ\), and the third is intersected with \([115^\circ,125^\circ]\) using the sum \(360^\circ\). Thus positivity holds for all allowed placements, including endpoints. [Arb verifier](three_point_guard_check.py)

## 2. The radial comparison tolerates omitted circles

Retain the actual Fourier angular energy outside the belt and on the exceptional radii. Within the good part of the belt replace it by the weights \(p_n\). The resulting separated form \(Q_{\rm bad}\) lies below the physical energy by the angular bound, first on smooth tests and then by energy closure. Let \(Q_{\rm all}\) use \(p_n\) throughout the belt. The discrepancy can increase energy only for \(|n|=1\), by \(d\int_{\rm bad}|f_n(r)|^2dr/r\), in radial norms omitting the common factor \(2\pi\). Since the order-one angular potential of \(Q_{\rm bad}\) is at least \(1/r^2\) throughout the disk, the fundamental theorem and the inequality \(2|vv'|\le |v|^2/r+r|v'|^2\) give
\[
   |v(r)|^2\le \int_0^r\bigl(|v(t)|^2/t+t|v'(t)|^2\bigr)\,dt
      \le Q_{{\rm bad},1}(v).
\]
The first inequality holds by density from regular profiles vanishing at zero. Thus \(\ Q_{\rm all}\le (1+d\,0.00015/0.10)\,Q_{\rm bad}\).

The ideal full-belt comparison has at most eight directions through \(7.545^2\). At that frequency, propagating the regular radial solutions through the two interfaces gives rim values \(F_1<-0.0012844\), \(F_2<-0.0059463\), \(F_4>0.00002664\). The order-one and order-two forms each dominate the free order-one form, which has at most two roots. Their negative rim values give just one each. All \(|n|\ge3\) dominate the free order-two form, which has only one root, and all \(|n|\ge4\) dominate the order-four comparison with positive rim value, hence have none. Order zero is unchanged and has two. This gives the eight-count with angular multiplicity. The computations, including
\[
     (1+d\,0.00015/0.10)\,7.536^2 < 7.545^2 ,
\]
are verified in the [same checker](three_point_guard_check.py). Nine physical directions through \(7.536^2\) would thus give nine ideal comparison directions through \(7.545^2\), a contradiction. The [fourteen pressure signs](radial-transfer-chambers.md) and [folded-wall transfer](hausdorff-one-wave-near-disk.md) supply exactly these physical directions in every hypothetical match.

## What worked and where certification ends

The Gram matrix uses the actual pairwise angles instead of treating an angular perturbation as a trace error near each point. This gives five-degree tolerances on the three gaps. For the radial omissions, only the dipole angular coefficients can lose the extra energy; their one-dimensional point evaluation gives the explicit length allowance. The test does not exclude rivals missing an entire substantial part of the belt or whose available triples are highly unbalanced.
