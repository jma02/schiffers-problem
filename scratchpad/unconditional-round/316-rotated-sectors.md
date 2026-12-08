# Counting pressure saddles with different phases

Let \(U=u+iv\) be the planar total field for one prescribed incident plane wave, and let \(C\) be a bounded connected component of its nonzero exterior. Use the one-sided \(C^{1,\mathrm{Dini}}\) class with connected exterior. The two real fields \(u,v\) are independent Dirichlet eigenfunctions on \(C\) at \(k^2\). Put \(J=u\nabla v-v\nabla u\). A constant rotation can put several stationary points of \(\arg U\) on the same zero quadrature only when their phases agree modulo \(\pi\). A variable rotation lets us count differently phased points in the same chamber at the cost of a calculable increase in the eigenvalue threshold. The estimates below also apply to a single proposed chamber at arbitrary obstacle size. [Chamber eigenfunctions](../../finite_list_short.tex#L312) · [Exact count at a common phase](315-current-order.md)

## The energy cost on each sign domain

Let \(\beta\) be real and bounded Lipschitz, constant outside a finite union of disks in the measured fluid outside a known enclosure of the native obstacle. Write
\[
 z+iw=e^{-i\beta}U,\qquad
 E=\int_{\operatorname{supp}\nabla\beta}
       \bigl(|U|^2|\nabla\beta|^2+|J\cdot\nabla\beta|\bigr)\,dx .
\]
All terms in \(E\) are available from the original exterior field. On a sign domain \(P\) of \(w\) in \(C\), let \(w_P\) be its restriction extended by zero. For \(a(f)=\int_C(|\nabla f|^2-k^2f^2)\) one has the exact identity
\[
                      a(w_P)=\int_P z^2|\nabla\beta|^2-J\cdot\nabla\beta .       \tag{1}
\]
In particular \(a(w_P)\le E\). For the proof put \(Y=(u,v)\), \(t=(-\sin\beta,\cos\beta)\), \(s=(\cos\beta,\sin\beta)\). The test functions \(t_j w_P\) have zero Dirichlet trace. Indeed \(w\) is continuous and zero on the bounded chamber frontier, so signed truncation inside its sign domain gives \(w_P\in H^1_0(C)\), and multiplication by a bounded Lipschitz function preserves that space. Sum the two weak equations tested with \(t_j w_P\). Using \(w=t\cdot Y\), \(z=s\cdot Y\), the terms left on \(P\) are \((w\nabla z-z\nabla w)\cdot\nabla\beta-w^2|\nabla\beta|^2\). The rotated current is \(z\nabla w-w\nabla z=J-|U|^2\nabla\beta\), which gives (1). This proof needs no second derivatives of the spatial cutoff.

## A test using measured patches

Suppose that near each of finitely many marked points \(p_i\) of this chamber, \(w\) has \(2m_i\) strict alternating sign spokes, with \(m_i\ge2\). Choose a small open measured patch on each spoke, connected to the spoke in its sign sector, and keep all patches disjoint. Set
\[
                      r=2+\sum_i(m_i-1).
\]
The planar graph count gives at least \(r\) distinct sign domains containing marked patches. It uses disjoint trees in each sign domain to connect spoke tips and Euler's formula, so the field can have any zero set away from the marks. [Proof of the graph count](315-current-order.md#several-stationary-points-at-the-same-clock-phase)

For a measured patch \(K\), write \(G_K=\int_K YY^T\). Its smaller eigenvalue is positive. A real dependence on an open patch would continue throughout the true exterior, contradicting the two incident quadratures at infinity. Define
\[
 A=\min_K\lambda_{\min}(G_K),\qquad B=\max_K\lambda_{\max}(G_K),\qquad
 M=\min_K\int_K w^2>0.
\]
Then a necessary condition on any bounded open enclosure \(Q\supset C\) is
\[
 \lambda_{r+1}(Q)\le\lambda_{r+1}(C)
        \le k^2+\frac{2E}{M}\left(1+(r-1)B/A\right).                 \tag{2}
\]
When \(\beta\) is constant on each marked patch, with possibly different constants, the sharper bound
\[
             \lambda_{r+1}(C)\le k^2+2(r-1)E/A                         \tag{3}
\]
also holds.

To prove these bounds, take one marked patch in each of \(r\) distinct domains and keep the restrictions from the first \(r-1\). Form \(f=a_1u+a_2v+\sum_{j<r}c_j w_{P_j}\) with \(a=(a_1,a_2)\). The omitted patch gives \(\|f\|^2\ge A|a|^2\), and on the chosen patches the triangle inequality gives \(M\sum c_j^2\le2\|f\|^2+2(r-1)B|a|^2\). These inequalities also prove that the span has dimension \(r+1\). The two physical eigenfunctions are form-orthogonal to every Dirichlet trial at the shift \(k^2\), and the sign restrictions have disjoint mass and energy. Consequently \(a(f)\le E\sum c_j^2\), proving (2). For constant rotations the chosen patch integrals bound \(\|f\|^2\) below by \(A(|a|^2+\sum_{j<r}|a+c_jt_j|^2)\) with unit \(t_j\). Using \(|c_j|^2\le2|a+c_jt_j|^2+2|a|^2\) gives (3).

For genuine stationary points, take \(\beta=\arg U(p_i)\bmod\pi\) in disjoint smaller disks about them. Smooth or piecewise linear cutoffs may return to a single clock angle in the measured annuli around those disks. The vanishing order of the local, constantly rotated quadrature gives its \(2m_i\) spokes. No winding hypothesis is needed. Formula (2) also allows a designed rotation in a disk on which the measured field admits a smooth phase \(\theta\). For example, setting \(\beta=\theta-\operatorname{Re}((x_1-p_1+i(x_2-p_2))^2)\) near its center imposes four alternating sign sectors even if there is no stationary point of the original phase there. Interpolate to a constant within the measured disk, compute \(E,M,A,B\), and use (2) with those values.

In units \(k=1\) at native radius at most 2.367, the forced chamber fits in a polygon with \(\lambda_6(Q)>(5021/5000)^2\). Three ordinary saddles in that chamber give \(r=5\). If the measured error in (2) or (3) is at most \((5021/5000)^2-1\), the proposed chamber is excluded. With two ordinary saddles \(r=4\), an error at most \((1025/1024)^2-1\) excludes any rival fitting in a disk of radius 5.05 with arbitrary center. For a test of the whole list one must show that every possible witnessing chamber contains sufficient marked patches, or reject each possible assignment of the measured nonzero components. Marks in different chambers cannot be pooled in (2). At any size the same proof works on disjoint chambers of the finite-list witness: for a common threshold, their trial dimensions add by zero extension. [Five-mode polygon and strict gap](315-list-two.md) · [Two-disk count and chamber placement](315-two-disks.md)

## A check with distinct stationary phases

Take \(k=1\) and the exact entire Helmholtz field
\[
 u=\cos x,\qquad v=\cos y+\varepsilon\cos((x+\sqrt3 y)/2),\qquad
 \varepsilon=10^{-13}.
\]
At \((0,0),(2\pi,0),(4\pi,0)\) the gradients vanish. The phase angles are respectively \(\alpha_+,\alpha_-,\alpha_+\), with \(\alpha_\pm=\arctan(1\pm\varepsilon)\). No fixed real quadrature has a zero at all three. Use \(\alpha_+\) except on the middle disk of radius one, where \(\beta=\alpha_-\) through radius \(1/2\) and interpolates linearly to \(\alpha_+\). At each center the local rotated imaginary part has alternating signs on the four axial spokes through radius \(1/4\). In coordinates centered at the mark its numerator is \(\cos y-\cos x\) plus \(\pm\varepsilon(\cos((x+\sqrt3 y)/2)-\cos x)\). Along the axes the second term is bounded by \(2\varepsilon(x^2+y^2)\) and the leading difference has magnitude at least \((x^2+y^2)/3\) at these radii.

Place a square of side \(1/16\) at each spoke tip. On a horizontal spoke square, \(7/32\le|x|\le9/32\), \(|y|\le1/32\), and the sign stays strict. The vertical squares interchange the two coordinates. For \(\varepsilon=0\), the variance of \(\cos x\) on the horizontal interval is at least \((1/5)^2(1/16)^2/12\), since \(|\sin x|>1/5\). This follows by applying the derivative bound to the difference of two independent uniform coordinates. The mean square of \(\cos y\) exceeds \(0.98\). Independence of the coordinates lower bounds the determinant of the normalized two-function Gram matrix by the product of these two quantities, and its trace is at most two. After multiplication by the square's area and perturbation by at most \(4\varepsilon(1/16)^2\) in operator norm, every marked Gram matrix has \(\lambda_{\min}>2\cdot10^{-8}\). On the transition disk \(|U|,|\nabla U|\le2\), \(|\nabla\beta|\le4\varepsilon\) and \(E<100\varepsilon\). Formula (3) gives an error below \(0.0041\), smaller than the certified polygon gap. [Rational verification](316-rotated-sectors.py)

This checks the rotation estimate on exact local Helmholtz data. The superposition is a control field, not a physical scattering counterexample. The remaining issue for unconditional uniqueness is to force enough sign sectors with sufficiently small rotation cost in the chamber of every possible pair. The two-candidate reduction alone supplies neither the marked patches nor the cost bound.
