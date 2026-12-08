# What the first measurement must show on a line and a circle

Suppose a true planar obstacle fits in a known disk of radius \(R\), with \(kR\le 2.367\). Work in units \(k=1\) centered on the disk and use the \(C^{1,\mathrm{Dini}}\) class of the [two-candidate theorem](231-list-two.md). Its polygon \(Q\) encloses every rival. A distinct rival forces a bounded component \(C\) of the true exterior nonzero field. This component lies in \(Q\) and crosses two opposite caps along one of 28 axes. The outgoing expansion determines the total field \(U\) and its derivatives on every cut used below. The tests use one fixed illumination. The assignment of the observed intervals to \(C\) is the unknown.

## A line across the rear cap

For a listed axis \((a,b)\) take the unit coordinate \(s=-(ax+by)/\sqrt{a^2+b^2}\), with the other coordinate along the line. Fix \(3\le t\le 3.10\). Take the smallest aligned rectangle containing \(Q\cap\{s\ge t\}\) with base on \(s=t\). Pad its height away from the base and its width about the midpoint by the factor \(1001/1000\). Denote the resulting dimensions by \(H,W\). The [rational verifier](311-rear-rectangles.py) clips the polygon at \(t=3\) with outward rounding. For all 28 axes it gives
\[
 \lambda_1(\mathcal R)=\pi^2(H^{-2}+W^{-2})>1.008
\]
on each padded rectangle of positive height \(\mathcal R\). Increasing \(t\) can only decrease either unpadded dimension.

On the witnessing axis the chamber intersects the line for every such \(t\), by the [opposite-cap area and connectedness result](310-opposite-caps.md). List the zeros of the **complex** \(U\) on the base. There are finitely many. A line restriction is analytic and cannot vanish identically since the incident wave has modulus one and the scattered wave decays at infinity. The chamber intersection \(E\) is a nonempty union of intervals between successive zeros, since the whole line is outside the true disk and \(C\) is bounded.

For every real quadrature \(q=\alpha\Re U+\beta\Im U\), put \(f=1_E q\) on the base. The same \(E\) must work for every \((\alpha,\beta)\ne(0,0)\). In the tangent coordinate \(0<y<W\), a necessary condition is
\[
 \int_E q(-\partial_s q)\,dy >
     \sum_{n\ge1} m_n\left|\int_0^W f(y)\sqrt{2/W}\sin(n\pi y/W)\,dy\right|^2 .
 \tag{1}
\]
Here \(m_n=z_n\coth(Hz_n)\), \(z_n^2=(n\pi/W)^2-1\). Use \(m_n=1/H\) at zero and \(m_n=\xi\cot(H\xi)\) for \(z_n=i\xi\). Coercivity excludes poles. Some low terms can have negative sign. Once all negative terms are retained, a finite partial sum provides a lower bound.

To prove (1), extend the chamber restriction \(q|_C\) by zero. It belongs to \(H^1\) because it is a Dirichlet chamber mode. Its restriction \(z\) to the rectangle has trace \(f\) on the base and zero trace on the other sides. Its shifted energy \(\int_{\mathcal R}(|\nabla z|^2-z^2)\) equals the left side of (1). For the cut identity, test the weak chamber equation with \(q|_C\) times a smoothed step in \(s\) and pass to the limit. The line integrand \(1_C q\,\partial_s q\) is continuous across the chamber frontier in this exterior collar since \(q=0\) there. This also justifies a cut through a tangency. The trace \(f\) is continuous, piecewise Lipschitz and zero at the base endpoints.

The energy minimizer \(h\) with those traces solves Helmholtz on the rectangle. Separation in the sine basis gives the right side of (1). The energy difference is the shifted energy of \(z-h\in H^1_0(\mathcal R)\), hence at least \((\lambda_1(\mathcal R)-1)\|z-h\|_2^2\). Equality would force \(h=z\), zero on the open top strip above \(Q\). Unique continuation would make \(q\) zero throughout the chamber cap, and then in the connected true exterior. Its asymptotics at infinity exclude this for any nonzero real coefficient pair.

In particular, at \(t=3\) alone there are finitely many assignments to test on each axis. If every needed assignment fails (1) in some quadrature on every axis, the original full pattern has a singleton list. This line test can discard an assignment without tracing its proposed wall through the entire cap. A genuine bounded chamber in the observed cap automatically passes it.

## Why the chamber has to cross a reporting circle

The same chamber that reaches both opposite caps must enter the disk of radius \(2.30\). Remove the centered closed disk of that radius from \(Q\). The [perforated-polygon certificate](311-circle-cut.py) bounds the number of Dirichlet eigenvalues through one by two. It counts 7,904 cells at mesh \(1/9\), enclosing the polygon outward and rounding the removed disk inward. At radius \(2.38\) the same calculation uses 7,812 cells and again gives at most two. These calculations use the [cut-cell inequality](178-cut-cells.md) and extend an [earlier disk-removal argument](201-last-component.md) to the radius-2.367 polygon.

If \(C\) missed the open disk, its openness would put it entirely outside the closed disk. Its positive ground state and two independent real modes at one would give three modes through one in the perforated polygon, a contradiction. Connectedness and the cap beyond \(3.10\) now imply that \(C\) meets **every** centered circle of radius \(2.30\le r\le3.10\) in an open arc.

In particular, choose one circle with \(2.367<r\le3.10\). If the measured pressure is nonzero on the whole circle and there is one path from it to infinity in the observed nonzero exterior, the list is a singleton. Every point on that circle can escape along the circle and the path, whereas a rival would place an arc of it in a bounded chamber. The same conclusion holds if the circle has zeros and each intervening open interval has a nonzero path to infinity. This version uses only the topology of the measured field.

## A circle couples the two sides of an assignment

There is a further test on a circle of radius \(r\) with \(2.367<r<j_{0,1}\), for example \(r=2.38\). Here \(j_{0,1}\) is the first positive zero of \(J_0\). Write \(u=\Re U,\ v=\Im U\). The zeros of \(U\) on the circle are finite. If the analytic trace vanished identically, the zero extension of the true Dirichlet field in the disk would have zero boundary trace and shifted energy zero. The positive first Dirichlet gap forces the field to vanish there, contradicting exterior continuation.

Let \(I\) be the union of the open circular intervals belonging to \(C\), and \(I'\) the other intervals. The crossing just proved forces \(I\) to contain an open arc. It may cover the whole circle, including the case of a zero-free circle for which the complement assignment is empty. Form four real traces \(f_i=(1_Iu,1_Iv,1_{I'}u,1_{I'}v)_i\), and form \(p_i\) with the same indicators and the outward radial derivatives. Let \(\Lambda\) map a boundary trace to the outward derivative of its regular Helmholtz solution in the **empty disk**. On angular Fourier mode \(n\) it multiplies by \(J_{|n|}'(r)/J_{|n|}(r)\). Then
\[
    M_{ij}=\int_{\partial B_r} f_i p_j\,d\ell -
                    \langle f_i,\Lambda f_j\rangle
    \quad\text{is symmetric and positive semidefinite}.                 \tag{2}
\]
When both assignments have open intervals, \(M\) is positive definite for a nonempty true obstacle with interior. The off-diagonal block is the computable cross term \(-\langle f_i,\Lambda f_j\rangle\) between the assigned and remaining intervals. Thus testing two independent \(2\times2\) blocks misses a constraint on how the two traces can continue inside the same reporting circle.

Indeed, restrict the four real fields to \(C\) and its complement, respectively, extending by zero across the true material. Call the resulting functions in the disk \(y_i\), and the empty-disk lifts of the \(f_i\) by \(h_i\). All \(y_i\) are in \(H^1\) by the chamber zero extension and subtraction from the native fields. With \(a(z,w)=\int_{B_r}(\nabla z\cdot\nabla w-zw)\), the chamber equation gives \(a(y_i,y_j)=\int f_i p_j\). The same identity on the complement follows by subtraction from the native identity, since the two restrictions and their gradients have disjoint supports almost everywhere. The smoothed radial cutoff proof of the line identity applies here too. Orthogonality of each Helmholtz lift to zero-trace tests gives \(M_{ij}=a(y_i-h_i,y_j-h_j)\). The disk has first Dirichlet eigenvalue greater than one, so this is a Gram matrix in a positive inner product. If a combination has zero energy, its combined lift equals the combined restrictions. On the open true material the restrictions vanish, so the lift vanishes identically by continuation. Each nonempty assignment has an open native fluid patch just inside the circle. Vanishing there forces its two real coefficients to vanish by continuation and the traveling incident wave. This proves strictness when both assignments occur.

Intervals connected through the observed nonzero exterior must receive the same chamber assignment on all cuts. An interval connected to infinity is outside \(C\). Testing (1) and (2) with these constraints gives necessary conditions using the known exterior alone. The circle argument applies whenever the disk is subcritical, independently of the rear-rectangle calculation.

**Distance from uniqueness.** The new estimates test a proposed chamber with pressure and normal derivative from the same measurement. To raise the universal one-wave radius one would still need to rule out every consistent assignment for every attainable field at the larger radius. We have no such exclusion. The uniform singleton threshold remains \(2.3005\), and the list bound at \(2.367\) remains two. [Singleton certificate](304-native-radius.md)
