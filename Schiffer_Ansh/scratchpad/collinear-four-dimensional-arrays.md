# One prescribed plane wave identifies collinear mixed ball arrays in four dimensions

Let the true solid be an arbitrary finite array of pairwise positively separated closed four-dimensional balls, each independently sound-soft or sound-hard. If the centers are collinear, then **at every \(k>0\) and every incident direction \(d\), its full far-field column uniquely determines it among all finite four-dimensional ball arrays**. The competing centers need not be assumed collinear and the counts, centers, radii and labels are unknown.

The [center-hull theorem](hard-ball-arrays.md) gives the center hull and the radius and label at its vertices for any competing finite ball array. A singleton center hull is already complete. Otherwise the common hull is a nondegenerate segment, so every center of both arrays belongs to its line. Translate one point of this line to the origin and write \(X=(x,y)\), \(x\in\mathbb R\) along the axis, \(y\in\mathbb R^3\) transverse, \(d=(b,\mathbf h)\), \(h=|\mathbf h|\), \(\rho=|y|\). The incident wave gains only a common nonzero scalar through the translation.

## 1. Exact reduction to a planar mixed disk field

Average the physical total field over the rotations \(y\mapsto Qy\), \(Q\in SO(3)\), using normalized Haar measure. This is a deterministic angular projection of the *one* physical solution. Every ball and its label are preserved by the rotations, and a common exterior solution gives the same projection near infinity. For \(\rho>0\) the projected field \(u(x,\rho)\) obeys
\[
 u_{xx}+u_{\rho\rho}+2\rho^{-1}u_\rho+k^2u=0.
\]
Extend \(v(x,\rho)=\rho u(x,|\rho|)\) oddly to signed \(\rho\). The projected field is even and analytic in the transverse radius at every free axial point, so \(v\) solves the ordinary planar Helmholtz equation across the free axis too. On a disk wall of center \((c,0)\) and radius \(a\), with outward radial normal \(\nu\), one has \(\partial_\nu \rho=\rho/a\) for the signed planar coordinate. Thus a soft four-ball becomes a soft disk, and a hard four-ball becomes a Robin disk with
\[
                        \partial_\nu v-a^{-1}v=0 .
\]
The relation holds also at the two axial endpoints by smoothness. Real Robin coefficients have the usual exterior uniqueness. Only the existence of the constructed field is needed in the continuation below.

Put \(R=(x^2+\rho^2)^{1/2}\). The four-dimensional scattered solution and its spherical projection have the ordinary outgoing expansion \(e^{ikR}R^{-3/2}(f(\widehat X)+O(R^{-1}))\), with the radially differentiated version. Multiplication by \(\rho\) then gives an outgoing planar scattered field of size \(O(R^{-1/2})\); the Sommerfeld derivative has size \(O(R^{-3/2})\) uniformly on the signed circle, including its poles. The elementary spherical average of the incident plane wave in three transverse dimensions is \(\sin(kh\rho)/(kh\rho)\), with value one at zero. The resulting planar incident field is
\[
 v^i(x,\rho)=
 \begin{cases}
 e^{ik b x}\sin(kh\rho)/(kh),&h>0,\\
 \rho e^{ik b x},&h=0,\quad b=\pm1.
 \end{cases}
\]
It is nonzero and entire in both real spatial coordinates. Equal initial four-dimensional columns have therefore produced equal exterior germs of a genuine planar disk scattering problem with this specified incident field. There is no demand for measurements at additional incidences.

## 2. The disk characteristic proof for these incident fields

Use the [planar disk-array theorem via characteristic singularities](disk-arrays-from-singular-locations.md) for arbitrary componentwise Dirichlet and constant Robin disks, with the following change to its primary-center singularity step. The Goursat continuation of the scattered traces across any finite regular characteristic path, transfer of a nonremovable singularity between finite inverse marks, comparison of the closed marked sets, and reconstruction of disk radii from Möbius maps preserving the marked set use only an entire incident solution with bounded derivatives on compact sets. They apply verbatim to \(v^i\) above. The proof requires at each physical center a genuinely singular scattered characteristic branch; here are the needed incident bounds.

With \(z=x+i\rho,\ w=x-i\rho\), a circle of real center \(c\) has \(w=J(z)=c+a^2/(z-c)\). For soft walls let \(L_i=\partial_z+J'\partial_w\), the differentiated Dirichlet identity. For the hard-induced Robin walls take \(L_i=\partial_z-J'\partial_w-1/(z-c)\). The only inhomogeneity in the scattered Volterra trace equation is \(-L_i v^i(z,J(z))\), in addition to the opposite scattered trace and known integration terms. If the reflected trace were regular at \(z=c\), all these scattered terms along a physical exterior ray \(w=w_0+T e^{i\theta}\), \(T\to\infty\), would be bounded by a polynomial times \(e^{C\sqrt T}\). This is because the moving \(z\) and its path stay bounded with a regular terminal germ, while the exterior opposite trace is given by a compact Green layer at one fixed characteristic anchor. The fixed compact \(z\) history and length \(O(T)\) opposite history in the entire Goursat kernels have the same square-root exponential bound. Rational wall factors cost at most powers of \(T\). This is the central contradiction in the cited planar proof; no linear-exponential upper bound on arbitrary continued sheets is needed for the marked-*location* version.

For \(h>0\), \(v^i\) is a nontrivial constant-weight difference of the two planar travelling waves of directions \(e_\pm=(b,\pm h)\). Along the circle the \(w\)-exponents are \(\alpha_\pm=ik(b\pm ih)/2\); their complex numbers are distinct, of identical modulus \(k/2\). Take the ray angle so that \(\Re(\alpha_+ e^{i\theta})=k/2\). Then the other rate is strictly smaller, including the case of two opposite directions. The bounded \(z\)-piece of the winning exponential is nonzero and bounded away from zero. Its \(L_i\)-multiplier is
\[
 ik\,\overline{e_+}/2+\sigma J'(z)\alpha_++\beta(z),
\]
where \(e_+\) is identified with its unit complex coordinate, \(\sigma=1,-1\) and \(\beta=0,-1/(z-c)\) respectively. Since \(J'\) has size comparable to \(T^2\) and \(\alpha_+\ne0\), the multiplier has size comparable to \(T^2\). The losing exponential has only polynomial coefficients. The total incident forcing therefore grows as a positive linear exponential in \(T\).

For \(h=0\), the plane exponential is \(E=\exp(ikb(z+w)/2)\), and the prefactor is \(P=(z-w)/(2i)\). Choose \(\Re(ikb e^{i\theta}/2)=k/2\). In \(L_i(PE)/E\) the term \(\sigma J' (ikb/2)P\) has order \(T^3\) and nonzero leading coefficient; the terms involving \(P_w\) or \(\beta P\) have order at most \(T^2\). This gives the same contradiction. Interchanging \(z,w\) gives the other characteristic trace's genuine primary singularity by exactly the same choice applied to the corresponding other exponent. Both whole complexified fields satisfy the free planar Helmholtz equation.

The finite-word transfer and geometric disk recovery now identify all disks when there are at least two. If the four-dimensional hull was a singleton its radius was already fixed by the hull theorem. On any recovered disk the soft condition and the induced Robin condition cannot both hold: their common trace would force zero Cauchy data on a wall arc; continuation would give zero total field, at odds with a nondecaying incident value along suitable real rays or lines and an outgoing scattered field there. The original labels follow as well.

**What worked.** Three transverse dimensions turn the averaged spherical Helmholtz equation into the ordinary planar equation after multiplication by one transverse radius. The plane-wave difference and the axial polynomial-times-plane wave retain a dominant exponential at the reflected center, which is the physical information required to recover arbitrarily many disks. **Limit.** For three-dimensional collinear spheres the same multiplication leaves a nonzero inverse-square potential in the meridian equation, so the ordinary planar disk proof does not transfer directly. The comparison class in the stated result is finite ball arrays.
