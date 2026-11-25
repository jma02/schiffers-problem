# A frequency-independent lower bound on the size of a planar rival

Let \(D\) be an admissible planar sound-soft obstacle. Suppose an open regular arc of its wall belongs to an irreducible real algebraic curve (irreducible after complexification). Use characteristic coordinates \(z=x_1+i x_2,\ w=x_1-i x_2\) on its complexification. Assume the curve has a branch at infinity on which both \(z,w\) have poles of the same order. Equivalently that branch approaches a projective direction \(v\) with \(v_1^2+v_2^2\ne0\). For example the oval \(x_1^4+x_2^4=1\) satisfies the hypothesis. Its projective closure is smooth and irreducible, and none of its four directions at infinity is isotropic.

There is a number \(\delta_D>0\) such that **at every positive frequency and for every individual traveling incident plane wave**, any admissible sound-soft \(K\) with the same far field satisfies
\[
                  \mathcal H^1_\infty(\overline K)\ \ge\ \delta_D .
\]
Here \(\mathcal H^1_\infty\) is the infimum of the sums of diameters of countable covers. In particular the sum of the diameters of the connected material components must be at least \(\delta_D\). The location, number, separation, regularity constants and overall enclosing radius of the components are unrestricted. The constant is geometric. Under a dilation of the entire reference geometry it scales as a length. This extends the [complex branch obstruction for thin carriers](../Schiffer_Ansh/scratchpad/algebraic-wall-point-carrier.md) to a uniform quantitative obstruction for positive-size solid rivals. It uses the original one-wave column.

## A family of continuation paths depending only on the wall

Take the connected compact normalization \(X\) of the projective curve. The two coordinate functions on \(X\) are nonconstant meromorphic functions. Work from a short subarc of the physical arc away from the finitely many critical points of both coordinates and singular points of the affine model. Near the chosen end use \(r=(zw)^{1/2}\), choosing a branch locally on a sector. If the common pole order is \(p\), then on a sufficiently far right half-strip of the \(r\)-plane one inverse sheet gives
\[
 z(r)=c r+O(r^{1-1/p}),\qquad
 w(r)=c^{-1} r+O(r^{1-1/p}),\qquad c\ne0 .
\]
The differentiated remainders are \(O(r^{-1/p})\) by the convergent Puiseux expansions. Thus \(z,w\), individually, are bi-Lipschitz on this strip. For example integrate \(z'(r)-c\) along a straight segment and choose the strip sufficiently far right.

Connect one point on the wall subarc to the entrance of the strip by a smooth embedded arc on \(X\) avoiding the poles and critical points of both coordinates. Removing finitely many points from a connected Riemann surface leaves it path connected. Choose the initial tangent transverse to the real wall subarc and the terminal part following an outgoing horizontal ray. Thicken this path to a narrow ribbon. Its paths are labelled by a transverse interval \(I\) of positive length. They start at distinct physical wall points and finish along the parallel rays \(r=s+i\tau\), \(s\to+\infty\), with \(\tau\in I\) after a smooth relabelling. On the compact part one can construct the ribbon by flowing a smooth transverse vector field, matching small product charts at the two ends. Positive width suffices.

At each initial wall point attach a second path to real infinity through the physical exterior of \(D\). These paths can also be chosen to form a ribbon. Start on the exterior side of the wall, follow a simple exterior path to beyond a ball containing \(D\), and use parallel straight rays on the tail. Tubular coordinates on the compact arc and a sufficiently short initial wall subarc give the required family. Use the same labels as for the complex paths. The real access paths allow a comparison with a rival on either side of the original obstacle.

On the compact complex ribbon use finitely many small coordinate charts on which \(z\) is injective and the label as a function of \(z\) is Lipschitz. Such charts exist since \(dz\ne0\) there and the ribbon coordinates are smooth. More explicitly take slightly smaller charts in coordinate disks on which the derivative of the label is bounded. Use a second finite cover for \(\bar w\). On the noncompact half-strip the label is \(\Im r\), a Lipschitz function of either \(z\) or \(\bar w\) by the preceding uniform inverse estimates. The compact real ribbon and its straight tail have the same Lipschitz label property in physical coordinates. Let \(M<\infty\) be the sum of all these positive Lipschitz bounds, counting both maps on the complex ribbon.

For a compact material set \(S\) the labels whose real path hits \(S\), or whose complex path hits \(z^{-1}(S)\cup w^{-1}(\bar S)\), have total outer length at most \(M\mathcal H^1_\infty(S)\). Indeed, in each chart intersect an arbitrary cover of \(S\) with the image of the chart and project back to the real label interval. The diameter of each set of labels is at most that chart's Lipschitz constant times the diameter of the original covering set. Sum over all the charts and take the infimum. This estimate applies to paths of infinite length and to solids with arbitrarily many small components.

## The wave on an unobstructed path

Take \(S=\overline K\). If \(\mathcal H^1_\infty(S)<|I|/M\), one label avoids \(S\) throughout the above tests. At its real starting point the far-field equality gives the physical total field of \(K\) on the exterior side of the wall of \(D\), by Rellich and continuation along the real access path. All sufficiently near points on the wall arc are free of \(K\) and are approached from that same exterior. Hence both the total field of \(K\) and its complex conjugate vanish on an open real wall arc. They vanish as holomorphic germs on the complex curve.

For real sources \(y\in\partial K\), written \(\xi=y_1+i y_2\), the squared source distance is
\[
                         R_y^2=(z-\xi)(w-\bar\xi).
\]
Use the outgoing single-layer representation of the zero-extended physical field minus its incident wave, with its actual complex conormal density on \(\partial K\). The conjugate uses the incoming kernel and conjugate density. Both kernels continue along the chosen path since \(R_y^2\ne0\) for every source. On each compact path segment there is positive separation from zero uniformly in \(y\), so differentiation and continuation commute with the wall integral. No global single-valuedness of the kernel off the physical sheet is required.

On the far ray, for this fixed bounded \(K\),
\[
       R_y^2/r^2=1+O_K(1/s),\qquad r=s+i\tau .
\]
Thus each continued kernel is evaluated on a sheet of \(R_y=\pm(r+O_K(1))\). The logarithmic winding numbers are bounded uniformly over the compact real source wall. To see this, lift the logarithm from its physical value along the compact access and transition path by integrating \(dR_y^2/R_y^2\). On the remaining tail \(R_y^2/r^2\) stays in a fixed disk about one, so this tail adds no divergent winding. After continuation, the order-zero incoming or outgoing Hankel function is a fixed finite linear combination of the ordinary two Hankel functions at \(k(r+O_K(1))\), with bounded coefficients across sources. The argument there has large positive real part and bounded imaginary part. Both kernels are consequently \(O_{K,k}(s^{-1/2})\), hence so are both layer integrals. [Hankel continuation](https://dlmf.nist.gov/10.11) and [large-argument asymptotics](https://dlmf.nist.gov/10.17)

Writing \(d_c=d_1+i d_2\), the two incident factors on that same path are
\[
 \exp\!\big(ik(\bar d_c z+d_c w)/2\big),\qquad
 \exp\!\big(-ik(\bar d_c z+d_c w)/2\big).
\]
Their product is one. The two zero-wall identities would make each \(O_{K,k}(s^{-1/2})\), a contradiction. This proves the stated bound with \(\delta_D=|I|/M\). Neither the size of either layer density nor the constant in the Hankel asymptotic needs to be uniform in frequency or obstacle.

## Ends with unequal pole orders in a bounded search region

Now restrict rivals to a fixed compact search region in the real plane. If an end has \(z,w\) both tending to infinity, but with unequal pole orders, the same lower bound on content holds with a constant also depending on the search region. For an end with one pole and the other coordinate tending to a finite value \(b\), the conclusion holds for rivals staying a specified positive distance from the corresponding real point (\(\bar b\) for the \(w\) coordinate, \(b\) for \(z\)). Thus a rival of sufficiently small content inside the search region must meet a specified neighborhood of each such mark.

To verify this, suppose the larger pole belongs to \(z\), and use \(z\) itself as the parameter on a local inverse sector. There \(w=O(|z|^\alpha)\) with \(0\le\alpha<1\). If \(w\) has a pole, it tends uniformly to infinity on each closed narrow inverse sector; if it is finite, use the imposed separation from its limit. On two sectors near the positive real and positive imaginary \(z\)-axes construct narrow parallel outgoing rays and compact ribbon connections as above, avoiding the finitely many critical points. The real and complex ribbons may be chosen separately for the two sectors. Beyond a fixed distance both tails automatically avoid all permitted sources, by boundedness of the search region and the stipulated gap at any finite end. Only the compact portions enter the Lipschitz label count. For every real unit \(d\) one of these two sectors, along its central direction or a parallel ray, has \(|\Im(\bar d_c z+d_c w)|\ge c|z|\) eventually, since one of the real and imaginary components of \(d_c\) has magnitude at least \(1/\sqrt2\).

On that ray each source distance has magnitude at most \(C|z|^{(1+\alpha)/2}\) and is bounded away from zero for large \(|z|\). The sheet index stays bounded: the leading Puiseux powers for \(z-\xi\) and any diverging \(w-\bar\xi\) have fixed limiting arguments, and for finite \(w\) the limiting factor \(b-\bar\xi\) stays separated from zero. The two Hankel layers grow at most polynomially times \(\exp(C_{K,k}|z|^{(1+\alpha)/2})\), by the same continuation formulas. One of the two incident exponentials grows at least \(\exp(c'k|z|)\). This contradicts the propagated identity. Interchanging \(z,w\) treats the remaining case. Taking the smaller of the two ribbon bounds gives the stated direction-independent constant.

These obstructions allow a rival whose projected material intersects every path in the family. They give pairwise separation at a prescribed single wave without establishing uniqueness for all rivals.
