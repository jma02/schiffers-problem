# A single traveling wave allows only finitely many placements of a prescribed algebraic rival arc

Let the true planar sound-soft obstacle have a finite exterior conformal map
\[
         F(\zeta)=a\zeta+a_0+\sum_{j=1}^p b_j\zeta^{-j},
           \qquad ab_p\ne0,\quad p\ge1,
\]
univalent and regular on and outside the unit circle. Denote by \(P\subset\mathbb C\) its set of finite critical values, as a rational map on the sphere. Let \(X\) be the smooth compact normalization of any irreducible complex plane algebraic curve containing a regular real wall arc. Its characteristic coordinates \(z=x_1+ix_2,\ w=x_1-ix_2\) are nonconstant meromorphic functions on \(X\).

- If a rival with that arc shares the full far field at **one prescribed real incidence and frequency**, every \(b\in P\) must be a branch value of \(z:X\to\mathbb P^1\) or belong to \(z(w^{-1}(\bar P\cup\{\infty\}))\). The conjugate condition also holds.
- For a fixed **nonlinear** algebraic arc template there are **only finitely many translations** at which any rival can contain a translated open subarc and agree with the true obstacle. The same finite computable set works for **all positive frequencies, every incident direction, and arbitrary admissible choices of the rest of the rival**. An open subarc suffices even when hidden from the common exterior by other pieces of the walls.
- Any **straight** wall patch of such a rival must lie on a reflection axis of the finite point set \(P\). In particular, a true template whose critical values have no reflection symmetry excludes all rivals having even one straight wall patch, regardless of position and orientation.

Bars on finite sets denote complex conjugation. Both the input and output are full complex fields, with sound-soft boundary conditions throughout.

## Continuing the actual incident plus scattered wave on a lifted algebraic arc

Write \(F^\#(\eta)=\overline{F(\bar\eta)}\). In the characteristic coordinates of the true obstacle, lift \(z=F(e^A), w=F^\#(e^B)\). The outgoing total field and the incoming conjugate lift to holomorphic functions of the two independent complex log variables \(A,B\). On the native exterior germs the scattered parts are given by the physical layers. The Dirichlet boundary value and finite Fourier bandwidth of the pulled-back equation give this joint continuation even on the other sheets. Starting on the native exterior and following the rival's connected physical exterior to its arc, avoid the finitely many critical values of the true map. Equal columns give equality by Rellich and continuation along this path. Thus both lifted total fields vanish on an initial complex germ of the rival arc, and their two identities persist along the selected component of the algebraic cover defined by \(F(\zeta)=z,\ F^\#(\eta)=w\), with logs continued along paths missing zeros and poles. [Joint continuation, access to a buried arc, and Goursat estimates](laurent-exterior-against-quadrature-patches.md)

Two types of ends are incompatible with these zero identities.

1. If \(\eta\to\infty\), hence \(w\to\infty\) natively, and \(z\) stays finite, then \(\zeta\) has a finite nonzero limit since \(F\) has poles at both zero and infinity. On such a ray the two scattered fields are \(O(\exp(C\sqrt{|w|}))\) on every bounded lift of \(\log\zeta\), by the characteristic Goursat argument with \(z,w\) exchanged. One incident factor grows like \(\exp(c k|w|)\) on a suitable ray, a contradiction.
2. If \(\eta,\zeta\to\infty\) together, both \(z,w\) are on native inverse sheets at infinity. All log determinations reached at a fixed point of a far sector can be realized by independent paths in these two exterior annuli from a distant physical real germ. Along these paths both characteristic coordinates stay outside a disk containing the true wall, so the actual layers continue without hitting a source characteristic. The windings are uniformly bounded over the compact source wall. For a source point \(\xi\), the squared distance is \(R_\xi^2=(z-\xi)(w-\bar\xi)\). On the remaining Puiseux ray its phase has bounded variation near its limiting direction, so each continued kernel is a uniformly bounded linear combination of Hankel branches on a fixed sector. If the pole orders differ, choose a ray of the faster coordinate on which one incident factor grows as \(\exp(ck\max(|z|,|w|))\). Both layers grow at most as a polynomial times \(\exp(Ck\sqrt{|zw|})\), which is too slow. If the orders agree, take a ray where \(r=\sqrt{zw}\) is large real positive (local inverse Puiseux parametrization). Then \(|z|,|w|\asymp r\) and \(R_\xi=\pm(r+O(1))\) uniformly in \(\xi\). The outgoing and incoming kernels on every fixed continued sheet both decay as \(O(r^{-1/2})\). Use the physical zero-extended single-layer representation, or the corresponding source derivatives, whose distance-gradient factors are bounded here. The two incident exponentials have product one and so cannot both decay. [Complex layer estimates](algebraic-wall-content.md) · [Hankel continuation](https://dlmf.nist.gov/10.11) · [Hankel asymptotics](https://dlmf.nist.gov/10.17)

## What the two excluded ends require of the algebraic covers

Use \(\mathbb C(z)\) as the base field, with \(z\) the first characteristic coordinate on the placed arc. Let \(L\) be the normal closure of the inverse-sheet function field \(F(\zeta)=z\). Its Galois group acts faithfully and primitively on the \(p+1\) sheets. Indeed connectedness gives transitivity, and monodromy about infinity fixes the native sheet and permutes the other \(p\) sheets in a single cycle, by the local degrees at the two poles. The point stabilizer thus acts transitively on the remaining points. A nontrivial normal subgroup of a faithful primitive permutation group is transitive because its orbits form an invariant partition, and singleton orbits would make it trivial. [Finite Laurent monodromy proof](../Schiffer_Ansh/scratchpad/finite-laurent-monodromy-audit.md)

First lift \(X\) only by the relation \(F^\#(\eta)=w\). Select the irreducible component through the physical germ and use its compact normalization \(Y\). Let \(M\) be the normal closure of its function field over \(\mathbb C(z)\), taking all fields in one algebraic closure. If \(L\not\subset M\), the subgroup \(\operatorname{Gal}(L/(L\cap M))\) is nontrivial and normal, hence transitive on the \(F\)-sheets. This subgroup is the restriction of \(\operatorname{Gal}(LM/M)\), since both extensions are Galois. Therefore \(F(\zeta)=z\) is irreducible even over \(M\), hence over \(\mathbb C(Y)\). All choices of \(\zeta\) over \(Y\) are then on the component carrying the two wave identities.

The nonconstant meromorphic function \(\eta\) on \(Y\) takes the value infinity somewhere. At this end \(w\) has a pole on its native sheet. If \(z\) stays finite, the first exclusion applies. If \(z\) has a pole, the native inverse of \(F\) near infinity gives a local lift with \(\zeta\to\infty\) on the same component by irreducibility. The second exclusion applies. Paths to these germs exist on the connected normalization after removal of finitely many singular, zero, and pole points from the transition path. We conclude
\[
                                  L\ \subset\ M .
\]
Every finite \(b\in P\) ramifies in \(L\), hence in \(M\). The normal closure of a finite cover preserves the branch values because an ordinary base disk splits into disjoint disks on the original cover and every conjugate, hence also on their compositum. The map \(Y\to X\) is unbranched wherever \(F^\#\) has regular values at \(w\), by local inverse branches. The tower \(Y\to X\to\mathbb P^1_z\) consequently gives the necessary branch-value condition stated in the theorem.

## Finite placements and reflection axes

Let \(z_0,w_0\) be the functions on the unshifted arc, and \(H(z_0,w_0)=0\) its irreducible affine equation of total degree \(N\). Translation by \(\tau\in\mathbb C\) adds \(\tau,\bar\tau\) to the two coordinates. Define the finite set \(E\) to consist of the finite critical values of \(z_0\) and the finite values \(z_0(x)\) at poles of \(w_0\). There are at least two distinct values \(b_1,b_2\in P\). Indeed the degree \(p+1\) rational map has total ramification \(2p\) by Riemann–Hurwitz. Its poles account for \(p-1\), leaving \(p+1\) over finite values, whereas one fiber can account for at most \(p\).

For each \(i\), either \(\tau\in b_i-E\) or some \(c_i\in P\) satisfies
\[
                        H(b_i-\tau,\bar c_i-\bar\tau)=0 .
\]
For each ordered choice of \(c_1,c_2\) these are two algebraic equations in independent complex variables \((\tau,\sigma)\) before setting \(\sigma=\bar\tau\). Their zero curves are irreducible translates of the same curve. If they coincided, the original affine curve would be invariant under a nonzero translation, since \(b_1\ne b_2\). Every point and all its integer translates would then lie on the curve. Restricting its polynomial to that affine line yields infinitely many roots, so the entire line belongs to the irreducible curve, making the curve linear. For a nonlinear arc the two curves therefore share no component. Bézout gives at most \(N^2\) intersections per choice of \(c_1,c_2\). Thus \(2|E|+N^2|P|^2\) is an explicit upper bound on the number of candidate translations. Only the solutions satisfying the real condition on \(\sigma\) need be retained.

For a real straight line its complex relation is \(w=\alpha z+\beta\), where \(z\mapsto\overline{\alpha z+\beta}\) is precisely reflection in the physical line. The \(z\)-map has degree one, and the only pole of \(w\) is at \(z=\infty\). The branch-value condition says that this reflection carries \(P\) into itself, hence onto itself. A finite set containing two distinct points has only finitely many such axes.

For an explicit example set \(h=1/10\) and take
\[
       F(\zeta)=\zeta+\frac{(-3+2i)h^2}{\zeta}
                       +\frac{(2-i)h^3}{\zeta^2}.
\]
The perturbation has Lipschitz constant at most \(\sqrt{13}\,h^2+2\sqrt5\,h^3<1\) on the closed exterior disk, using differences of reciprocal powers. Thus the map is injective and regular there. The finite critical points are \(h,2ih,(-1-2i)h\), by factoring the numerator of \(F'\). The three corresponding values, divided by \(h\), are \(i,\ (2+15i)/4,\ (-8-19i)/5\). They are noncollinear and their squared side lengths are \(125/16,128/5,4913/80\). Hence \(P\) is a scalene triangle with no reflection axis. At **every** frequency and **every** prescribed incidence, this obstacle is distinguished from any admissible rival containing an arbitrarily short open straight wall segment. Other rival components and the orientation and location of the segment are unrestricted.

The test excludes individual proposed placements using exactly the specified single illumination. A placement that passes it still has to support the physical zero-wall identities. An unrestricted smooth rival need not supply an algebraic wall arc.
