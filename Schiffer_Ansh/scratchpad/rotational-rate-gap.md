# Critical angular decay and algebraic-wall obstructions for one sound-soft column

Work in three dimensions, about a trial affine axis transverse to the incident direction. Use the centered spherical harmonic coefficients \(f_{lm}\), the cylindrical radius \(\rho\), the complex azimuth \(w=e^{i\phi}\), and \(b=(w+w^{-1})/2\) as in [the rotation continuation audit](rotating-wall-continuation-audit.md). The incident transverse component has magnitude \(h>0\), with anchor \(b_0=1/h\). Actual generating objects have connected exterior and bounded one-sided \(C^2\) sound-soft walls. All statements use one prescribed traveling wave at one fixed positive frequency.

## Experiment 1. The critical exponent forces its own finite-type bound

**Theorem.** The following are equivalent for a nonempty physical generator.

1. It is rotationally invariant about the trial line.
2. For some finite \(C\), \(|f_{lm}|\le C^{l+1}/(l!\,|m|!)\) for every \(l,m\).
3. For **every** \(0<\delta<1\) there is a possibly different finite \(C_\delta\) such that
   \[
                      |f_{lm}|\le C_\delta^{l+1}/(l!(|m|!)^\delta)
                      \qquad(l\ge0,\ |m|\le l).
   \]

Consequently any one physical column passing the last test has a unique admissible soft generator. In particular losses such as \(\exp(|m|\sqrt{\log(|m|+2)})\) multiplying test 2 do not expand the physical class.

Only \(3\Rightarrow1\) needs proof. Fix first a single \(\delta>0\), take the radius threshold large relative to \(C_\delta/k\), and seed the far annulus by the normalized outgoing spherical Hankel recurrence. The proof of [the mixed coefficient criterion, §4](rotating-wall-continuation-audit.md) gives angular coefficients bounded by \(C^{|m|+1}/(|m|!)^\delta\) there, so the order in \(|w|+|w|^{-1}\) is \(1/\delta\). On a bounded open base patch this gives an entire \(z=\phi\) with \(\log^+|U|\le C\exp(|\operatorname{Im}z|/\delta)\). The same two-step transport first extends \(z\) and periodicity, and then transports a positive factorial power for both signs of the Fourier coefficients along the putative rival path. The resulting normalized outgoing and incoming two-sheet products are holomorphic in the path parameter and entire of some uniformly bounded finite order in \(b\) on a thin compact path tube.

The crucial improvement is that the far tube may be taken to contain a **whole punctured disk** of parameters \(\tau=e^{-\ell}\), rather than only a logarithmic strip. Parametrize \(y=P(\tau)\), \(\rho=Q(\tau)/\tau\) with \(P,Q\) real polynomials, \(Q(0)>0\), and join to the compact rival path as in the earlier path construction. The complex spherical radius
\[
 r=\rho\sqrt{1+(y\cdot y)/\rho^2}=\rho+O(1/\rho)
\]
is single-valued with this normalization everywhere in the far punctured disk. In dimension three \(r e^{-ikr}h_l^{(1)}(kr)\) is a polynomial in \(1/r\) times a constant. The recurrence estimates of the earlier audit therefore hold on the full complex \(|r|\ge R_\delta\), without any cut or angular restriction. The single-valued incoming formula uses \(h_l^{(2)}\). Multiplication by \(\exp(\pm ik(r-\rho))\) remains uniformly bounded and tends to one. The meridian direction is bounded with \((y+\rho e_1)/r\to e_1\) uniformly there, so the angular harmonic estimates are unchanged. The finite complex path tube and the punctured disk define a common open base. They may be joined through a thin overlap by the same angular identity theorem. Use the globally defined analytic common zero set there, so individual root permutations around \(\tau=0\) do not lead to a choice of angular sheets or component branches.

Fix an irreducible nonconstant-base component \(Z\) supplied by a transverse wall graph. Write \(B=1+|b-b_0|\). On the full far disk the normalized scattered waves on either angular sheet, for each \(\varepsilon>0\), obey \(C_\varepsilon|\rho|^{-1}\exp(C_\varepsilon B^{1+\varepsilon})\) after taking \(\delta=1/(1+\varepsilon)\). The radius may increase with \(1/\varepsilon\), which is harmless below. Both incident phases coincide between sheets. Every common product zero thus satisfies
\[
 kh|\operatorname{Im}[\rho(b-b_0)]|
                \le C_\varepsilon B^{1+\varepsilon}-\log|\rho|.
\]
In particular \(|b-b_0|\ge1\) for all sufficiently large \(|\rho|\), even by taking just one fixed \(\varepsilon\). At \(b_0\) the two outgoing factors tend to one. Jensen for their entire product gives the fiber count
\[
 n_Z(T,\tau)\le C_\varepsilon\bigl[|\rho|(1+T)+(1+T)^{1+\varepsilon}\bigr]
             \qquad(T\ge1).
\]

Take any sufficiently large even integer \(q\), exceeding the compact path angular order and \(3\). The inverse moment \(T_q=\sum_{Z_\tau}[\rho(b-b_0)]^{-q}\) is holomorphic on the far punctured disk by the normalized-divisor trace argument; on the finite path use the unscaled moment away from the discrete anchor-zero set. Multiplicities are positive intersection multiplicities. Dyadic summation with \(\varepsilon=1/2\) and the preceding lower root bound gives \(|T_q|\le C|\rho|^{1-q}\), so \(T_q\) extends holomorphically by zero at \(\tau=0\). [Holomorphic inverse moments](sphere-complex-trace.md)

Given any \(M\ge1\), now take \(\varepsilon=1/(2M)\). The roots of \(|b-b_0|\le|\rho|^M\) have
\[
 \frac{|\operatorname{Im}[\rho(b-b_0)]|}{|\rho(b-b_0)|}
                            \le C_M|\rho|^{-1/2}.
\]
For this fixed even \(q\) their summands have positive real part when \(|\rho|\) is large enough. The remaining absolute tail is bounded by
\[
 E_M\le C_{M,q}|\rho|^{-q}
       \left(|\rho|^{1+M(1-q)}+|\rho|^{M(1+\varepsilon-q)}\right).
\]
This follows by integrating the Jensen count on the dyadic annuli past \(|\rho|^M\). On the circle \(|\tau|=s\), \(|\rho|\asymp1/s\), and hence \(\operatorname{Re}T_q\ge-C_{M,q}s^{q-1+M(q-1)}\) all around the circle. The mean of \(\operatorname{Re}T_q\) is zero, since \(T_q(0)=0\). Its circle \(L^1\)-mean is consequently bounded by twice this lower-error magnitude. For \(j\ge1\) the \(j\)-th Taylor coefficient of \(T_q\) is \(2s^{-j}\) times the \(j\)-th Fourier coefficient of its real part. Taking \(M\) arbitrarily large and then \(s\to0\) annihilates each Taylor coefficient. Therefore \(T_q\equiv0\).

This holds for every sufficiently large even \(q\). Continue the unscaled traces through the connected base after deleting the discrete anchor-zero set. On each fiber their vanishing implies that the meromorphic generating function of even inverse powers has no poles; each present value \((b-b_0)^2\) would instead give a pole with noncanceling equal residues up to their common complex factor. Thus \(Z\) has no such fibers, contradicting its nonconstant projection. There is no transverse wall point; rotational invariance and the usual many-rotated-incidences uniqueness follow. The physical symmetry estimate proves \(1\Rightarrow2\), and \(2\Rightarrow3\) follows directly.

**What worked.** In three dimensions both normalized radiation signs extend around radial infinity. The mean-value identity on full radial circles turns a lower bound with an arbitrarily high power error into an identically vanishing analytic moment. **Where it stops.** At one fixed \(\delta<1\), the useful root cutoff exponent \(M\) is bounded. Circle means alone then yield only finite vanishing orders, insufficient for the above general implication.

## Experiment 2. A fixed fractional exponent and an algebraic wall

Suppose \(\delta>0\) is fixed and the generator passes test 3 with this exponent. Consider an azimuth-transverse wall patch contained in the zero set of a nonzero real Cartesian polynomial \(P_0(y,x_1,x_2)\) of total degree \(D\). An arbitrary wall may have other patches without any algebraic description. Then \(0<\delta<1\) must obey
\[
                               D\ \ge\ (1+\delta)/(1-\delta).
\]
In particular an actual entirely algebraic wall of degree at most \(D\) satisfying \(\delta>(D-1)/(D+1)\) has the proposed axis. Rival identification still requires a hypothesis on a rival or the stronger critical certificate of Experiment 1 to conclude that an unrelated arbitrary rival has the same axis.

To sharpen the far bound, the exact degree-\(l\) inverse-radius outgoing polynomial has coefficient of \(t^j\) of absolute size \((l+j)!/(2^j j!(l-j)!)\) up to fixed wave-number powers. It is bounded by \(C^{l+1}l^j\) for \(0\le j\le l\). Thus the polynomial as a whole is at most \(C^{l+1}(1+l!(C/|r|)^l)\), using \(l^l\le e^l l!\) and absorbing constants. On the bounded complex meridian and its two azimuth sheets the harmonic costs \(B_0^{l+1}|w|^{m}\) in absolute value with the appropriate sign in the real exponent \(\log|w|\). Sum over \(l\ge |m|\) first. The term without \(l!\) costs \(C^{|m|+1}/|m|!\), while the term with \(l!\) costs \((C/|\rho|)^{|m|}\) for \(|\rho|\) sufficiently large, with an overall fixed constant. Together with the input azimuth factorial, the normalized scattered bound becomes
\[
 |\rho|^{-1}\exp\!\left(C\{1+B^{1/(1+\delta)}
                                       +(B/|\rho|)^{1/\delta}\}\right)
\]
up to a constant, on both sheets and for both radiation signs. For roots with \(B\lesssim |\rho|^D\), this gives \(|\operatorname{Im}[\rho(b-b_0)]|/|\rho(b-b_0)|\to0\) uniformly if \(D<(1+\delta)/(1-\delta)\); a fixed bounded \(B\) cannot be a common zero at far infinity by the two signs and the factor \(|\rho|^{-1}\).

To impose the polynomial wall information, multiply \(P_0\) at the two azimuth sheets to descend it to a polynomial in \(b\), with holomorphic base coefficients on the path. Choose a path with generic limiting \(y=P(0)\), which is possible by choosing the appended far path at such an axial height; the polynomial approximation preserves the open condition. Write the original polynomial as \(\sum_{i,j}c_{ij}(y)(x_1+ix_2)^i(x_1-ix_2)^j\). At large \(\rho\), its lift is \(\sum_{i,j} c_{ij}(y)\rho^{i+j}w^{i-j}\). Choose the limiting height so that every nonzero \(c_{ij}\) stays away from zero. For any fixed \(m=i-j\), the exponents \(i+j\) of terms in that Laurent coefficient are mutually distinct. The highest present one controls its size, uniformly comparable to a nonnegative power of \(|\rho|\) bounded by \(D\). Cauchy's polynomial root bound, for both \(w\) and \(1/w\), therefore gives \(B\lesssim |\rho|^D\) for every root. The symmetric product in \(b\) is nonzero as a polynomial at all sufficiently large \(\rho\).

On the graph interval the two physical zero products and the polynomial vanish together. Their common zero set in complex dimension two has a nonvertical analytic curve; take one such irreducible component. Every point of that component satisfies the polynomial relation and hence its far roots have the uniform power bound. The preceding estimate puts **all** those far roots in the shrinking positive cone. To see directly that its scaled even inverse moment must vanish, use the full punctured parameter disk of Experiment 1: the moment extends by zero at its center, by the finite-order Jensen estimate for this fixed \(\delta\) and large \(q\). Its real part is nonnegative everywhere on each sufficiently small circle. The mean-value identity implies it vanishes identically there. All far fibers of this component are empty, and analytic continuation of all sufficiently large even traces then contradicts nonverticality as in Experiment 1. Polynomial degeneracies at isolated intermediate base points do not affect this argument.

There is a stronger special case when the top transverse homogeneous degree \(D_\perp=\max\{i+j:c_{ij}\not\equiv0\}\) has both pure terms \(c_{D_\perp,0}\not\equiv0\) and \(c_{0,D_\perp}\not\equiv0\). Here all nonzero polynomial roots \(w\) and their inverses stay bounded, since the extreme angular coefficients carry the highest radial degree. No positive factorial power is required in this case: it suffices that for one finite \(C\), \(|f_{lm}|\le C^{l+1}e_{|m|}/l!\), where \(e_m\ge0\) and \(e_m^{1/m}\to0\). At a fixed sufficiently large physical seed and on its full far disk, the angular Fourier series then converges normally for all \(w\ne0\), uniformly for bounded \(w,w^{-1}\). The entire periodic angle can still be transported across a finite path: at each local coefficient interpolation make its geometric decay on the seed arbitrarily strong by Cauchy's bound at arbitrarily large angular radius, and the positive harmonic measure transfers arbitrarily strong geometric decay to the next chart. This needs no order estimate. The wall polynomial makes the common curve proper over the base after deleting discrete zeros of the leading coefficient of the polynomial in \(b\). Indeed all polynomial roots are then uniformly bounded on compact base subsets, so the closed curve projects properly there. Its nonconstant projection is open, as well as relatively closed by properness, and the base minus a discrete set is connected. It must meet all far fibers. At bounded \(b\) the two scattered signs are uniformly \(O(|\rho|^{-1})\), so no common far product zero exists. This contradiction excludes the algebraic patch in question.

**What worked.** The wall's algebraic equation bounds the entire continuation of the component in azimuth. The exact radial Hankel coefficients distinguish the two angular growth scales. **Where it stops.** Degree alone does not prevent fast-growing azimuth branches when the fixed exponent lies below the given threshold. These are obstructions on measured columns of algebraic generators, not a uniqueness theorem for every algebraic true obstacle against every smooth rival.

## Experiment 3. Odd dimensions and a centered-ball rate gap

Experiment 1 extends to every odd \(N\ge3\). Replace the trial line by a codimension-two affine fixed space \(A\) and its rotating orthogonal two-plane. The orthogonal projections onto round spherical degree \(l\) and circle frequency \(m\) commute. Replace \(|f_{lm}|\) by the \(L^2\) norm of their joint projection of the recentered column. The same three tests are equivalent if the circle moves the incident wave. Indeed for odd \(N\) the normalized outgoing radial factor is a constant phase times a reverse Bessel polynomial of degree \(l+(N-3)/2\), multiplied by \(e^{ikr}r^{-(N-1)/2}\); the incoming sign uses its conjugate coefficients. This follows by applying the order recurrence finitely many times to the spherical Hankel formulas. The fixed degree shift contributes at most a fixed polynomial in \(l+1\), absorbed by increasing each exponential degree constant. The normalized polynomial is single-valued on the full exterior of the complex radial disk. To bound the joint harmonic block at a bounded complex meridian direction, the addition formula bounds the squared evaluation norm by the dimension of spherical degree \(l\) times a degree-\(l\) Gegenbauer polynomial of \(\xi\cdot\bar\xi\) divided by its value at one. This grows at most exponentially on a fixed compact complex neighborhood and absorbs all multiplicities. A complex rotation by angle \(z\) then multiplies the block by \(e^{imz}\). The fixed-space path coordinate \(y=P(\tau)\) is now vector-valued, with each entry a real polynomial. Thus the far estimates, two transports, full-circle means and final positive even traces persist, with an improved decay factor \(|\rho|^{-(N-1)/2}\).

In particular, if a nonempty column in any odd \(N\ge3\) satisfies
\[
 \|\Pi_l F_c\|_2\le C_\delta^{\,l+1}/(l!)^{1+\delta}
                        \quad\text{for every }0<\delta<1
\]
about a fixed center \(c\), then its only soft generator is a ball centered at \(c\). The estimate implies the mixed bound for every two-plane through \(c\), since \(|m|\le l\). Every two-plane with a nonzero projection of the incidence therefore has all its rotations preserving the wall. Such two-planes are dense, and the rotation group preserving a compact solid is closed. All real rotations about \(c\) preserve the solid. Connected exterior and the one-sided wall imply a single centered ball. The elementary fixed-argument Bessel ratios for a ball in fact then give the finite-type endpoint \(\|\Pi_l F_c\|\le C^{l+1}/(l!)^2\). [Centered ball coefficients](angular-decay-characterizes-ball.md)

**What worked.** The full punctured radial disk is preserved by every fixed half-integral shift in Hankel order, while a direction-independent round coefficient bound tests all rotation planes simultaneously. **Where it stops.** Integer-order Hankel fields in even ambient dimensions can have radial monodromy; the full-circle mean argument here relies on a single-valued normalized field around that entire disk.
