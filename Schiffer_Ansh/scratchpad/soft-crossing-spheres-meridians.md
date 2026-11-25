# Circular crossing tests for whole sphere components in higher dimensions

Let \(N\ge3\), \(k>0\), and use one prescribed traveling wave. Suppose a true sound-soft obstacle has a whole sphere as one boundary component, separated from its remaining components. A second admissible soft obstacle has an open spherical patch crossing that sphere transversely. Assume their local common exterior sector at the crossing is accessible from infinity. Then the following crossing angles exclude equality of the far fields.

- At acute angle \(60^\circ\), exclusion holds in every dimension and for all incidences.
- At acute angle \(45^\circ\), exclusion holds in every dimension and for all incidences.
- At \(90^\circ\), even a single nonzero real analytic local germ on two spherical patches is impossible. For this angle a whole spherical component is unnecessary.

In particular all three angles exclude coincidences for arrays of ordinary three-dimensional balls, with arbitrary other components. The argument uses the measured one-wave equality only at the accessible portion of the crossing.

## 1. Recover a full band on the intersection sphere

Equal far data make the two physical total fields equal in the accessible sector. The true field extends as a real analytic Helmholtz solution through its actual sphere with homogeneous Dirichlet data, by analytic boundary regularity and noncharacteristic analytic continuation. A compact sphere and the positive separation to its own other walls give a two-sided neighborhood of the entire sphere; local extensions agree on overlaps by continuation from the physical side. On the rival's supporting sphere this extension vanishes in an open subset near the crossing by the shared sector and the zero rival trace. Restrict to a thin connected band on that supporting sphere containing the full intersection \(S^{N-2}\) of the two spheres. It lies within the true extension neighborhood by compactness, hence the restriction vanishes there by analyticity. Even if a portion of this extended band lies within a different rival component, the statement concerns just the true analytically extended field.

Use axial coordinates \(z\in\mathbb R\), transverse radius \(r>0\), transverse angular variable \(\omega\in S^{N-2}\), and set \(a=(N-2)/2\). Then \(v=r^a U\) satisfies

\[
 v_{zz}+v_{rr}+[k^2+r^{-2}(\Delta_{S^{N-2}}+a(1-a))]v=0.
\]

In the meridional upper half-plane \(Z=z+ir\), the two genuine circles meet at \(P\) with positive imaginary part and at \(\bar P\). The disk chart \(w=e^{i\tau}(Z-P)/(Z-\bar P)\) sends their arcs to diameters, since both pass through the pole and are perpendicular to the physical axis. The latter fact follows because their centers are on that axis. After a rotation of \(w\), the pole of the inverse chart is at \(w=1\). Hyperbolic metric invariance here is the elementary identity \(|dZ/dw|^2/(\Im Z)^2=4/(1-|w|^2)^2\). The transformed meridian equation is

\[
 \Delta_w v+\left(\frac{t}{|1-w|^4}
   +\frac{4(\Delta_{S^{N-2}}+a(1-a))}{(1-|w|^2)^2}\right)v=0,
 \qquad t=k^2|P-\bar P|^2>0.
\]

The second part of the potential is rotationally symmetric in the *meridian* coordinate \(w\). On a tangential spherical harmonic of degree \(\ell\) the numerator becomes the real integer

\[
 h=4[a(1-a)-\ell(\ell+N-3)].
\]

Because the two zero surfaces persist on the whole intersection band, every angular coefficient of the true field there satisfies this scalar meridian problem with zero side traces. Its regularity and analytic meridian dependence follow from full angular integration over the compact intersection sphere. Distinguish this harmonic degree \(\ell\) from the vanishing order \(n\) of a nonzero meridian germ.

## 2. Relative degrees through six or eight

At \(90^\circ\) the mixed quadratic derivative of the first potential is nonzero in coordinates along the two meridian rays for two genuine circles. The added radial potential and all its meridian quadratic terms have no mixed derivative. In the degree-\(n+4\) test of [the orthogonal calculation](orthogonal-crossings.md) its terms therefore integrate to zero. This also works on a local angular patch without any projection: take the least meridian order with a nonzero analytic coefficient function of \(\omega\). The degree-\(n\) coefficient is \(A(\omega)\sin(n\theta)\), and the tangential operator differentiates that coefficient without altering its meridian angular harmonic. The degree-\(n+2\) row contains only meridian harmonics \(n,n+2\); applying the tangential operator still produces only those harmonics. The sole surviving degree-\(n+4\) mixed term is the nonzero constant times \(A(\omega)\), a contradiction.

At \(60^\circ\) or \(45^\circ\), the first compatibility in [the sixty-degree](soft-sixty-degree-circles.md) and [the forty-five-degree](soft-fortyfive-degree-circles.md) proofs is unaffected by the added radial potential. At relative degree three the anisotropic forcing comes only from the linear meridian term; at four the lower radial rows give no boundary mismatch. Thus a nonzero coefficient requires the corresponding bisector arrangements in those notes. Project a real meridian germ to the parity of its first harmonic about the surviving bisector. The existing recurrence applies with an additional term \(h(j+1)\) in the **zero** angular mode of each even relative potential degree \(2j\).

At \(60^\circ\) the degree-six trace numerator becomes, up to the same nonzero fixed angular factor,

\[
 \frac{t n(n+3)}{4D_5(n)}[t+3h/4-6(n^2+6n+7)].
\]

For example in the displayed degree-six calculation of the planar note replace \(t\) by \(t+h\) in \(c_{2,0}\) and the multipliers of the \(c_{4,l}\) terms. All offset coefficients at degree four used there (\(l=\pm2,4\)) and at degree three are unchanged. This gives the displayed formula. Thus there are only finitely many possible tangential degrees \(\ell\): the left side \(t+3h/4\) tends to minus infinity with \(\ell\), while the required right side is positive. For each fixed \(\ell\) there is at most one possible meridional vanishing order \(n\in3\mathbb N\).

At \(45^\circ\) let \(s=\pm\sqrt2\) according to the two bisector arrangements and \(x=n(n+8)\) for \(n\in4\mathbb N\). The degree-eight trace vanishes only if

\[
 Q_s(x,t,h)=Q_s(x,t)+h^2
        +h[(4-s)t-(8+10s)x-(88+150s)]=0,
\]

using the planar quadratic \(Q_s\). The [exact recurrence script](circle_bisector_resonance.py) checks this extra radial variable with the same denominator \(D_7(n)\). Degree bounds are still seven after clearing denominators in \(n\) and four in the pair of potential variables, since the new radial potential has the same degree bookkeeping.

For \(s=+\sqrt2\), fixed real \(t\), and \(h\) bounded above, this polynomial is positive once \(x+|h|\) is large: its quadratic part in \((x,h)\) is \(16(2+s)x^2-(8+10s)xh+h^2\), strictly positive with a coercive bound on \(x\ge0,h\le0\). Bounded positive \(h\) also gives positive leading \(x^2\). Hence there are only finitely many possible integer pairs \((x,h)\). For \(s=-\sqrt2\), two distinct pairs at the same \(t\) would give \(t\in\mathbb Q(\sqrt2)\) by subtracting the two quadratics in \(t\). Their linear coefficients cannot agree unless the pairs agree, since \((20+19s)/(4-s)=(59+48s)/7\) is irrational and \(x,h\) are rational. The algebraic conjugate of that fixed \(t\) now solves the \(+\sqrt2\) equation at *all* the same pairs, so there are again only finitely many. This finiteness includes the case of just one pair.

## 3. Finite tangential harmonics and traveling waves

Let \(\mathcal L\) be the sum of squares of the generators of rotations in the \((N-1)\)-dimensional space perpendicular to the centers' line, expressed as ordinary Euclidean differential operators about that line. It equals \(\Delta_{S^{N-2}}\) on \(r>0\) and commutes with the Helmholtz operator. The scaled meridian treatment did not alter any angular harmonics. On a full local band the physical \(U\) therefore has finitely many tangential harmonic degrees, so a nonzero real polynomial in \(\mathcal L\) annihilates it. Unique continuation propagates this identity throughout the connected physical exterior.

For nonaxial incidence this contradicts the traveling plane wave. At a remote sphere about a point on the axis, the same angular differential operator of any fixed order applied to the outgoing scattered far expansion is \(O(R^{-(N-1)/2})\), by the differentiated outgoing compact-source expansion. On a generic ray a positive-degree polynomial in \(\mathcal L\) applied to the nonaxial plane has a leading positive power of \(R\) with nonzero coefficient: the principal symbol of \(\mathcal L\) on its phase is the negative sum of squares of its tangential angular derivatives, nonzero at a generic azimuth. A nonzero constant polynomial also cannot annihilate the plane plus a decaying field. This rules out all nonaxial incidences for both angles in all dimensions.

For axial incidence the incoming plane is purely tangential degree zero. If degree zero were absent from the physical band, an annihilating polynomial with nonzero constant value would contradict the same far expansion. Take a real polynomial that kills each surviving nonzero degree and has value one on degree zero. Applied globally to \(U\) it retains the incident plane plus an outgoing field, and on the band it is the rotationally symmetric meridian coefficient with the two Dirichlet traces. Its real projections are independent because any real relation there would continue to infinity and contradict the phases of that traveling plane. Thus its scalar meridian problem at \(h_0=(N-2)(4-N)=1-(N-3)^2\) must admit two independent real germs of distinct orders. At \(60^\circ\) the strict-order dependence in §2 rules this out for every dimension.

At \(45^\circ\), if two distinct orders supplied \(x,y\) at this same rational \(h_0\), subtraction gives

\[
 t=\frac{16(2+s)(x+y)+16(50+22s)-(8+10s)h_0}{20+19s}.
\]

View \(Q_s(x,t,h_0)\) as a quadratic in \(x\) and put \(S=x+y\). Substituting this expression into its root product \(xy\), which is rational, forces its \(\sqrt2\) coefficient to vanish. Clearing denominators yields

\[
1497h_0^2-(118552+14144S)h_0-35072S^2-1459456S-11826944=0.
\]

For example the rational-product formula before subtraction of the conjugate is \([(3-s)t^2-(196+299s)t+16(312+105s)+h_0^2+h_0((4-s)t-88-150s)]/[16(2+s)]\). Its rational part also yields

\[
59248xy=27136S^2-915h_0^2-912304+360720S+108052h_0+11376S h_0.
\]

Each of \(x,y\) is divisible by 16. Reducing the irrational-part equation modulo 16 gives \(h_0(9h_0-8)=0\pmod {16}\). In particular \(h_0\) must be even and then divisible by four, as is seen on substituting \(h_0=2v\) and reducing by four. On the other hand the rational-part equation modulo 32 requires \(13h_0^2+20h_0+16=0\pmod {32}\). At \(h_0=4u\) its left side is \(16(u^2+u+1)=16\pmod {32}\), a contradiction. This actually proves that no fixed integer radial coefficient \(h\) can allow two different orders. All axial incidences in all dimensions are excluded.

**What worked.** The transverse-sphere Laplacian enters the meridian formula only as a radial potential. It can change the allowed orders of a real germ, yet the explicit angular obstructions leave finitely many tangential degrees. Whole-sphere continuation and the physical traveling-wave profile then exclude the claimed coincidences. **Where it stops.** For the oblique angles, an isolated nonspherical true wall patch alone does not supply the full tangential band used here. Other oblique angles and hidden intersections require additional conditions.
