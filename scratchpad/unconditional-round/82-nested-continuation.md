# A radial intensity trace distinguishes every planar Jordan candidate for one column

Fix a nonempty sound-soft planar Jordan solid, a traveling plane \(p(x)=e^{ikd\cdot x}\), and its full calibrated far field \(F\). For any Jordan candidate \(D\) giving this same column, let \(f_D\) map \(\{|z|>1\}\) conformally onto its physical exterior, with \(f_D(\infty)=\infty\) and positive derivative at infinity. Write

\[
 f_D(z)=a_D z+b_D+\sum_{m\ge1}c_{m,D}z^{-m},\qquad a_D>0 .
\]

Then there is a direction \(\omega\) chosen from \(F,k,d\) and a common enclosure alone such that, on the whole candidate list, the scalar trace

\[
                 I_D(r)=|U_D(f_D(r\omega))|^2,\qquad r>1,           \tag{1}
\]

identifies \(D\) uniquely. Its values on any open radial interval suffice, including intervals arbitrarily near \(r=1\). For strictly nested candidates, every nonforward direction with \(F(\omega)\ne0\) already separates the two traces. Both statements concern the *same* prescribed plane and full complex far field. The coordinate in (1) uses each candidate's own wall. This distinction matters because two matching obstacles have identical intensities at every fixed physical point in their unbounded common exterior.

## The radial oscillation gives strict separation for buried walls

Take \(F\) in the convention \(w(x)=e^{ik|x|}|x|^{-1/2}(F(\hat x)+O(|x|^{-1}))\) for the outgoing part \(w=U_D-p\). By Rellich it is a single field for all candidates outside a common ball. Fix a nonforward \(\omega\), put \(c=d\cdot\omega<1\), and let \(\tau_D=k a_D(1-c)>0\). Along the chosen conformal radius, the far expansion gives

\[
 \sqrt r\,[I_D(r)-1]=2\Re\{e^{i\tau_Dr} B_{0,D}\}+O(r^{-1/2}),\qquad
 B_{0,D}=a_D^{-1/2}F(\omega)e^{ik(\omega-d)\cdot b_D}.            \tag{2}
\]

Consequently an interval of (1) determines the positive frequency \(\tau_D\) when \(F(\omega)\ne0\). Indeed (1) is real analytic throughout \(1<r<\infty\), and two different positive frequencies with nonzero coefficients have positive mean-square difference at infinity. In particular, if \(a_D\ne a_K\), then

\[
 \lim_{R\to\infty}\frac1R\int_R^{2R} r\,|I_D(r)-I_K(r)|^2\,dr
       =2|F(\omega)|^2\left(\frac1{a_D}+\frac1{a_K}\right)>0 .     \tag{3}
\]

The leading conformal coefficient \(a_D\) is the logarithmic capacity. Strict inclusion \(K\Subset D\) gives \(a_K<a_D\) directly by the Schwarz lemma applied to \(z\mapsto 1/f_K^{-1}(f_D(1/z))\) on the unit disk. Its derivative at zero is \(a_K/a_D\), and equality would make the two exteriors equal. This proves the nested statement at every chamber multiplicity. Formula (3) uses an arbitrarily long radial window when capacities are arbitrarily close.

## Why one direction also separates equal capacities

Choose an enclosure \(B_{R_0}(0)\) for all the candidates. For example, beyond a sufficiently large measured radius \(|w|<1\), uniformly. An outermost point of a rival outside that radius would have a directly exposed zero wall trace there, contrary to \(|p+w|>0\). The boundary mean \((2\pi)^{-1}\int f_D(e^{it})\,dt=b_D\) therefore satisfies \(|b_D|\le R_0\). The Jordan boundary correspondence suffices. The forward value \(F(d)\ne0\), since the optical theorem would otherwise give zero radiated power and Rellich would leave only the nonvanishing incident plane on a soft wall.

Choose a sufficiently nearforward \(\omega\ne d\) that \(F(\omega)\ne0\),
\[
 2kR_0|\omega-d|<2\pi,\qquad
 \left(\nabla_S\log|F|(\omega)-\tfrac12\omega\right)\cdot(\omega+d)\ne0 .
 \tag{4}
\]
The last expression tends to \(-1\) at \(d\), since the spherical gradient there is perpendicular to \(d\). Thus a punctured interval of directions works for *all* the candidates.

Suppose \(I_D=I_K\) on an interval. The capacities agree by (2); call their value \(a\) and the common frequency \(\tau\). On the far exterior form the complex incident-normalized scattered field
\[
 H(x)=e^{-ikd\cdot x}w(x),\qquad
 B_D(r)=\sqrt r\, e^{-i\tau r}H(f_D(r\omega)).
\]
The function \(B_D\) has a full expansion in integer powers of \(1/r\) with leading coefficient \(B_{0,D}\). This follows by substituting the convergent Laurent expansion of the chart into the differentiated outgoing expansion to each fixed order. No convergence of the resulting far series is needed. The outgoing expansion itself follows by Green representation on a fixed enclosing circle and the Hankel asymptotics there. [Hankel expansions and their derivatives](https://dlmf.nist.gov/10.17)

The equality \(|1+H(f_D(r\omega))|^2=|1+H(f_K(r\omega))|^2\) gives
\[
 2\Re\{e^{i\tau r}(B_D-B_K)\}
         =-r^{-1/2}(|B_D|^2-|B_K|^2).
\]
A first nonzero asymptotic coefficient of \(B_D-B_K\), say \(C r^{-j}\), is impossible. Multiply by \(r^j\) and choose \(r\to\infty\) so \(e^{i\tau r}C=|C|\). The right side tends to zero since \(B_D,B_K\) are bounded. Thus \(B_D-B_K=O(r^{-N})\) for every \(N\), and \(B_D/B_K=1+O(r^{-N})\) for every \(N\) since their common leading coefficient is nonzero. The radial intensity identity has recovered the relative phase and modulus of \(H\) to all asymptotic orders.

If the two exterior maps differ, there is now a first Laurent difference along this ray,
\[
      f_D(r\omega)-f_K(r\omega)=r^{-m}v+O(r^{-m-1}),\qquad v\ne0 .
\]
Here \(m=0\) allows a translation, and the complex value of a nonzero Laurent coefficient times \(\omega^{-m}\) is viewed as a planar vector. On the short segment between the two image points, the large-\(|x|\) estimates, uniform in a small cone about \(\omega\), are
\[
 \nabla\arg H=k(\hat x-d)+O(|x|^{-1}),\qquad
 \nabla\log|H|=
   \frac{\nabla_S\log|F|(\hat x)-\tfrac12\hat x}{|x|}
         +O(|x|^{-2}).
\]
Integrate the first along the segment. For \(m>0\) the phase change is small, so flatness of the ratio gives \((\omega-d)\cdot v=0\). For \(m=0\) the limiting phase change \(k(\omega-d)\cdot(b_D-b_K)\) is a multiple of \(2\pi\); (4) makes it zero. The second integral, multiplied by \(r^{m+1}\), tends to \(a^{-1}(\nabla_S\log|F|-\omega/2)\cdot v\), and flatness makes it zero too. In the plane \(\omega+d\) is perpendicular to \(\omega-d\); (4) gives independence of these two linear constraints. This contradicts \(v\ne0\). The maps and their image exteriors therefore coincide.

## What this gives at the two complete walls

For a finite list of candidates one normalized radius \(r\) separates all of them by one real value (1) outside a locally finite subset of \(1<r<\infty\). Indeed each difference is a nontrivial real-analytic function of this single variable. Such radii exist arbitrarily near the wall. If all the walls are analytic, both conformal maps and native homogeneous Dirichlet fields extend analytically across their respective walls. Every pair then differs in a finite-order radial derivative of intensity at \(r=1\), and *every* sufficiently near-wall radius separates the finite list. For merely \(C^2\) parents the discreteness assertion concerns the open interval, without control of accumulation at \(r=1\).

This gives a necessary discrepancy between the inward radial continuations of any purported strict pair in their normalized charts. It also shows exactly how a real intensity trace can retain the phase of the scattered wave through its interference with the prescribed plane. The far column does not supply the physical location \(f_D(r\omega)\) of an extra reading without specifying a candidate. Coincidence of the two zero wall traces at \(r=1\) imposes no equality on (1) for \(r>1\). Strictly nested one-plane uniqueness in homogeneous space remains open. [Related fixed-field local determination](75-conormal-continuation.md) · [Earlier conormal tests near a buried wall](71-buried-continuation.md)
