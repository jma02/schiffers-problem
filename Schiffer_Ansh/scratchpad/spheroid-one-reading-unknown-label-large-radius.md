# A single complex receiver identifies large confocal spheroids with unknown wall label

Fix a positive wavenumber, a prolate or oblate confocal family in three dimensions, its center, rotational axis and focal distance, and any one incident plane-wave direction. For every sufficiently large true radius, one complex linear far-field receiver identifies both the radius and the homogeneous soft or hard label among **all** radii in that family. The receiver weights and the threshold depend only on the given parameters. The two labels occupy opposite asymptotic directions after an explicit demodulation of the same complex reading.

## 1. A modulus which vanishes only at infinity

Use dimensionless radius \(z\), focal parameter \(c=kf\), and \(p=z^2-\sigma c^2\), with \(\sigma=1\) for prolate and \(\sigma=-1\) for oblate. Let \(n,n+1\) be the two high active degrees from the [prolate comparison](prolate-two-axial-modes-unknown-wall.md) or the [oblate comparison](oblate-two-modes-all-aspects-and-labels.md). Axial incidence uses zonal modes and nonaxial incidence uses consecutive azimuthal ground states. Write \(\Delta=\lambda_1-\lambda_0>0\). For each pair the known calibrations of the measured modal far coefficients give \(E_j^B=1-2kF_j/(4\pi i\overline{\Phi_j(d)})=-e^{-2i\Theta_j^B}\). A single weighted complex integral of the far field gives the sum \(S=E_0^B+E_1^B\) by adding the known constant 2.

Put \(G_B=\Theta_0^B-\Theta_1^B\). The established global bounds give \(-\pi/2<G_B<\pi/2\) for both labels at every positive admissible radius. Hence

\[
 S=-2\exp[-i(\Theta_0^B+\Theta_1^B)]\cos G_B,\qquad |S|=2\cos G_B>0.
\]

For oblate members the [focal-disk argument](oblate-one-soft-reading-and-disk-limit.md) gives the same strict bounds at \(z=0\). For the prolate family as \(z\downarrow c\), the outgoing irregular radial factor dominates the regular one. Each soft factor \(E_j^D\) tends to \(1\), since the outgoing value has purely imaginary leading coefficient and nonzero magnitude. Each hard factor has the same limit: for order \(m>0\) the irregular solution diverges like \((z-c)^{-m/2}\) and its derivative dominates the regular derivative; for \(m=0\) it has a nonzero logarithmic coefficient and its derivative again dominates. Thus \(|S|\to2\) for both labels at that end. These local solutions and their Wronskian are also described in [DLMF §30.11](https://dlmf.nist.gov/30.11). Consequently both labeled moduli have positive minima on every bounded closed radial interval, including the limiting endpoint.

## 2. Expansion and inversion of the small measured modulus

Let \(R_j\) be the outgoing radial function and \(H_j=p|R_j|^2\), with unit flux normalization. Write \(A_j=\lambda_j-\sigma c^2\). In the signed or positive Laplace formula previously proved, \(H_j=1+\int_0^\infty e^{-zs}h_j(s)\,ds\) for sufficiently large \(z\). At the origin the potential density is \(v_j(s)=A_js+O(s^3)\) and the Volterra formula gives \(h_j(s)=A_js/2+O(s^3)\). Indeed its inhomogeneous term is \(2v_j/(4+s^2)\), and the integral remainder is \(O(s^3)\) after using \(v_j,h_j=O(s)\). The exponentially weighted absolute integrability bounds already proved control the rest of the integral also after finitely many differentiations, by moving a fixed distance farther into the convergence half-plane. Therefore

\[
H_j=1+\frac{A_j}{2z^2}+O(z^{-4}),\quad
H'_j=-\frac{A_j}{z^3}+O(z^{-5}),\quad
H''_j=\frac{3A_j}{z^4}+O(z^{-6}).
\]

The soft phase is \(\theta_j' =1/H_j\). The hard phase is \(\theta_j+\delta_j\) with

\[
\delta_j=\pi/2+\arctan(zH_j/p-H_j'/2)
=\pi/2+z^{-1}+(\sigma c^2+A_j-1/3)z^{-3}+O(z^{-5}).
\]

The remainders differentiate termwise to the orders used here by the same Laplace estimates. The global half-turn comparisons give \(G_D(\infty)=G_H(\infty)=\pi/2\). For either label

\[
G_B=\pi/2-\frac{\Delta}{2z}+O(z^{-3}),\qquad
G_B'=\frac{\Delta}{2z^2}+O(z^{-4}).
\]

It follows that \(r=|S|=\Delta/z+O(z^{-3})\) and \(r'=-\Delta/z^2+O(z^{-4})\) for both labels. Choose the start of the two strictly decreasing tails, then choose a positive lower threshold for \(r\) below both core minima. Every member yielding a sufficiently small \(r>0\) lies in a tail and has

\[
z=\frac{\Delta}{r}+O(r).
\]

## 3. Label from the same reading

The outgoing phases are \(\theta_j=z-(n+j+1)\pi/2+O(z^{-1})\) modulo \(2\pi\). Defining

\[
C(S)=\frac{S}{|S|}\exp\!\left(\frac{2i\Delta}{|S|}\right)
\]

gives \(C(S)= i(-1)^n+O(r)\) on the soft branch and \(C(S)=-i(-1)^n+O(r)\) on the hard branch, because the sum of the two derivative phase shifts is \(\pi+O(z^{-1})\). The sign of \((-1)^n\operatorname{Im} C(S)\) specifies the label. The strict modulus inverse for that label then gives the unique \(z\). All excluded smaller radii include the opposite label. As a secondary check at equal large radii, \(\delta_1-\delta_0=\Delta/z^3+O(z^{-5})\); therefore \(|S_H|-|S_D|=2\Delta/z^3+O(z^{-5})\).

**What worked.** The radial size reconstructed to additive \(O(r)\) from the measured modulus cancels the rapid wrapped phase. The known degree phase leaves a sign that distinguishes the two wall laws. The bounded-core endpoint analysis is essential to exclude small look-alikes.

**Where it stops.** The threshold is asymptotic and depends on the selected angular pair. Arbitrarily small errors in the modulus can be amplified when \(r\) is small. Positive radii of arbitrary size and either unknown label are already covered by the two-receiver result. A one-receiver theorem on the whole unknown-label family is a separate question.
