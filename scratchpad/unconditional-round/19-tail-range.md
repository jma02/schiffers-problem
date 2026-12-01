# The two reversed tails can survive every fractional range test below the endpoint

Fix any planar wavenumber and incident direction. There are concentric physical sound-soft disks of radii \(a<b\) whose intervening annulus has an exact Dirichlet doublet at that wavenumber. Write \(S_a,S_b\) for their scattering matrices, \(F=S-I\), and \(|F|=(F^*F)^{1/2}\). There is an abstract reciprocal unitary \(S_2\), differing from \(S_b\) by finite rank, with the following properties.

* Its only distributional coincidences with the **physical** \(S_a\) are the forced plane and its time reverse. Its own smoothing part \(F_2\) is injective even on angular distributions.
* For every \(0<s<1\), \(\operatorname{Ran}|F_2|^s=\operatorname{Ran}|F_b|^s\), with equivalent range norms. This includes the factorization-method range at \(s=1/2\). Thus all its point-source membership tests recover the larger disk. [Kirsch's range theorem](https://doi.org/10.1088/0266-5611/14/6/009)
* At \(s=1\) the intersection of the two operator ranges has codimension exactly two in each. In the physical outer-disk range the two missing classes are represented by the common column \(f=F_a\delta_d=F_2\delta_d\) and its reflected conjugate \(Jf\), where \(Jg(\omega)=\overline{g(-\omega)}\).

Here ordinary ranges have domain \(L^2(S^1)\). The construction concerns what can be deduced from ranges and reciprocity. The actual larger disk distinguishes the plane, as the endpoint calculation below also proves.

## A finite-rank alteration of the outer disk

Take the annulus \(\eta<r<1\) for small \(\eta>0\). Its second eigenvalue is the first angular-order-one doublet. Indeed, as \(\eta\downarrow0\) its ordered eigenvalues converge to those of the unit disk by zero extension and logarithmic cutoffs at the origin. The disk's second eigenvalue \(j_{1,1}^2\) is an isolated doublet, and both order-one modes converge to it. Dilate both radii by the square root of this annular eigenvalue divided by \(k\). Then \(ka\to0\) and \(kb\downarrow j_{1,1}\) strictly from above by strict Dirichlet monotonicity of the radial ground state. Take \(\eta\) small enough that \(k^2\) is an interior eigenvalue of neither disk. [Annular cutoff argument](16-infinite-rank.md)

Use \(S(T)=(I-iT)(I+iT)^{-1}\). On circle Fourier mode \(m\), disk scattering has multiplier \(-H^{(2)}_{|m|}(kr)/H^{(1)}_{|m|}(kr)\), hence its real Cayley parameter is \(-J_{|m|}(kr)/Y_{|m|}(kr)\) wherever defined. At the small radius all parameters are strictly positive. This follows for small \(ka\) from the alternating series for \(J_m\), the small-argument signs of \(Y_0,Y_1\), and their order recurrence. Denote this diagonal operator by \(T_a\). Choose a positive even diagonal \(T\) agreeing with the outer disk parameter at all sufficiently large orders and with \(T_m>(T_a)_m\) at every order. This is possible since \((T_a)_m/T_m\sim(a/b)^{2|m|}\) at large orders. Altering finitely many nonzero multipliers preserves all the outer disk ranges, so \(\operatorname{Ran}T^s=\operatorname{Ran}|F_b|^s\) for \(s>0\). [Disk multipliers](../../Schiffer_Ansh/scratchpad/reversed-column.md) · [Large-order estimates](https://dlmf.nist.gov/10.19)

Put \(B=T-T_a\), \(q=(I+iT_a)^{-1}\delta_d\). Let \(P\) project orthogonally onto the span of \(B^{1/2}q,B^{1/2}Jq\). Both are smooth. They are independent since \(B^{1/2}\) is injective on distributions and \(q,Jq\) have distinct atoms. Define

\[
 T_2=T_a+B^{1/2}(I-P)B^{1/2}=T-UU^*,\qquad S_2=S(T_2),
\]

where the two columns of \(U\) are \(B^{1/2}\) applied to an orthonormal basis of \(\operatorname{Ran}P\). The nonnegative \(T_2\) commutes with \(J\), giving unitarity and reciprocity of \(S_2\). The difference from \(S_b\) has finite rank by the resolvent identity. These operators have jointly analytic scattering kernels. The diagonal multipliers decay superexponentially and the columns of \(U\) are linear combinations of \(Bq,BJq\) with the same decay. The identity \((I+iT_2)^{-1}=I-iT_2-T_2(I+iT_2)^{-1}T_2\) preserves analytic smoothing of the correction by composition through a bounded middle factor.

On distributions the nullspace of \(T_2-T_a\) is precisely \(\operatorname{span}(q,Jq)\) by injectivity of \(B^{1/2}\). Since \(S(T)=2(I+iT)^{-1}-I\), the coincidence space is its image under \(I+iT_a\), namely \(\operatorname{span}(\delta_d,JS_a\delta_d)\). The nonnegative quadratic form of \(T_2\) on distributions bounds \(\|T_a^{1/2}g\|_2^2\) from below, so \(T_2\) and \(F_2\) are injective there. In particular a traveling atom cannot have its \(F_2\)-image reproduced by any \(L^1\) density. [Single-obstacle range exclusion](../traveling-atom-range.md)

## All subcritical powers

Each column of \(U\) belongs to \(\operatorname{Ran}T^{1-\epsilon}\) for every \(0<\epsilon<1\), by its formula as \(B\) times a distribution and superexponential diagonal decay. Further, \(\|T^{-1/2}U\|<1\). Indeed \(T^{-1/2}B^{1/2}\) is diagonal with every entry strictly between zero and one. Its norm restricted to the finite-dimensional space \(\operatorname{Ran}P\) is strictly below one by compactness of that unit sphere.

Fix \(0<s<1\) and choose \(0<\epsilon<\min(1/2,1-s)\). The fractional-power resolvent formula expresses \(T_2^s-T^s\) as the integral of

\[
 -\frac{\sin(\pi s)}{\pi}\,t^s(T+tI)^{-1}UU^*(T_2+tI)^{-1},\qquad 0<t<\infty .
\]

After applying \(T^{-s}\) on the left this integral converges in operator norm. At zero the left column factor is \(O(t^{-s-\epsilon})\) by diagonal calculus. The right one is \(O(t^{-\epsilon})\), using

\[
 (T_2+tI)^{-1}U=(T+tI)^{-1}U[I-U^*(T+tI)^{-1}U]^{-1}.
\]

The bracketed inverse is uniformly bounded by the preceding strict norm bound. Thus the integrand is \(O(t^{-2\epsilon})\) near zero and \(O(t^{s-2})\) at infinity. Its integral is compact as a norm limit of integrals of finite-rank operators. Multiplying back by \(T^s\) gives \(T_2^s=T^s(I+K_s)\) with \(K_s\) compact. Injectivity of \(T_2^s\) implies injectivity of \(I+K_s\), hence its bounded invertibility by Fredholm's alternative. Finally \(|F_2|=2T_2(I+T_2^2)^{-1/2}\), which proves the assertion for \(|F_2|^s\).

The geometric test at \(s=1/2\) can also be read off directly. For a point source at radius \(\rho>0\), the squared Picard summand in Fourier order \(m\to+\infty\) is proportional asymptotically to \(J_m(k\rho)^2/|(F_b)_m|\asymp (\rho/b)^{2m}/m\). The series converges exactly inside the disk, including its center by the constant mode.

## What the full range detects

For any hypothetical physical match, in any dimension, \(c f+c'Jf\in\operatorname{Ran}F_j\) gives an entire transparent input \(c\delta_d-c'JS_j\delta_d-g\) for that candidate, with \(g\in L^2\). The dominant-atom range theorem forces \(|c|=|c'|\), since an atom strictly larger than the opposite one survives any smooth or \(L^1\) correction. For nonzero coefficients the entire field cannot vanish on an open ball. It must therefore furnish an interior Dirichlet eigenfunction on every material component. In particular, a single nonresonant component forces the two classes of \(f,Jf\) to be independent modulo that candidate's full range. [Dominant-atom theorem](../traveling-atom-range.md)

No nonzero linear combination of the columns of \(U\) lies in \(\operatorname{Ran}T\). Applying \(T^{-1}\) gives \((I-T^{-1}T_a)\) times a nonzero combination of \(q,Jq\). The second term is smooth by the exponential radius ratio, while the first retains an atom. Thus \(Tx=T_2y\) forces \(U^*y=0\) and \(x=y\). The common range equals \(T(\ker U^*)=T_2(\ker U^*)\), of codimension two in both.

Both \(f\) and \(Jf\) are in \(\operatorname{Ran}F_b\) by the same exponential radius ratio of disk scattering multipliers. On the other hand \(F_2\delta_d=f\) and \(F_2JS_a\delta_d=-Jf\). Injectivity on distributions and the two independent atoms exclude every nonzero linear combination from \(\operatorname{Ran}F_2\). This identifies both missing classes. For two actual concentric disks, membership of \(f\) in the outer full range already distinguishes the plane by the outer single-atom exclusion. For an arbitrary pair the unresolved physical question is what places the proposed common column in that full range. Even exact agreement with the larger disk at every lower power allows both endpoint classes to escape.

**An infinite-rank variant.** One can also impose \(\ker_{\mathcal D'}(S_2-S_b)=0\), retaining the same fractional ranges, two endpoint defects and coincidences with \(S_a\). Multiply the high-order entries of \(T\) above by \(1+e^{-m^2}\), and choose the finitely many low entries so that \(S(T)-S_b\) is nonzero in every mode. All range proofs still apply. The diagonal difference \(S(T)-S_b\) maps any distribution to coefficients \(O(T_m e^{-m^2}(1+|m|)^N)\) for some \(N\). The resolvent identity places the range of \(S_2-S(T)\) in \((I+iT)^{-1}\operatorname{span}(Bq,BJq)\). Divide a nonzero member's coefficients by \(T_m e^{-im\arg d}\). Their even and odd subsequences tend to \(c+c'\) and \(c-c'\), with at least one nonzero, since \(B_m/T_m\to1\). Hence the two differences cannot cancel on a distribution unless both outputs vanish. The diagonal difference is injective, proving the assertion.
