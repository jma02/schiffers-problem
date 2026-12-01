# Translating the reversed illumination of one traveling plane

Fix \(k>0\), \(d\in S^{n-1}\), \(n\ge2\). Suppose two distinct bounded sound-soft obstacles with one-sided \(C^2\) walls and connected exteriors give the same full complex far field for the incident plane from \(d\). Let \(A=S_D-S_K\) be the difference of their scattering matrices in the free-identity normalization, and \(h=\dim_{\mathbb C}\ker(A|_{L^2(S^{n-1})})\). Restriction of returning total fields to a discrepancy chamber injects this kernel into its Dirichlet eigenspace, so \(h<\infty\), including for intersecting obstacles. Here a returning input means one for which the two outgoing patterns agree. The first measurement determines the reversed incident measure
\[
 m=JS_D\delta_d=JS_K\delta_d=\delta_{-d}+f\,d\sigma,\qquad
 Jg(\omega)=\overline{g(-\omega)}.
\]
It returns on the same obstacles by conjugation of the physical total. Its smooth density \(f=J(S_D-I)\delta_d\) is real analytic and nonzero, since a nonvanishing traveling plane cannot satisfy a Dirichlet wall condition with zero scattering. [Incoming convention and chamber injection](03-incoming.md) · [Time reversal](../../Schiffer_Ansh/scratchpad/reversed-column.md)

For \(z\in\mathbb C^n\), translate this incident wave and normalize its atomic coefficient back to one. The difference from \(m\) is the smooth density
\[
          g_z(\omega)=\big(e^{ik(\omega+d)\cdot z}-1\big) f(\omega).
\]
The complex dot product is bilinear. Each \(g_z\) is an ordinary square-integrable Herglotz illumination, also at nonreal \(z\). Let \(Z=\{z:A g_z=0\}\). Then
\[
   0\in Z,\qquad s:=|Z|-1\le h.
   \tag{1}
\]
At every \(z_*\in Z\), some \(c,\epsilon>0\) satisfy
\[
   \|A g_z\|_{L^2}\ \ge\ c\,|z-z_*|^{\,h-s+1}
       \qquad (|z-z_*|<\epsilon).
   \tag{2}
\]
In particular, when the pair has no returning \(L^2\) input, *every* nonzero translated reversed illumination separates it. The lower bound near zero is then linear, uniformly in direction. For any attainable first pattern, apply (1) to every pair in its finite catalogue. Except for finitely many points in all of \(\mathbb C^n\), the single additional illumination \(g_z\) distinguishes every member of that catalogue. The second outgoing pattern requires a new measurement or a forward computation on the proposed candidates. [Finite one-pattern catalogue](../../finite_list_short.tex)

## Independence of the shifted angular densities

For distinct \(z_j\in\mathbb C^n\) and complex polynomials \(P_j\), an identity
\[
       \sum_j P_j(\omega)e^{ik\omega\cdot z_j}=0
                      \quad (\omega\in S^{n-1})
   \tag{3}
\]
implies each \(P_j\) vanishes on the sphere. To see this, take a real orthonormal two-frame \(u,v\) and use the complexified great circle
\[
   \omega(t)=\tfrac12(t+t^{-1})u+\tfrac{1}{2i}(t-t^{-1})v,\qquad t\in\mathbb C^*.
\]
If some \(P_j\) is nonzero on the sphere, one can choose a frame where its restriction is nonzero and the projections of all \(z_j\) to the complexified frame plane are distinct. The first condition holds on an open set after choosing a circle through a point of nonvanishing. Each forbidden projection equality lies in a proper closed real-analytic subset of the frames, with empty interior (in dimension two the plane is already the whole space). On this circle (3) becomes \(\sum_j p_j(t)e^{a_jt+b_j/t}=0\), with Laurent polynomials \(p_j\) and distinct pairs \((a_j,b_j)\). The identity extends from the unit circle to \(\mathbb C^*\).

Group equal \(a_j\), and let \(t\) tend to infinity along a ray strictly ordering the real parts of all distinct \(a_jt\). After division by the largest exponential, that group's coefficient \(\sum p_j(t)e^{b_j/t}\) decays exponentially, or is identically zero if only one group remains. It is meromorphic in \(1/t\) at zero, so it vanishes identically. Remove this group and repeat. Within each group the \(b_j\) are distinct. Sending \(1/t\) to infinity on an ordering ray similarly forces each Laurent polynomial to vanish. This contradicts the selected nonzero restriction. Multiplying (3) by \(f\) preserves the conclusion, since \(f\ne0\) on an open real patch and (3) is analytic. Thus any finite collection of \(g_z\) with distinct nonzero \(z\) is linearly independent, by including the shift zero for the constant terms. This gives (1).

## How rapidly the measurement can split

Write \(N=\ker(A|_{L^2})\) and let \(z_*\in Z\). An analytic arc \(\eta(t)=t^e v+O(t^{e+1})\) with \(0\ne v\in\mathbb C^n\) has \(e\ge1\). At order \(je\) in \(g_{z_*+\eta(t)}-g_{z_*}\), the \(L^2\) coefficient is
\[
 f(\omega)e^{ik(\omega+d)\cdot z_*} P_j(\omega),\qquad
 P_j(\omega)=\frac{(ik)^j}{j!}\big((\omega+d)\cdot v\big)^j
                     +\text{a polynomial of degree at most }j-1 .
\]
Only \(j\) copies of the leading term of \(\eta\) can give degree \(j\) at this order. The polynomial has degree exactly \(j\) even as a function on the sphere. Choose a real frame on which \(v\) has nonzero projection. On its complexified circle, one of the Laurent coefficients of order \(j\) or \(-j\) is nonzero; a polynomial of degree \(j-1\) contributes to neither. Consequently the displayed coefficients for \(1\le j\le q\), together with all \(s\) known returning densities \(g_z\) for nonzero \(z\in Z\), are independent. Indeed (3) separates the distinct shifts, while at \(z_*\) the distinct degrees separate them from each other and from any constant coefficient.

Take \(q=h-s+1\). If (2) failed, there would be an analytic arc as above along which \(\|A g_{z_*+\eta(t)}\|=o(|\eta(t)|^q)\). For the arc step, the squared norm is real analytic in \(\Re z,\Im z\) by the norm-convergent exponential series and boundedness of \(A\). Apply real semianalytic curve selection at \((0,0)\) to
\[
  |\eta|>0,\quad b>0,\quad \|A g_{z_*+\eta}\|^2 < b|\eta|^{2q}.
\]
Failure of the bound puts \((0,0)\) in the closure. Since \(A g_{z_*}=0\), every coefficient through order \(qe\) on this arc belongs to \(N\) before applying \(A\). In particular \(N\) contains the \(s+q=h+1\) independent functions just constructed. This contradiction proves (2). The same proof gives a joint order bound. On a chosen complex line through each of the \(s+1\) returning shifts, let \(\ell_i\) be the first positive order with nonzero derivative of the mismatch along that line. Independence at all the shifts gives \(s+\sum_i(\ell_i-1)\le h\), or \(\sum_i\ell_i\le h+1\). [Analytic curve selection, Lemma 2.6](https://www.numdam.org/item/BJHTUP11_1980__0097__P0_0.pdf#page=52)

## What moving the material supplies

Let \(M_z g=e^{ik\omega\cdot z}g\). For real \(z\), the scattering matrix of \(D+z\) is \(M_{-z}S_D M_z\). The common reversed input at the translated walls is therefore \(e^{-ikd\cdot z}M_{-z}m\), since \(J M_z=M_z J\) for real \(z\). Returning to the original material coordinates multiplies it by \(M_z\) and yields precisely \(e^{-ikd\cdot z}m\). Rotating both walls and the incident direction likewise pulls back their reversed input to the original one. The translation formulas for kernels continue holomorphically to complex \(z\), with the same shift in both factors. This covariance gives no independent shift of the illumination relative to the walls. In fact (1)–(2) exclude every sufficiently small nonzero relative shift for an actual distinct matching pair.

There is an algebraic test even if the full angular kernels are required to obey compact-source exponential bounds on the whole complex quadric. In the existing planar reciprocal model one matrix is the actual matrix of a disk, the other is an abstract unitary reciprocal matrix, and their distributional return space is exactly \(\mathrm{span}\{\delta_d,m\}\). Thus \(h=0\). Here is a growth detail beyond local real analyticity of that construction. In its notation the nonidentity Fourier multipliers of the disk square root \(U\) are bounded by \(C^{l+1}/(l!)^2\) at order \(l=|m|\), by the large-order disk Bessel quotient. The heat multipliers \(e^{-l^2}\) obey the same bound. With the circle parameters \(w,t\in\mathbb C^*\), summing the Laurent kernels costs at most \(C\exp(C\sqrt{\max(|w/t|,|t/w|)})\), by the factorial series. Since \(|\operatorname{Im}\omega(w)|=||w|-|w|^{-1}|/2\), this is bounded by
\[
       C\exp\!\big(C(|\operatorname{Im}\omega(w)|
                       +|\operatorname{Im}\omega(t)|)\big).
\]
The trigonometric multipliers and finite polynomial functionals cost polynomial factors which this bound absorbs after enlarging \(C\). The shear uses only such functionals and a column of \(U-I\) or its reflected conjugate. Composing smoothing kernels through real angular variables preserves the bound. In the model's exponential \(e^{iH}-I=iH+H Q H\), \(Q\) is bounded on \(L^2\); Cauchy–Schwarz between the two outer continued kernels gives the same bound. Hence both model kernels \(S_j-I\) satisfy the displayed joint type estimate. Conjugating the matrices by \(M_z\) supplies the entire translation covariance, and rotating them gives the simultaneous rigid-motion covariance of their full kernels. At their original placement no nonzero complex shift of \(m\) returns. This verifies the failure of the fixed-wall inference even with one physical matrix, reciprocity, unitarity at real poses and whole-quadric angular growth. Realization of the second matrix by a local sound-soft wall remains open, as does uniqueness for the original pure plane. [Exact reciprocal construction and disk coefficients](../../Schiffer_Ansh/scratchpad/reversed-column.md) · [Wall-source identity](20-source-cancellation.md) · [Transverse charge moments](42-native-wall.md)
