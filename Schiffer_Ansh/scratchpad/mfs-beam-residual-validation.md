# One-wave MFS beam validation by a weighted exterior Rellich identity

Let $D\subset\mathbb R^2$ have $C^2$ boundary $\Gamma$ and be strictly star-shaped about $c$. Write $X=x-c$, $r=|X|$, $h=X\cdot\nu>0$ with $\nu$ directed from the solid into the fluid, $\tau=X-h\nu$ and $\alpha=1/2$. Assume the normalized far observable is $-F/c_k$ with $c_k=e^{i\pi/4}/\sqrt{8\pi k}$. An approximation $\widetilde U=e^{ikd\cdot x}+\sum_j a_j\Phi_k(x,y_j)$ has all poles $y_j$ strictly in $D$. Set $e=\widetilde U-U$, $f=e|_\Gamma=\widetilde U|_\Gamma$, $p=\partial_\nu e$, $\tilde q=\partial_\nu\widetilde U$. If the opposite error convention is used both $f,p$ change sign.

## 1. Certified physical wall pressure from two residual norms

Define
\[
 B(f)=\left\|\frac{\tau\cdot\nabla_\Gamma f+(\alpha-ikr)f}{\sqrt h}\right\|_2,\qquad
 C(f)=\int_\Gamma h(|\nabla_\Gamma f|^2-k^2|f|^2)\,ds.
\]
Then $\|\sqrt h\,p\|_2\le E=B+\sqrt{B^2+C}$. A convenient conservative version uses any upper bounds $B\le B_+$ and $C\le C_+$, for example $C_+=\int_\Gamma h|\nabla_\Gamma f|^2$. The pressure budget $P_D=\int_\Gamma h|\partial_\nu U|^2$ obeys
\[
 \bigl(\|\sqrt h\,\tilde q\|_2-E\bigr)_+^2
 \ \le P_D\le\
 \bigl(\|\sqrt h\,\tilde q\|_2+E\bigr)^2 .
\]

Indeed for $M e=X\cdot\nabla e-ikr e+\alpha e$ the vector
\[
 \mathcal F=2\Re(\overline{M e}\,\nabla e)+X(k^2|e|^2-|\nabla e|^2)
\]
has divergence $|e_r-ike|^2+|\nabla_{\text{sphere}} e|^2\ge0$ by the homogeneous Helmholtz equation. Its integrated outer flux tends to zero by the differentiated outgoing expansion: on a centered circle it equals the integral of $r(|e_r-ike|^2-|\nabla_{\rm sphere}e|^2)+2\alpha\Re(\bar e e_r)$, and each integral is $o(1)$. Thus $\int_\Gamma\mathcal F\cdot\nu\le0$. Splitting the normal and tangential derivatives gives
\[
 \int_\Gamma h|p|^2+
 2\Re\int_\Gamma\overline{\big(\tau\cdot\nabla_\Gamma f+(\alpha-ikr)f\big)}\,p
 \le C(f).
\]
Weighted Cauchy–Schwarz and the quadratic formula prove the claimed constant. This is the Morawetz–Ludwig multiplier appearing in the published star-combined analysis. [Spence, Chandler-Wilde, Graham and Smyshlyaev](https://www.personal.rdg.ac.uk/~sms03snc/SCWGS11Published.pdf)

## 2. A value-only far beam residual and a sharp single-incidence bound

For any unit $b$, write $I_b=e^{ikb\cdot x}$, $q_b=\partial_\nu U_b$ for the true reverse test pressure, and
\[
 A_b^2=\int_\Gamma\frac{1/4+k^2(r-X\cdot b)^2}{h}\,ds,\qquad
 J_b=\int_D (1-b\cdot X/r)\,dx=\int_\Gamma (b\cdot\nu)(X\cdot b-r)\,ds .
\]
Apply section 1 to the exact *scattered* field for $b$, whose trace is $-I_b$ and whose derivative is $q_b-ik(b\cdot\nu)I_b$. Expanding the boundary quadratic gives
\[
 Q_b^2-2\Re\int_\Gamma q_b\overline{(\alpha+ik(X\cdot b-r))I_b}\,ds
       +2k^2J_b\le0,\qquad Q_b=\|\sqrt h\,q_b\|_2 .
\]
The stated volume identity for $J_b\ge0$ follows from divergence in the bounded true solid (the center singularity of $X/r$ is integrable). Hence $Q_b\le A_b+\sqrt{A_b^2-2k^2J_b}\le2A_b$. Uniformly in $b$ one may use $A_b^2\le\int_\Gamma(1/4+4k^2r^2)/h\,ds$.

The bilinear exterior Green representation and reciprocity give
\[
 F_e(\omega)/c_k=\int_\Gamma f\,q_{-\omega}\,ds.
\]
For clarity, the representation is $F_e/c_k=\int_\Gamma(f\partial_\nu e^{-ik\omega\cdot x}-p e^{-ik\omega\cdot x})$. The two outgoing fields $e,s_{-\omega}$ have zero bilinear Green flux, and $s_{-\omega}=-e^{-ik\omega\cdot x}$ on the wall; substituting proves the formula. Thus for a beam summing the normalized observables at directions $\omega_m$ with coefficients $w_m e^{ik\omega_m\cdot p_0}$, $w_m\ge0$ and $\sum_m w_m=1$, the scalar complex error is at most
\[
 \|f/\sqrt h\|_2\sum_m w_m\,\big(A_{-\omega_m}+\sqrt{A_{-\omega_m}^2-2k^2J_{-\omega_m}}\big).
\]
One may alternatively integrate the known MFS residual and certified derivative interval directly on the exterior Green kernel. The normalized approximate far pattern is exactly $-\sum_j a_j e^{-ik\omega\cdot y_j}$ when $\Phi_k=(i/4)H_0^{(1)}(k|\cdot|)$.

For numerical use, interval enclosure of $B,C,\|\sqrt h\,\tilde q\|_2,\|f/\sqrt h\|_2,A_b,J_b$ on finitely many actual wall panels suffices. A rigorous panel upper bound can use the supremum of its squared residual times a certified arc length; pointwise collocation residuals alone provide no such bound. The constant $h$ must have a certified positive lower bound, supplied by the prescribed star center. Tangential derivatives and MFS conormals are evaluated from the actual analytic kernel, with $\partial_z H_0^{(1)}=-H_1^{(1)}$. No interior eigenvalue separation or conditioning assumption on the MFS coefficient solve enters the a posteriori test.

**What worked.** One exterior multiplier bounds the physical weighted conormal and the reciprocal illumination pressures with computable geometry constants. **Limit.** A star center with $h>0$ and uniform panel residual enclosures are needed. A good sampled fit by itself does not certify pressure or beam values.

## 3. A direct correction for the chosen beam and the pressure

For finite complex weights $a_m$ (including focusing phases), set $\Psi(x)=\sum_m a_m e^{-ik\omega_m\cdot x}$. By reciprocity the beam's unnormalized error divided by $c_k$ is exactly $\int_\Gamma f q_\Psi$, where $q_\Psi$ is the soft-wall conormal for the single known incident superposition $\Psi$. Keeping the vector in the completed square gives
\[
 \left\|\sqrt h\,q_\Psi-\frac{M\Psi}{\sqrt h}\right\|_2^2\le A_\Psi^2-J_\Psi,\qquad
 A_\Psi=\|M\Psi/\sqrt h\|_2,
\]
\[
 J_\Psi=\int_D (|\partial_r\Psi-ik\Psi|^2+
                |\nabla_{\rm sphere}\Psi|^2)
 =\int_\Gamma 2\Re(\overline{M\Psi}\,\partial_\nu\Psi)
             +h(k^2|\Psi|^2-|\nabla\Psi|^2)\,ds\ge0.
\]
Indeed insert $-\Psi|_\Gamma$ and $q_\Psi-\partial_\nu\Psi$ in the scattered-field flux identity. Its constant term is exactly the interior flux of the known incident $\Psi$, which equals $J_\Psi$ by the same divergence calculation. The multiplier's coefficient $r$ is Lipschitz at the center and a deleted-small-ball argument has vanishing interior flux there.

Thus the complex uncertainty disk for $\sum_m a_m F_e(\omega_m)/c_k$ is centered at the **computable bilinear correction** $\int_\Gamma f M\Psi/h$ and has radius at most $\|f/\sqrt h\|_2\sqrt{A_\Psi^2-J_\Psi}$. The sign is reversed for $-F_e/c_k$. Keeping beam interference in this calculation can be sharper than summing the individual direction errors.

Similarly write $M_\Gamma f=\tau\cdot\nabla_\Gamma f+(\alpha-ikr)f$. Section 1 gives the stronger Hilbert-space estimate
\[
 \left\|\sqrt h\,p+\frac{M_\Gamma f}{\sqrt h}\right\|_2
       \le\sqrt{B(f)^2+C(f)} .
\]
The true pressure therefore satisfies
\[
 \sqrt{P_D}\ \le\
 \left\|\sqrt h\,\tilde q+\frac{M_\Gamma f}{\sqrt h}\right\|_2+
 \sqrt{B(f)^2+C(f)} .
\]
There is the corresponding lower bound by the positive part of the difference. Both improvements retain a computed center instead of discarding its phase by a triangle inequality.

**What worked.** The same known finite Herglotz field enters both the reciprocal observable and the boundary flux, allowing destructive interference and an explicit residual correction. **Limit.** Numerical certification still requires enclosure of the continuous wall integrals.

## 4. An exact disk normalization check

For a disk centered at the star center, $h=R$, $z=kR$, and the Wronskian gives the complex Fourier coefficients of the exterior-increasing physical normal pressure
\[
 q_n=-\frac{2i}{\pi R}\frac{i^{|n|}e^{-in\theta_d}}{H^{(1)}_{|n|}(z)},\qquad
 P_D=\frac8\pi\sum_{n\in\mathbb Z}|H^{(1)}_{|n|}(z)|^{-2}.
\]
Consequently its on-center normalized far pattern is
\[
 -F(\omega)/c_k=-4i\sum_{n\in\mathbb Z}
       \frac{J_{|n|}(z)}{H^{(1)}_{|n|}(z)}e^{in(\theta_\omega-\theta_d)} .
\]
Translations multiply the far pattern by $e^{ik(d-\omega)\cdot c}$. Both expressions use ordinary complex Fourier coefficients rather than a double-counted cosine basis. For a complex beam sum insert the actual coefficients of its directions termwise. These give an independent benchmark without an MFS solve.

For certified truncation choose $N$ with $b=2N/z-1>1$ and $Y_N(z)<Y_{N-1}(z)<0$, checked by interval recurrence. Then $|Y_{n+1}|\ge b|Y_n|$ for $n\ge N$. The discarded pressure terms $|n|\ge N$ sum to at most $16/(\pi |Y_N|^2(1-b^{-2}))$. The normalized complex far tail is at most $8/(|Y_N|(1-b^{-1}))$ using $|J_n(z)|\le1$, multiplied by the sum of absolute beam weights if needed. The [disk interval experiment](check-collar-disk-ports.py) implements the elementary Bessel recurrences for a compact positive range.

**What worked.** The exact disk formula tests all constants, the radial pressure weight and the normalized far signs at once. **Limit.** Its rotational diagonalization is special to the disk.
