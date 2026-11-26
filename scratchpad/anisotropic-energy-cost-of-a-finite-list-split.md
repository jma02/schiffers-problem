# Scattered intensity near the incident intensity in every bounded chamber

Fix one prescribed plane wave \(p(x)=e^{ikd\cdot x}\), \(k>0\), in dimension \(n\ge2\). Write \(U=p+w\) for a sound-soft candidate's physical total field in its connected exterior \(E\). Let \(\omega_n\) be the volume of the unit ball, \(j=j_{n/2-1,1}\) the first positive Bessel zero of the indicated order, and \(v_k=\omega_n(j/k)^n\). For each bounded connected component \(C\) of \(\{U\ne0\}\) in \(E\), put
\[
 V=|C|,\qquad E_\tau(C)=\int_C (|w|^2-\tau)_+\,dx .
\]
For **every** \(0\le\tau<1\), \(E_\tau(C)>c_{n,\tau}v_k\) with an explicit positive constant independent of the chamber, obstacle and frequency. Thus one can count chambers using only scattered intensity above any chosen fraction of the incident intensity. The earlier mean-intensity estimate gave a positive charge for \(\tau<1/2\). At those thresholds a second argument below also increases the charge. [Earlier scattering-energy bound](scattered-energy-cost-of-a-finite-list-split.md)

## A lower bound up to unit incident intensity

Choose \(0<a<1-\sqrt{\tau}\), set \(\delta=(1-a)^2-\tau\), and take
\[
 c_{n,\tau}=\delta\min\!\left\{1,\,
        \frac{a^2 n^2}{2j^2(1+\sqrt{1+\tau})^2}\right\}.                 \tag{1}
\]
For instance \(a=(1-\sqrt{\tau})/2\) works at every allowed threshold. The proof also applies to a bounded connected discrepancy where \(U\in H^1_0(C)\). Its two real quadratures are independent Dirichlet eigenfunctions of energy \(k^2\). A dependence would continue to the connected exterior and contradict the traveling wave at infinity. Every real quadrature changes sign by orthogonality to the simple positive chamber ground state. Its two sign truncations give \(V\ge2v_k\) by Faber–Krahn. On a bounded nonzero component the zero-trace property follows by restricting the locally zero-extended physical field to that component in its Dirichlet energy space. [Chamber restrictions at irregular frontiers](one-chamber-nested-reduction.md) · [Faber–Krahn inequality](https://arxiv.org/abs/1306.0392)

Write \(G=\{x\in C:|U(x)|<a\}\) and \(g=|G|\). On \(G\), \(|w|\ge 1-|U|>1-a\). Extend \(|U|\) by zero off \(C\), using the Dirichlet trace. Every superlevel of height between zero and \(a\) has volume at least \(V-g\). The coarea formula and ordinary Euclidean isoperimetry give
\[
 a n\omega_n^{1/n}(V-g)^{(n-1)/n}
 \ \le\ \int_{G}|\nabla |U||\ \le\ g^{1/2}k\|U\|_{L^2(C)} .
                                                                    \tag{2}
\]
Here the first integral is over the interior of \(C\), since the zero extension has zero gradient almost everywhere outside. The last estimate uses the chamber energy identity \(\|\nabla U\|_2=k\|U\|_2\). It follows also that \(g>0\). [Isoperimetry for finite-perimeter sets](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n3-p06.pdf)

Let \(e=E_\tau(C)\). The unit incident amplitude gives both \(e>\delta g\) and \(\|U\|_2\le\sqrt V+\sqrt{\tau V+e}\). If \(e\ge V\), then \(e\ge2v_k\). If \(g\ge V/2\), then \(e>\delta v_k\). In the remaining case (2) gives
\[
 e>\frac{\delta a^2 n^2\omega_n^{2/n}}
        {2^{2(n-1)/n} k^2(1+\sqrt{1+\tau})^2}\,V^{1-2/n}.
\]
Inserting \(V\ge2v_k\) gives (1), including for \(n=2\) where the remaining volume power is zero. The estimate uses the volume occupied by a near-cancellation of the incident field. Large chamber amplitude enters (2) through its energy and is itself charged to \(e\).

## Directional energy and the two signs of a chamber mode

For \(1/n\le r<1\) define
\[
 L_n(r)=\left[n^n r
            \left(\frac{1-r}{n-1}\right)^{n-1}\right]^{-1/2}.
\]
This increases from one to infinity. For \(0\le\tau<1/2\) another valid, strictly larger charge than the previous \(1-2\tau\) is
\[
 E_\tau(C)>v_k\,h_n(\tau),\qquad
 h_n(\tau)=\min_{1/n\le r<1}
       (1+L_n(r))\left(\frac1{1+r}-\tau\right)>1-2\tau .           \tag{3}
\]
To include a stronger known chamber-volume lower bound \(V\ge s_0v_k\), \(s_0\ge2\), replace \(1+L_n(r)\) by \(\max\{s_0,1+L_n(r)\}\). The resulting minimum strictly exceeds \(s_0(1/2-\tau)\). Indeed the objective diverges at \(r=1\) and is strictly larger than the stated comparator everywhere else. [Third-eigenvalue chamber-volume bound](third-dirichlet-eigenvalue-finite-list.md)

Put \(r_U=\|\partial_d U\|_2^2/(k^2\|U\|_2^2)\) on \(C\). The four sign truncations of \(\Re U,\Im U\) split both squared norms in this quotient. Each nonzero truncation \(z\) has \(\|\nabla z\|_2^2=k^2\|z\|_2^2\), by testing the real eigenfunction equation with that truncation. Its own directional fraction \(t\) lies strictly between zero and one, since a nonzero \(H^1\) function of bounded support cannot be constant along a whole coordinate direction. If \(D_z\) is its open sign set, then
\[
 \frac{|D_z|}{v_k}\ \ge\
 \left[n^n t\left(\frac{1-t}{n-1}\right)^{n-1}\right]^{-1/2}.   \tag{4}
\]
Indeed stretch \(D_z\) by a factor \(\lambda\) along \(d\) and \(\lambda^{-1/(n-1)}\) in its orthogonal directions. The transformed test has the same squared norm and sign-set volume. Its Rayleigh quotient is \(k^2[t\lambda^{-2}+(1-t)\lambda^{2/(n-1)}]\). Minimizing over \(\lambda>0\) and applying Faber–Krahn to the transformed set gives (4). If \(r_U\ge1/n\), some sign piece has \(t\ge r_U\). Its opposite sign piece occupies another disjoint volume of at least \(v_k\). Thus \(V/v_k\ge1+L_n(r_U)\). For \(r_U<1/n\) one can take \(r=1/n\) in (3), using \(V\ge2v_k\).

For completeness the native radiation condition makes the following inequality strict:
\[
                      \|U-p\|_{L^2(C)}^2>\frac{V}{1+r_U}.            \tag{5}
\]
Set \(v=-i\partial_dU/k\). The real part of \(\int_C\overline U\,\partial_dU\) vanishes by integration by parts. The imaginary part vanishes by testing the eigenfunction with \((d\cdot x)U\). Hence \(U,v\) are orthogonal, and integration by parts with the zero trace gives \(\langle v,p\rangle=\langle U,p\rangle\) in the convention linear in the first argument. Projecting \(p\) onto their span bounds \(|\langle U,p\rangle|^2/\|U\|_2^2\) by \(Vr_U/(1+r_U)\).

Equality in this projection would give \(p=(b+c\partial_d)U\) on \(C\) for constants \(b,c\). The identity extends throughout the connected physical exterior. Taking real-space asymptotics yields \(b+ikc=1\), since \(w,\partial_d w\) tend uniformly to zero at infinity. Thus \((b+c\partial_d)w=0\). The far field of this outgoing wave is \((b+ikc\,d\cdot\omega)A(\omega)\), where \(A\) is the far field of \(w\). The multiplier is one at \(\omega=d\) and nonzero on a neighborhood. Analyticity would force \(A=0\) everywhere and exterior uniqueness would make \(w=0\), impossible for a nonempty soft solid under a plane wave. The projection bound is therefore strict. Taking the squared distance from \(p\) to the line spanned by \(U\) proves (5). Subtract \(\tau V\) to obtain (3).

In the plane at \(\tau=0\) the constant in (3) lies between **1.22882 and 1.22883**. With \(x=\sqrt{r/(1-r)}\), it is the minimum over \(x\ge1\) of
\[
                     \frac{(1+x)^2(1+x^2)}{2x(1+2x^2)} .
\]
The derivative has the sign of \(P(x)=2x^5-2x^4+x^3-5x^2+x-1\). Its shift \(P(1+y)=2y^5+8y^4+13y^3+6y^2-4y-4\) has one sign change, so there is just one positive critical shift. Substitution of the rationals \(1.60924587\) and \(1.60924588\) gives opposite signs. Bounding numerator and denominator separately at these increasing endpoints gives the quoted interval. These numbers bound the variational expression, without assuming that an actual physical chamber attains its infimum.

At \(\tau=1/2\) the infimum in (3) remains positive if \(n\ge3\). The term \(L_n(r)(1-r)/(2(1+r))\) tends to infinity as \(r\to1\) for \(n\ge4\). In dimension three it is \(1/(3\sqrt3\,\sqrt r(1+r))\), so the infimum of the full expression is exactly \(1/(6\sqrt3)\). In every dimension an independent estimate gives \(E_{1/2}(C)>V/72\), which also accounts for growth of the chamber volume. [Proof from a first-order residual](a-universal-half-intensity-gap-for-one-wave.md)

## Consequences for the full list and a proposed last pair

For \(0<\tau<1\) compute
\[
                 B_\tau(K)=\int_{E_K}(|w_K|^2-\tau)_+\,dx
\]
from the candidate's forward solution at the original incident wave. This integral is finite by outgoing decay. At \(\tau=0\), use the integral of \(|w_K|^2\) over the complement in \(E_K\) of the unbounded component of \(\{|w_K|<1\}\). That complement is bounded and contains every bounded nonzero chamber, since the unbounded sublevel component lies in the nonzero chamber reaching infinity. One may also use the energy in a reporting ball outside which \(|w_K|<1\).

Let \(q\) be any applicable dimensionless charge above, or the largest of them. A candidate with \(b>0\) bounded nonzero chambers has \(B_\tau(K)>b qv_k\). If \(B_\tau(K)\le qv_k\), every matching regular closed solid with connected exterior is contained in \(K\), since material outside \(K\) would require a bounded nonzero chamber in \(E_K\). In particular this excludes a proposed strictly larger endpoint. To conclude uniqueness for the full smooth list, let \(B_*\) be the maximum budget over its inclusion-minimal members or any certified upper bound for that maximum. A list of \(L\ge2\) requires
\[
                  B_*>qv_k\lceil\log_2 L\rceil .
\]
Indeed one inclusion-minimal member carries every bounded chamber on a longest binary comparison path. Thus \(B_*\le m qv_k\) gives \(L\le2^{m-1}\) for every positive integer \(m\), allowing arbitrary numbers of material components. These budgets depend on physical continuations of the single measured column. A budget for one proposed nonminimal candidate bounds its own chamber count. An arbitrary column can still admit budgets above the thresholds. [Proof of the path assertion](one-candidate-carries-a-finite-list-path.md) · [Containment from the unbounded chamber](one-chamber-nested-reduction.md)
