# How fast a matching incidence must approach the exceptional direction

Let \(W\) be one bounded connected sound-soft solid in \(\mathbb R^n\), \(n\ge2\), with one-sided \(C^2\) wall and connected exterior. Use one prescribed unit traveling plane. Compare the full complex column of \(W\) with those of all nonempty smooth strictly buried replacements \(K\Subset\operatorname{int}W\) having connected exterior. Let \(L'(k,d)\) be the number of these replacements that match. They may have several components and may cross one another. Write \(\lambda_j\) for the Dirichlet eigenvalues of the filled interior, counted with multiplicity.

Fix \(s\ge1\), \(j=3s\), and \(\mu=\lambda_j\). Call the count excessive when \(L'\ge1\) for \(s=1\), or \(L'>2^{s-2}\) for \(s\ge2\). There are constants \(C,\epsilon>0\) depending on \(W,s\) with the following property. If a count is excessive for \(0<k^2-\mu<\epsilon\), there must be an exceptional direction \(d_*\) at the fixed frequency \(k_0=\sqrt\mu\), and
\[
                      |d-d_*|^2\le C(k^2-\mu).                         \tag{1}
\]
Here and below distances between unit vectors are Euclidean. The direction \(d_*\) is unique if it exists. It is characterized by an entire real quadrature of the filled obstacle's total field at \((k_0,d_*)\). If \(\lambda_{j-1}=\lambda_j\), there are no excessive counts in a uniform interval above \(\mu\), including at \(d_*\). No simplicity at the *upper* end of the eigenspace is required. The earlier [inward-patch test](../inner-collar-mode-test-for-a-hidden-filling.md) gave an interval at each fixed nonexceptional incidence. Estimate (1) bounds the angular width of the entire unresolved set at each frequency. It also applies if only connected replacements are counted, using \(L'_{\rm conn}>s-1\) as the excessive count.

## The angular derivative cannot continue through the obstacle

Write \(U_d\) for the total field of \(W\) at \(k_0\). Suppose \(V=\Re(\alpha U_{d_*})\) extends to an entire Helmholtz field, with \(\alpha\ne0\). For any tangent vector \(v\ne0\) at \(d_*\) and any \(\beta\in\mathbb C\),
\[
       \Re\big(\alpha\,\partial_v U_{d_*}+\beta U_{d_*}\big)
                       \quad\text{has no entire extension}.             \tag{2}
\]
To see this, write \(d=d_*\) and \(k=k_0\). The entire field \(V\) is the standing plane \(\Re(\alpha e^{ikd\cdot x})\) plus a real Herglotz field with smooth angular density. An entire extension of the second field would likewise be
\[
       \Re\big((ik\alpha\,v\cdot x+\beta)e^{ikd\cdot x}\big)+H(x)
\]
with smooth Herglotz remainder. In fact the term left after subtracting the indicated incident field is entire and is the real part of an outgoing solution in the exterior. Expansion in spherical harmonics identifies its regular radial-wave coefficients with its smooth outgoing angular data. This is precisely the [entire-quadrature calculation](../entire-phase-glancing-test.md), now applied to an angular derivative of the scattered field.

Both entire functions vanish on the real wall. Choose \(e=v/|v|\) and a wall point whose normal has nonzero component along \(d\). The complex plane through this point in directions \(e,d\) meets the real wall in a local graph. The [complex curve argument for an entire standing plane](../unique-deficient-direction.md) gives an irreducible branch of \(V=0\) through a subarc of the graph, containing real points \(x_0+ye+t(y)d\), with \(x_0\perp e,d\), \(y\to+\infty\) and \(t(y)\to t_0\), where \(\Re(\alpha e^{ikt_0})=0\). The second entire field vanishes on that branch by analytic continuation. Along these points its term linear in \(y\), divided by \(y\), tends to \(k|v|\Re(i\alpha e^{ikt_0})\ne0\). The other terms are bounded. This proves (2). The branch argument uses the proper mapping theorem for a complex analytic curve and uniform decay of the smooth spherical transform in bounded complex tubes. [Demailly, Chapter II, Theorem 8.8](https://www.ime.usp.br/~cordaro/wp-content/uploads/2022/03/Jean-Pierre-Demailly-Complex-Analytic-and-Differential-Geometry-1.pdf#page=118)

There is also a consequence involving the far field alone. Use the normalization \(L_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}\) and let \(Jg(\theta)=\overline{g(-\theta)}\). At a fixed frequency having an exceptional direction, the quantity
\[
 D(d)=\min_{|z|=1}\big\|(I-J)(z F_d/L_n)\big\|_{L^2(S^{n-1})}
\]
is bounded above and below by positive multiples of \(|d-d_*|\) near that direction. More generally, let \(k\) vary as well in \(F\) and in \(L_n\). Near any exceptional pair \((k_0,d_*)\) the same measured minimum satisfies
\[
              D(k,d)\asymp |k-k_0|+|d-d_*|.                          \tag{4}
\]
The constants depend on the fixed obstacle and the exceptional pair. This tests the difference between one angular pattern and the conjugate of its antipodal pattern. No derivative of the measured data appears in the test.

To verify the frequency assertion, take a smooth parameter curve \((k,d,z)\) through a zero phase and suppose the derivative of the signed density defect vanishes at the center. Form the real entire field with incident part \(\Re(z e^{ikd\cdot x})\) and with Herglotz density given by the \(J\)-invariant projection of \(zF/(2L_n)\). Let \(V\) denote this field at the center. Both the value and first derivative of this family coincide in the exterior with the corresponding physical real quadrature. Indeed their difference after canceling the incident part has incoming and outgoing coefficients vanishing to first order, by the spherical coefficient criterion and the assumed vanishing derivative. For each fixed harmonic order on any sphere outside the wall its radial field is the linear combination of the incoming and outgoing Hankel factors with those coefficients. The factors are smooth in \(k>0\), so each harmonic coefficient of the differentiated difference is zero. Thus the equality of the derivatives extends through the connected exterior to the wall, where the differentiated physical quadrature has zero trace.

Writing a dot for differentiation, the entire derivative obeys
\[
            (-\Delta-k_0^2)\dot V=2k_0\dot k\,V .
\]
In the filled interior both \(V\) and \(\dot V\) have zero Dirichlet trace. Testing against its nonzero eigenfunction \(V\) gives \(2k_0\dot k\int_W V^2=0\). Hence \(\dot k=0\). At fixed frequency a nonzero incidence tangent would give exactly the entire extension excluded in (2). Finally a pure nonzero phase derivative gives a nonzero anti-invariant density since \(F_{d_*}\ne0\). The full derivative in frequency, incidence and phase is therefore injective. Taylor expansion and its positive least singular value give the local lower bound in the joint parameters. Compactness in phase handles the two opposite zero phases and every phase away from them. Holding a zero phase fixed gives the upper bound in (4).

## Finite tests near a threshold

The radiation defect (4) itself can be tested with finitely many pairs of opposite **receiving** directions. The incident plane still stays fixed for each measurement. At a zero take the derivative of the signed defect before minimizing over phase. Its image has real dimension \(n+1\). Point evaluations of real and imaginary parts separate this finite-dimensional space of continuous angular functions. Hence at most \(n+1\) antipodal receiver pairs suffice to retain its full derivative rank. At least one of the retained values of \(F\) is nonzero, by the pure phase derivative. That value leaves only the two opposite zero phases at the center. With the maximum over these receivers in place of the angular \(L^2\) norm, the same joint lower and upper estimates follow.

In fact one finite collection works for every incidence on any compact positive frequency interval of a **fixed known reference**. Each exceptional frequency is an interior Dirichlet frequency, and each has at most one exceptional direction, so there are finitely many exceptional pairs on this parameter set. Select the preceding receivers at their zero phases. Off neighborhoods of these zeros, the product of the frequency interval, incident sphere and phase circle is compact, and at each parameter a receiving angle detects a nonzero signed defect. A finite subcover gives the remaining receivers. The maximum over the combined array and the full angular norm are comparable there, since both are continuous and positive; near each zero both are comparable to distance in the joint parameters. Minimizing both sides in phase preserves comparability on the entire parameter set. This characterizes a symmetry of one column for the specified reference family. The finite-list theorem for an unknown obstacle still uses the full angular pattern.

Put \(E=\ker(-\Delta_W^D-\mu)\), and let \(\mu_+\) be the next distinct eigenvalue. At \(k_0,d_*\) choose finitely many wall points that detect every linear relation between the conormals of the following real fields:

* the filled eigenfunctions in \(E\),
* the two quadratures of \(U_{d_*}\),
* \(\Re(\alpha\,\partial_v U_{d_*})\) for the tangent space at \(d_*\).

Indeed these traces span a finite-dimensional space of continuous functions. Point evaluations on the dense set where \(\partial_\nu U_{d_*}\ne0\) separate this space, so finitely many suffice. If one chosen point lacks an analytic wall germ, a strict match is impossible for all nearby parameters. A buried field would extend across that point, and one quadrature would have nonzero gradient there, forcing the wall graph to be analytic.

Otherwise, use small inward balls at the selected points, and two opposite-sign balls on the same analytic patch, as in the [inward-patch construction](../inner-collar-mode-test-for-a-hidden-filling.md). Write \(T\) for their union. A fixed rotation gives the physical templates \(a,b,|a|\) there with \(a\) of fixed nonzero sign on each ball. The signs persist and every matching buried solid leaves these same balls free. The local continuations, as functions with values in \(L^2(T)\), are differentiable in \(d\) and locally Lipschitz in \(k\). One justification is to lift to \(e^{kz}U\), harmonic on the same analytic boundary chart for all \(k\). Analytic Dirichlet estimates bound the continuation to a smaller two-sided chart by the exterior local norm of the lift. They apply also to differences and angular difference quotients of the lifts. The exterior solution operator depends smoothly on the positive real wavenumber and incident direction by local inversion of the outgoing boundary problem. [Morrey and Nirenberg](https://doi.org/10.1002/cpa.3160100204)

Consider the finite-dimensional real operator into \(L^2(T)\)
\[
 M(k,d)(\phi,h)=\phi|_T-h_1a-h_2b-h_3|a|,
       \qquad (\phi,h)\in E\oplus\mathbb R^3 .
\]
Use the full \(L^2(W)\) norm on \(E\) and the Euclidean norm on coefficients. Its kernel at the center is a line. To check this, equality on opposite-sign balls in the same chart gives two Helmholtz identities there, so \(h_3=0\) by subtraction. Equalities on the other balls give agreement of conormals at all chosen wall points. Hence they give agreement on the *whole* wall by the selection of the rows. Gluing inside and outside gives an entire real quadrature. Its coefficients form a line by the [entire-phase rank bound](../unique-deficient-direction.md), and its restriction to \(W\) determines the eigenfunction. Conversely the exceptional phase supplies a kernel vector.

Let \(w_*\) span this kernel and have unit length. For \(v\ne0\), \((\partial_v M)w_*\notin\operatorname{ran} M(k_0,d_*)\). Otherwise the same opposite-sign argument removes the absolute-value coefficient in its proposed preimage, since the differentiated field is Helmholtz across that chart and the original coefficient of \(|a|\) was zero. The wall evaluations, now including the first derivatives, would glue an interior eigenfunction to \(\Re(c\alpha\partial_vU_{d_*}+\beta U_{d_*})\) for some real \(c\ne0\) and complex \(\beta\). This contradicts (2).

It follows that there are \(c,C_1>0\) such that locally
\[
        \sigma_{\min}(M(k,d))\ge c|d-d_*|-C_1|k-k_0|.                 \tag{3}
\]
Indeed at fixed \(k_0\) any violating sequence would have unit minimizing vectors converging, up to sign, to \(w_*\). Their perpendicular components are \(O(|d-d_*|)\) by the singular gap on \(w_*^\perp\). Project the output onto the orthogonal complement of the center range, divide by \(|d-d_*|\), and pass to a limiting unit tangent. Its derivative applied to \(w_*\) would belong to the center range. The Lipschitz estimate in \(k\) then gives (3).

Finally, an excessive count gives a \(j\)-dimensional trial space with Rayleigh quotient at most \(t=k^2\), whose traces on \(T\) belong to \(\operatorname{span}\{a,b,|a|\}\). For \(j=3\) the three trials are the buried field's two real phases in the shell and the absolute value of its first phase, extended by zero. For larger \(j\) add the triples from the separating tree. The extra triples vanish on \(T\) because the wall strips are accessible in the collective exterior of the buried solids. The [trial-space proof](../inner-collar-mode-test-for-a-hidden-filling.md) also gives the stated connected-sublist variant. Impose orthogonality to the fewer than \(j\) filled modes strictly below \(\mu\). For \(t<\mu_+\) a resulting nonzero trial can be normalized to \(\phi+u\), with \(\phi\in E\), \(\|\phi\|_2=1\), and \(u\) orthogonal to the modes at and below \(\mu\). The energy inequality gives
\[
                (\mu_+-t)\|u\|_2^2\le t-\mu .
\]
Choosing the trial's trace coefficients as \(h\) gives \(\sigma_{\min}(M(k,d))\le\sqrt{(t-\mu)/(\mu_+-t)}\), since \(\|(\phi,h)\|\ge1\). Combining with (3) proves (1) near the exceptional direction. Away from it the previous strict threshold test applies on a finite cover of the complementary compact set. When there is no exceptional direction, or at least two independent threshold modes are forced, that same test gives the full uniform interval.

This narrows the possible directions for an exact buried match even with repeated upper modes or several strict fillings. It still allows the prescribed direction to equal \(d_*\), and it gives no contradiction for arbitrary frequencies or the transverse-wall alternative.
