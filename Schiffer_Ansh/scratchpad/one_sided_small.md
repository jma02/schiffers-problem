# A one-sided size condition for one sound-soft incident wave

**Proposition.** Let \(N=3\). Suppose \(D\) is an admissible sound-soft obstacle and \(\overline D\subseteq\overline B(c,1/(200k))\). Its full complex far field for any one incident plane wave of wavenumber \(k\) determines \(D\) among **all** admissible sound-soft obstacles. The radius restriction applies only to the true obstacle. The center can be unknown.

We prove a sufficient numerical constant. We make no optimality or priority claim. The final step uses the classical common-enclosure uniqueness theorem in the attached setup, also proved by [Colton and Sleeman](https://doi.org/10.1093/imamat/31.3.253).

## 1. A direct estimate uniform in the obstacle shape

Translate and rescale coordinates and remove the constant phase, so \(k=1\), \(c=0\), \(u^i=e^{ix\cdot d}\), and \(D\subset B_a\) with \(a\le1/200\). Set \(w=u^s\) outside \(D\) and \(w=-u^i\) inside. The matched Dirichlet traces make \(w\in H^1(B_1)\).

Let \(T\) be the Dirichlet-to-Neumann map for outgoing Helmholtz solutions outside \(B_1\), taking the derivative in the increasing radial direction. For the trace of \(v\) on the unit sphere,

\[
-\operatorname{Re}\langle Tv,v\rangle\ \ge\ \int_{\partial B_1}|v|^2.
\tag{1}
\]

For completeness, on an angular harmonic of degree \(\ell\) the multiplier of \(T\) is \(h_\ell^{(1)\prime}(1)/h_\ell^{(1)}(1)\). Write \(p(r)=|r h_\ell^{(1)}(r)|^2\). The finite half-integer Hankel formula makes \(p(r)=\sum_{j=0}^\ell b_j r^{-2j}\) with \(b_0=1\). Indeed, up to a unit constant, \(r e^{-ir}h_\ell^{(1)}(r)\) is a polynomial in \(i/r\) with real coefficients and constant term one. To verify positivity, put \(L=\ell(\ell+1)\). The radial ODE gives \(p'''+4(1-L/r^2)p'+4Lp/r^3=0\), so

\[
b_{j+1}=\frac{(2j+1)(L-j(j+1))}{2(j+1)}b_j\qquad(0\le j<\ell).
\]

Thus \(p'\le0\), and \(\operatorname{Re}(h_\ell'/h_\ell)=p'/(2p)-1/r\le-1/r\). Spherical harmonic orthogonality gives (1), first for finite sums and then for \(H^{1/2}\) traces by continuity. The explicit Hankel formula is available in [NIST DLMF, §10.49](https://dlmf.nist.gov/10.49).

On \(H^1(B_1)\) use the sesquilinear form

\[
A(v,\phi)=\int_{B_1}(\nabla v\cdot\nabla\bar\phi-v\bar\phi)
             -\langle Tv,\phi\rangle .
\]

Write \(P=\|\nabla v\|_2^2\), \(M=\|v\|_2^2\), and \(S=\|v\|_{L^2(\partial B_1)}^2\). Integrating \(\operatorname{div}(x|v|^2)\) gives \(3M\le S+2\sqrt{PM}\le S+P+M\), hence \(2M\le S+P\). By (1),

\[
\operatorname{Re} A(v,v)\ge P+S-M\ge (P+S)/2\ge (P+M)/3.
\tag{2}
\]

Take \(\chi=1\) in \(B_a\), linearly decreasing radially to 0 at \(2a\), and zero outside \(B_{2a}\). Set \(b=-\chi u^i\). The reality of \(\chi\) and the unit modulus of \(u^i\) give \(|\nabla b|^2=|\nabla\chi|^2+\chi^2\). Consequently

\[
\|b\|_{H^1(B_1)}^2\le (a^{-2}+2)|B_{2a}|=\frac{32\pi}{3}(a+2a^3).
\tag{3}
\]

For every \(\phi\in H^1(B_1)\) zero a.e. in \(D\), integration of the exterior equation gives \(A(w,\phi)=0\). Here \(\phi\) has zero trace on \(\partial D\), and on \(\partial B_1\) the outgoing derivative is \(Tw\). In particular \(z=w-b\) is an admissible test. Equation (2), \(A(z,z)=-A(b,z)\), the zero outer trace of \(b\), and Cauchy–Schwarz yield \(\|z\|_{H^1}\le3\|b\|_{H^1}\). Thus

\[
\|w\|_{H^1(B_1)}\le4\|b\|_{H^1(B_1)}.
\tag{4}
\]

To pass to the distant field, take a radial Lipschitz function \(\eta=0\) for \(r\le1/2\), increasing with slope 2 to 1 at \(r=1\), and equal to 1 thereafter. The outgoing field \(\eta w\) satisfies \((\Delta+1)(\eta w)=2\nabla\eta\cdot\nabla w+w\Delta\eta\) distributionally, supported in \(\{1/2\le r\le1\}\). For \(|x|\ge2\) represent the field with \(\Phi(x,y)=e^{i|x-y|}/(4\pi|x-y|)\) and integrate the \(\Delta\eta\) term by parts. Up to the common sign fixed by the Green convention, the integrand becomes \(\nabla\eta\cdot(\Phi\nabla w-w\nabla_y\Phi)\). This identity also follows by approximating the cutoff by smooth functions. Throughout the integration \(|x-y|\ge1\), \(|\Phi|\le1/(4\pi)\), and \(|\nabla_y\Phi|\le\sqrt2/(4\pi)\). Cauchy–Schwarz, \(|B_1|=4\pi/3\) and \(|\nabla\eta|\le2\) give

\[
|w(x)|\le\frac{2\sqrt{3|B_1|}}{4\pi}\|w\|_{H^1(B_1)}
=\frac{1}{\sqrt{\pi}}\|w\|_{H^1(B_1)}.
\]

Combining with (3)–(4) gives

\[
\sup_{|x|\ge2}|u^s(x)|^2
\le\frac{512}{3}(a+2a^3)\le \frac{512}{3}\left(\frac1{200}+\frac2{200^3}\right)<0.854.
\tag{5}
\]

In particular the total field has no zeros in \(|x|\ge2\), since \(|u^i|=1\).

## 2. Enclosing an unrestricted competitor

Suppose \(D'\) has equal far-field data and \(p\in\overline{D'}\) maximizes \(|p|\). If \(|p|\ge2\), the open radial ray starting beyond \(p\) lies in the unbounded common exterior of \(D\) and \(D'\). Rellich's lemma and unique continuation give equality of the two total fields there. As the ray approaches \(p\), the \(D'\) field tends to zero by its Dirichlet condition, and the \(D\) field is continuous at \(p\). This contradicts (5). Thus both obstacles lie in \(B_2\) in scaled coordinates. Its first Dirichlet eigenvalue is \((\pi/2)^2>1\); common-enclosure sound-soft uniqueness now gives \(D=D'\).

**What worked.** A uniform estimate on the distant field supplied a common enclosure that was initially known only for the true obstacle. The volume cutoff avoids any surface-area, curvature or component-count assumption on \(D\).

**Where it stops.** The last implication uses a zero boundary value. For Neumann data the incident normal derivative can vanish, even far away. The small-radius bound in (5) also does not exclude nodes for arbitrary \(ka\). The \(1/200\) is a conservative explicit constant in dimension three. This argument does not prove uniqueness for unrestricted sizes.

## 3. Qualitative extension to every dimension \(N\ge2\)

**Proposition.** For every \(N\ge2\) there exists \(\epsilon_N>0\) such that every sound-soft \(D\subset B(c,\epsilon_N/k)\) is identified by a single incident plane wave among all admissible sound-soft obstacles, uniformly in the direction of incidence.

Scale again to \(k=1,c=0\). Keep the Helmholtz form \(A\) on \(B_1\) and let \(V_D=\{v\in H^1(B_1):v=0\text{ a.e. in }D\}\). For \(\epsilon\) small there is a uniform estimate

\[
\|v\|_{H^1(B_1)}\le C_N
\sup_{\phi\in V_D,\ \|\phi\|_{H^1}=1}|A(v,\phi)|,
\qquad v\in V_D,\quad D\subset B_\epsilon.
\tag{6}
\]

To prove it, the real parts of the exterior DtN multipliers on the unit sphere are bounded above by a finite constant \(K_N\). In fact the degree-\(\ell\) multiplier equals \(-\alpha+{H_{\ell+\alpha}^{(1)}}'(1)/H_{\ell+\alpha}^{(1)}(1)\), where \(\alpha=(N-2)/2\). Hankel recurrence and fixed-argument large-order asymptotics give \(-(\ell+N-2)+O(1/\ell)\): use \(H_\nu'=H_{\nu-1}-(\nu/r)H_\nu\) at \(r=1\) and \(H_{\nu-1}/H_\nu=O(1/\nu)\). Hence

\[
\operatorname{Re}A(v,v)\ge \|\nabla v\|_2^2-\|v\|_2^2
 -\max(K_N,0)\|v\|_{L^2(\partial B_1)}^2.
\tag{7}
\]

The same multipliers grow at most linearly in \(\ell\), which gives boundedness \(T:H^{1/2}\to H^{-1/2}\). See [NIST DLMF, §10.19](https://dlmf.nist.gov/10.19) and [NIST DLMF, §10.6](https://dlmf.nist.gov/10.6).

If (6) failed for every small radius and uniform constant, there would be \(D_j\subset B_{a_j}\), \(a_j\downarrow0\), and \(v_j\in V_{D_j}\) with unit \(H^1\) norm and residual supremum tending to zero. Take a weakly convergent subsequence in \(H^1\), strongly convergent in \(L^2(B_1)\) and \(L^2(\partial B_1)\) by compactness of the trace to \(L^2\). For smooth tests on the closed ball vanishing near \(0\), the limit \(v\) satisfies \(A(v,\phi)=0\). These tests are dense in \(H^1(B_1)\), because a point has zero \(H^1\) capacity for \(N\ge2\). Explicit cutoffs equal to 1 on \(B_a\) have \(H^1\) norm tending to zero. For \(N>2\) use the linear cutoff on \(B_{2a}\) above. For \(N=2\) let the cutoff drop affinely in \(\log r\) between \(a\) and \(\sqrt a\), giving squared gradient norm \(4\pi/|\log a|\). Multiplying these cutoffs by any fixed smooth test also gives vanishing \(H^1\) norm.

Thus \(A(v,\phi)=0\) for every test. Gluing the outgoing solution with trace \(v\) outside \(B_1\) gives an entire outgoing homogeneous solution, which vanishes by Rellich's lemma. The strong volume and boundary \(L^2\) limits are therefore zero. Taking \(v_j\) as its own residual test and using (7) gives \(\|\nabla v_j\|_2\to0\), contradicting the normalization. This proves (6).

Use the same cutoffs for \(b=-\chi u^i\). Their \(H^1\) norms tend to zero uniformly in \(d\), since \(|u^i|=|\nabla u^i|=1\). Apply (6) to \(w-b\), whose residual equals \(-A(b,\cdot)\), and deduce \(\|w\|_{H^1(B_1)}=o(1)\) uniformly in shape and incidence. The cutoff Green formula in part 1 applies in every dimension: the outgoing fundamental solution and its first derivative are uniformly bounded for separation \(\ge1\) by their smoothness and large-radius asymptotics. Therefore \(\sup_{|x|\ge2}|u^s(x)|=o(1)\). Choosing \(\epsilon_N\) small makes this strictly less than 1.

Every rival is now enclosed in \(B_2\) by the outermost-point argument. In any dimension \(N\ge2\), the ball \(B_2\) lies in the cube \((-2,2)^N\), whose first Dirichlet eigenvalue is \(N\pi^2/16>1\). Domain monotonicity and the sound-soft discrepancy argument from the setup imply uniqueness.

**What worked.** Shrinking obstacles cost vanishing cutoff energy even in the planar case, using a logarithmic cutoff. The limiting outgoing equation is posed on all space. **Limitation.** This compactness argument gives no numerical radius outside the explicit three-dimensional calculation.
