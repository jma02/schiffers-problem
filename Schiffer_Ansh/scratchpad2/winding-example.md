# An asymmetric soft obstacle with no contained rival above its eighth eigenvalue

Fix \(k=129/20\). For **every single prescribed incident direction**, one plane wave and its full complex far field distinguish the following explicit smooth convex planar obstacle from every properly contained sound-soft rival. Rivals can have any finite number of \(C^2\) components and can touch the outer wall. With \(\epsilon=10^{-10}\), the outer wall in polar coordinates is
\[
 \rho(\theta)^3=1+\epsilon(3+\cos 2\theta+\cos 3\theta+\sin 3\theta).
 \tag{1}
\]
The obstacle has no nontrivial Euclidean symmetry and its third Dirichlet eigenvalue is simple. Its ordered Dirichlet spectrum satisfies
\(\lambda_8(D)<k^2<\lambda_9(D)\). The proof certifies fourteen cyclically alternating signs of a single real projection of the normal derivative of the *actual* total field; the disk is used as an explicitly controlled comparison solution. Scaling the example realizes any prescribed positive frequency.

The same exclusion and spectral bounds hold for every \(C^2\) polar graph in the class
\[
              1\le \rho\le1+2\epsilon,\qquad |\rho'|\le3\epsilon .
 \tag{2}
\]
The derivative bound controls the normal and the boundary residual. It requires no upper bound on curvature. In (1) the parenthesized factor lies between \(0\) and \(6\), its first derivative has modulus below \(7\), and its second derivative below \(17\). These bounds give (2) and \(|\rho''|<7\epsilon\), hence \(\rho^2+2(\rho')^2-\rho\rho''>0\). The centroid of the filled domain is the origin because the first Fourier coefficient of \(\rho^3\) vanishes. Thus any isometry must fix the origin. The nonzero second and third harmonics rule out any nonidentity rotation. A reflection axis of angle \(\alpha\) would require \(2\alpha\in\pi\mathbb Z\) and \(3\alpha-\pi/4\in\pi\mathbb Z\), which are incompatible.

## Experiment 1. Find and certify fourteen sign intervals for the disk

For the unit disk and incidence \(d=(1,0)\), the exact outgoing Dirichlet solution is
\[
 U_0=e^{ikr\cos\theta}
    -\sum_{n\ge0}e_n i^n\frac{J_n(k)}{H_n^{(1)}(k)}
                         H_n^{(1)}(kr)\cos(n\theta),
 \qquad e_0=1,\quad e_n=2\quad(n>0).
\]
Its boundary derivative is \((-2i/\pi)S(\theta)\), where
\(S=\sum_{n\ge0}e_n i^n\cos(n\theta)/H_n^{(1)}(k)\), by the Bessel Wronskian. The following values of \(\Re(e^{47\pi i/90}S)\) have certified absolute lower bound \(0.13\). The display rounds to three decimals; the program compares the rigorously enclosed values to \(0.13\) before rounding.

| \(\theta/(\pi/240)\) | 0 | 27 | 55 | 84 | 113 | 146 | 189 | 240 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| projection | −0.136 | 0.246 | −0.694 | 1.887 | −4.518 | 9.289 | −16.379 | 0.495 |

Reflection of the **disk comparison field** supplies the other six sample angles and thus fourteen alternations on its full circle. No reflection of \(D\) is used. For any other incident direction rotate all sample angles by its argument; every estimate below is uniform in that rotation. The relevant projection on the physical conormal is \(w\mapsto\Re(i e^{47\pi i/90}w)\), of real operator norm one.

The [Arb verifier](winding_example_check.py) uses rational \(129/20\) and 160-bit ball arithmetic. It sums modes \(n<30\) and proves \(Y_{30}(k)<Y_{29}(k)<0\). For \(n\ge30\) the recurrence \(Y_{n+1}=2nY_n/k-Y_{n-1}\) gives \(|Y_{n+1}|\ge8|Y_n|\), so the omitted absolute tail is at most \(16/(7|Y_{30}|)<10^{-14}\).

**What worked.** A frequency scan suggested a projection with seven reversals on a half-circle; the final proof uses only the eight certified samples at one rational frequency. **What remains.** The full set of sample directions and the exact maximum conormal multiplicity are unnecessary for this exclusion.

## Experiment 2. Transfer signs with an explicit wall error

Here are bounds on the disk comparison in \(1\le r\le1.01\), for every incident direction:
\[
  |U_0|<69,\quad |U_{0,r}|<800,\quad |U_{0,r\theta}|<3000,
             \quad |U_{0,\theta\theta}|<1200,\quad |U_{0,rr}|<6000. \tag{3}
\]
For details, Sonine's formula gives \(|J_n(k)|\le s^n/n!\) with \(s=k/2<3.5\). The modulus \(|H_n^{(1)}(x)|\) decreases with \(x>0\) at fixed \(n\ge0\), and increases in \(n\) at fixed \(x\), by the positive integrand in Nicholson's formula. Consequently the absolute \(n\)-th scattered radial coefficient is bounded by \(|J_n(k)|\) after dropping \(e_n\); its first \(r\)-derivative for \(n\ge1\) is bounded by \((k+n)|J_n(k)|\) by the derivative recurrence. For \(n=0\) it is bounded by \(2k|J_0(k)|\), since the verifier proves \(|H_1(k)|<2|H_0(k)|\). Use \(e^s<34\) and the absolute exponential-series moments \(e^s,se^s,(s+s^2)e^s\). In particular the scattered radial derivative has bound \(2k+2(k+s)e^s\), its mixed derivative has bound \(2(s+s^2+ks)e^s\), and its two angular derivatives have bound \(2(s+s^2)e^s\). The incident derivatives have respective bounds \(k,k(1+kr),kr+(kr)^2\). The radial second-derivative bound follows from the polar Helmholtz equation. [Sonine's integral](https://dlmf.nist.gov/10.9.E4) · [Nicholson's formula](https://dlmf.nist.gov/10.9.E30)

Write \(U_D=U_0+w\) in the exterior of \(D\). This is valid directly since \(D\) contains the unit disk. The outgoing correction \(w\) has trace \(g=-U_0(\rho(\theta),\theta)\) on \(\Gamma=\partial D\). Since \(U_0=U_{0,\theta}=0\) on \(r=1\), integration of (3) and (2) give
\[
   |g|\le1600\epsilon,\qquad
   |g_\theta|\le2\epsilon(3000)+3\epsilon(800)=8400\epsilon.
\]
Arclength differentiation introduces a factor at most one, and \(|\Gamma|<7\).

For clarity the exterior Dirichlet-to-Neumann bound used here is
\[
       \|\partial_\nu w\|_2\le10\|\partial_\tau g\|_2+58\|g\|_2
                            <500000\epsilon.                         \tag{4}
\]
All norms use arclength. The boundary meets \(x\cdot\nu\ge\beta=1/2,\ |x|\le R=2\). With \(M=x\cdot\nabla+1/2-ik|x|\), the flux
\(2\Re(\overline{Mw}\nabla w)+x(k^2|w|^2-|\nabla w|^2)\)
has nonnegative divergence \(|\partial_rw-ikw|^2+|\nabla_{\rm tan}w|^2\) and vanishing integrated limit on large circles by the outgoing asymptotic. Thus at the obstacle with normal pointing into its exterior the integrated flux is nonpositive. Writing \(P=\|\partial_\nu w\|_2\), \(G=\|g\|_2\), \(T=\|g_\tau\|_2\) gives \(\beta P^2\le R T^2+2(RT+(1/2+kR)G)P\), so
\[
        P\le(2R/\beta+\sqrt{R/\beta})T+2(1/2+kR)G/\beta.
\]
This proves (4). [Direct multiplier calculation](../scratchpad/winding-error.md)

At matching polar angles the disk comparison's derivative on the deformed wall differs from \(U_{0,r}(1,\theta)\) by less than \(13000\epsilon\). In fact
\[
 \partial_\nu U_0(\rho,\theta)
       =\frac{U_{0,r}(\rho,\theta)-\rho' U_{0,\theta}(\rho,\theta)/\rho^2}
                     {\sqrt{1+(\rho'/\rho)^2}} .
\]
The radial change is at most \(12000\epsilon\); the remaining contributions are bounded by \(800(3\epsilon)^2/2+3\epsilon(6000\epsilon)\). On each angular arc of half-width \(10^{-5}\) about a certified disk sample, the projected derivative changes by at most \(0.03\) by (3). Therefore the projected \(\partial_\nu U_0\) has the assigned sign with margin
\[
               (2/\pi)(0.13)-0.03-13000\epsilon>0.05 .
\]
Each arc on the actual wall has length at least \(2\cdot10^{-5}\). If its exact projected conormal had no point of the assigned strict sign, the \(L^2\) error on this arc alone would be at least \(0.05\sqrt{2\cdot10^{-5}}>500000\epsilon\), contrary to (4). These fourteen disjoint arcs are cyclically ordered, so one real quadrature has at least fourteen sign-changing conormal zeros on the physical wall. The [finite conormal test](winding-test.md) applies with \(p=7\).

**What worked.** The argument tolerates an \(L^2\) conormal error. It transfers the signs to a class with no common reflection or rotational symmetry. **What remains.** The chosen perturbation bound is conservative. No large-deformation or nonnested comparison follows from this error estimate.

## Experiment 3. Locate the measured frequency in the host spectrum

The verifier bounds \(J_0(4)<0<J_0(6)\); since \(J_0(0)=1\), the disk has two radial order-zero eigenvalues below \(6^2\). It verifies \(J_1(4)<0,\ J_2(6)<0,\ J_3(k)<0\). All three are positive at sufficiently small positive arguments, giving two independent modes (sine and cosine) below \(k^2\) at each of the three orders. Hence the unit disk has at least eight eigenvalues strictly below \(k^2\). Every host (2) contains this disk, so \(\lambda_8(D)<k^2\).

Conversely \(D\) lies in the square \([-(1+2\epsilon),1+2\epsilon]^2\). Its ninth eigenvalue is \(17\pi^2/[4(1+2\epsilon)^2]\): exactly eight positive integer pairs have \(i^2+j^2<17\). This number is greater than \(k^2=(129/20)^2\). Therefore
\[
                   \lambda_8(D)<k^2<\lambda_9(D).
\]
Every proper buried equal-data candidate would force \(\lambda_9(D)<k^2\) by the measured fourteen-sign test. This excludes all such candidates at the specified frequency and requires no prior on their sizes, shapes or numbers of components.

There is also an independent area contradiction once the signs are known. The eight forced sign domains would require \(|D|>8\pi j_{0,1}^2/k^2\), while \(|D|\le\pi(1+2\epsilon)^2\) and \(j_{0,1}>2.3\). For the latter elementary bound \(J_1(t)\ge(t/2)(1-t^2/8)>0\) for \(0<t\le2.3\) by its alternating series. Thus \(J_0\) decreases up to \(2.3\), where the verifier finds it still positive.

**What worked.** A square and eight elementary disk modes locate \(k^2\) between adjacent host eigenvalues without computing the spectrum of (1). **What remains.** The result rules out contained rivals. Rival obstacles protruding outside \(D\) are outside the scope of the conormal test proved here.

## Experiment 4. Verify that the third eigenvalue in (1) is simple

This step verifies simplicity for the explicit asymmetric shape. The exclusion in Experiment 3 does not need it. Write \(f=3+\cos2\theta+\cos3\theta+\sin3\theta,\ h=f/3\). Under the radial map from the unit disk, \(r\mapsto r\rho(\theta)\), the energy and mass forms are
\[
 a_\epsilon(u,u)=\int \bigl[|u_r|^2+|u_\theta/r-bu_r|^2\bigr]\,r\,dr\,d\theta,
 \qquad m_\epsilon(u,u)=\int \rho^2 |u|^2\,r\,dr\,d\theta,\qquad
 b=\rho'/\rho=\epsilon h'/(1+\epsilon f).
\]
The map is bi-Lipschitz, which suffices for the change of variables. Let \(\|\cdot\|_a\) be the unperturbed energy norm. Write \(a_1,m_1\) for the linear coefficients, obtained by inserting \(b=\epsilon h'+O(\epsilon^2)\) and \(\rho^2=1+2\epsilon h+O(\epsilon^2)\). Since \(|f|<6,|f'|<7\), we have
\[
\begin{split}
 |a_\epsilon-a_0|&\le 7\epsilon,\qquad
 |a_\epsilon-a_0-\epsilon a_1|\le 37\epsilon^2
                  &&\text{in the energy operator norm},\\
 |m_\epsilon-m_0|&\le5\epsilon,\qquad
 |m_\epsilon-m_0-\epsilon m_1|\le4\epsilon^2
                  &&\text{in the }L^2\text{ operator norm}.
\end{split}
\]
For the energy estimates, \(|b|<3\epsilon,\ |b-\epsilon h'|<14\epsilon^2\). For the mass remainder, the absolute second Taylor coefficient of \((1+t)^{2/3}\) for \(t\ge0\) is at most \(1/9\).

Let \(E=\operatorname{span}(e_c,e_s)\) be the first angular-order-one disk doublet, with cosine and sine modes of unit \(L^2\) norm, of eigenvalue \(\lambda\). Disk-in-square comparison and the Bessel signs give \(4<\lambda_1(B)<9,\ 12<\lambda=\lambda_2(B)=\lambda_3(B)<16,\ \lambda_4(B)>19\). Indeed \(J_0(3)<0\), and the two first-order angular modes lie below 16. Suppose \(\lambda_2(D)=\lambda_3(D)=\mu\). Disk and square inclusions give \(12<\mu<16\) and \(0\le\lambda-\mu\le4\lambda\epsilon<64\epsilon\), using the enclosing disk of radius \(1+2\epsilon\). On the orthogonal complement of \(E\), the inverse of \(a_0-\mu m_0\) from the dual energy norm to the energy norm is bounded by
\(\sup_{j\notin\{2,3\}}\lambda_j(B)/|\lambda_j(B)-\mu|<6\).
For this last bound use \(\lambda_4(B)\ge2\pi^2\) from the containing square, and the preceding bound on \(\lambda_1(B)\). Throughout the disk space the norm of the change in \(a-\mu m\) is at most \(27\epsilon\), since \(\lambda_1(B)>4\).

If \(u\) belongs to the alleged perturbed eigenspace and \(P\) is the unperturbed orthogonal projection onto \(E\), testing its equation on \(E^\perp\) gives
\(\|(1-P)u\|_a\le162\epsilon\|u\|_a\le163\epsilon\|Pu\|_a\).
Thus \(P\) is injective there, and is onto \(E\) by dimension. For each \(e=e_c,e_s\), choose a perturbed eigenfunction with \(Pu=e\). Testing its equation against \(e\) gives
\[
 \left|\lambda-\mu+\epsilon (a_1-\lambda m_1)(e,e)\right|
       <72000\epsilon^2.
\]
The contribution from \((1-P)u\) is at most \(27\cdot163\lambda\epsilon^2\), the two form remainders on \(e\) cost \((37\lambda+4\mu)\epsilon^2\), and replacing \(\mu\) by \(\lambda\) in the linear mass term costs at most \(256\epsilon^2\).

Integration by parts gives the Hadamard energy derivative
\((a_1-\lambda m_1)(e,e)=-\int_{\partial B} h|\partial_\nu e|^2\).
To see it directly, use the divergence of \((|\nabla e|^2-\lambda e^2)V-2(V\cdot\nabla e)\nabla e\), \(V=rh(\theta)e_r\). Its volume integral is the displayed form derivative, with vanishing flux from a small excised central disk since \(V=O(r)\). The Rellich identity with \(V=x\) gives the squared radial amplitude of each normalized mode as \(2\lambda/\pi\). Since \(\int h\cos2\theta\,d\theta=\pi/3\), the two diagonal values differ in absolute value by \(2\lambda/3\). Subtraction of the two perturbed inequalities would force \(2\lambda/3<144000\epsilon\), impossible. The fourth eigenvalue of \(D\) exceeds \(16\) by the same containing-square comparison, so the third is simple.

**What worked.** An explicit bound on the doublet splitting verifies simplicity at the displayed positive deformation. An asymptotic assertion as \(\epsilon\to0\) would not alone have verified this at a specified \(\epsilon\). **What remains.** Simplicity was checked only for the given family (1).
