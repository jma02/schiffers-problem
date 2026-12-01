# An explicit squared-frequency margin for the signed unit-disk test

Let \(W=B_1(0)\subset\mathbb R^2\). For the measured full complex far field \(F\) of one traveling plane, use the disk reference \(F_W\) at the same \(k,d\), and form \(f=F-F_W\) and
\[
 Z=\frac{f(d)}{\gamma_{2,k}}
          -2ik\int_{S^1}\overline{F_W(\omega)}\,f(\omega)\,d\omega
\]
in the normalization of [note 109](109-signed-enclosure.md). Put \(\alpha=j_{1,1}\). For **every** incident direction and every \(f\ne0\), the explicit test is
\[
          0<k^2\le \alpha^2+10^{-3},\quad \Re Z\le0
          \quad\Longrightarrow\quad
          \text{at most one matching solid is contained in }\overline W .
                                                               \tag{1}
\]
There is no lower bound on the magnitude of \(f\). A certificate placing the full list in \(\overline W\) makes (1) a full-list test. For \(f=0\), the separate disk uniqueness theorem identifies the circular obstacle among all admissible competitors. The work \(Z\) itself is zero in that case. [Disk uniqueness from its angular fibers](../../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md)

## Dipole gradients bound the missing area

Suppose two distinct candidates lie in the disk and let \(P\) be their filled union. The chamber of one candidate contained in \(P\) gives a three-dimensional real trial space in \(H^1_0(W)\) with Rayleigh quotients at most \(k^2\), supported on \(P\). This is the single-pair case of [note 109](109-signed-enclosure.md). Min–max already excludes \(k^2<\mu=\alpha^2\). Write \(\Delta=k^2-\mu\ge0\) and \(M=W\setminus P\). The next distinct disk eigenvalue is \(\Lambda=j_{2,1}^2>25\). Throughout the proposed band \(k^2<17\).

Impose orthogonality to the first disk mode on the trial space. The resulting subspace has dimension at least two. Its projection onto the two-dimensional dipole eigenspace is injective, since all higher modes have eigenvalues at least \(\Lambda>k^2\). It therefore maps onto that whole eigenspace. For any real orthonormal dipole basis \(\phi_1,\phi_2\), take preimages \(v_i=\phi_i+h_i\) with \(h_i\) in the higher modes. The Rayleigh bound yields
\[
          \|\nabla h_i\|_2^2-k^2\|h_i\|_2^2\le\Delta,\qquad
          \|\nabla h_i\|_2^2\le\frac{\Lambda\Delta}{\Lambda-k^2}.
\]
Both \(v_i\) vanish on \(M\), so \(\nabla\phi_i=-\nabla h_i\) there. For the polar basis \(cJ_1(\alpha r)\cos\theta,\ cJ_1(\alpha r)\sin\theta\) and \(x=\alpha r\),
\[
         T(r)=\sum_i|\nabla\phi_i|^2
               =c^2\alpha^2\left(J_1'(x)^2+[J_1(x)/x]^2\right)>\frac1\pi
         \qquad (0\le r\le1).                                      \tag{2}
\]
The elementary certificate below proves (2). Integrating over \(M\) gives, with \(\Lambda/(\Lambda-k^2)<25/8\),
\[
              |M|\le\frac{25\pi}{4}\Delta\le\frac{\pi}{160}.         \tag{3}
\]

## A positive interior form and an outgoing boundary sign

Take \(z\in H^1(W;\mathbb C)\) vanishing almost everywhere on \(P\cap W\). Extend it unchanged from \(W\), and in \(1<r<3/2\) set
\[
       \widetilde z(r,\theta)=(3-2r)\,z(r^{-1},\theta).
\]
Set \(\widetilde z=0\) farther out. Its traces agree on the two circles and \(\widetilde z\in H^1(\mathbb R^2)\). The inverse Jacobian on the reflected annulus is bounded by \((3/2)^4=81/16\), and inversion preserves the planar Dirichlet energy. The cutoff has magnitude at most one and derivative of magnitude two. Thus
\[
 \big|\{\widetilde z\ne0\}\big|\le(97/16)|M|,\qquad
 \|\nabla\widetilde z\|_2^2\le
            3\|\nabla z\|_{L^2(W)}^2+(81/2)\|z\|_{L^2(W)}^2.
\]
In the second estimate, bound the squared gradient of the product by twice the two squared terms. By Faber–Krahn in its support-measure form (apply Schwarz rearrangement to \(|\widetilde z|\)), every nonzero \(z\) satisfies
\[
 3\|\nabla z\|_{L^2(W)}^2+(81/2)\|z\|_{L^2(W)}^2
        \ \ge\ \frac{\pi j_{0,1}^2}{(97/16)|M|}\,\|z\|_{L^2(W)}^2 .
\]
Under (3), \(j_{0,1}>2\) and \(k^2<17\) give
\[
 \frac{\pi j_{0,1}^2}{(97/16)|M|}
       >\frac{10240}{97}>\frac{183}{2}>\frac{81}{2}+3k^2 .
\]
Hence \(Q_k(z)=\int_W(|\nabla z|^2-k^2|z|^2)>0\) for every nonzero admissible \(z\). If \(|M|=0\), only the zero restriction is admissible.

Let \(v=U_P-U_W^0\), extended by the native zero trace. For the outgoing exterior Dirichlet-to-Neumann map \(\mathcal T_k\) on the unit circle with radial normal, the work identity can be evaluated there:
\[
            \Re Z=Q_k(v|_W)
                     -\Re\langle\mathcal T_k\operatorname{Tr}v,
                                         \operatorname{Tr}v\rangle .
\]
This follows either by integrating the outgoing difference over the annulus to the reporting circle in note 109 or by the outgoing weak form directly at \(\partial W\). The Fourier multipliers of \(\mathcal T_k\) are \(k(H_m^{(1)})'(k)/H_m^{(1)}(k)\). Their real parts equal \((k/2)\,\partial_k\log(J_m^2(k)+Y_m^2(k))\le0\), by Nicholson's positive integral and monotone decrease of \(K_0\) on the positive axis. Fourier summation gives the asserted sign for every \(H^{1/2}\) trace. If \(v|_W=0\), then its trace vanishes and the homogeneous outgoing exterior solution is zero, giving \(f=0\). For \(f\ne0\) the interior form is strictly positive, hence so is \(\Re Z\), proving (1). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Positive integral for \(K_0\)](https://dlmf.nist.gov/10.32.E9)

## Rational Bessel bounds used above

For an integer \(n\ge0\) let \(t=x^2/4\) and write
\[
 J_n(x)=\frac{(x/2)^n}{n!}S_n(t),\qquad
 S_{n,N}(t)=\sum_{m=0}^N\frac{(-t)^m n!}{m!(n+m)!},\qquad
 S_n(t)=S_{n,\infty}(t).
\]
The tail alternates with decreasing magnitudes as soon as \(t/((m+1)(n+m+1))\le1\). Thus the odd partial sums below are lower bounds and the even ones are upper bounds. [Bessel series](https://dlmf.nist.gov/10.2.E2)

| \(n\) | \(x\) | \(N\) | \(S_{n,N}(x^2/4)\) |
|---|---|---|---|
| 3 | \(5\) | 3 | \(691/9216\) |
| 2 | \(5\) | 5 | \(138379/12386304\) |
| 1 | \(7/2\) | 3 | \(29999/589824\) |
| 1 | \(4\) | 4 | \(-1/45\) |
| 1 | \(11/4\) | 3 | \(11537111/37748736>2/7\) |
| 0 | \(11/4\) | 4 | \(-523606069/3221225472<-1/7\) |

For \(0\le t\le25/4\), \(S_{3,3}=1-t/4+t^2/40-t^3/720\) is decreasing, since its derivative is \(-[(t-6)^2+24]/240\). The first row yields \(J_3(x)>0\) up to \(5\) for \(x>0\). By \((x^{-n}J_n)'=-x^{-n}J_{n+1}\), \(J_2(x)/x^2\) decreases there. Its positive endpoint value from row two gives \(j_{2,1}>5\). Likewise \(J_1(x)/x\) decreases on this interval, and rows three and four imply \(7/2<\alpha<4\). The first disk eigenvalues are \(j_{0,1}^2,\alpha^2,\alpha^2,j_{2,1}^2\). Indeed adjacent orders interlace and the first zero increases with order. At \(b=j_{0,2}\), which lies between the first two zeros of \(J_1\), one has \(J_2(b)=2J_1(b)/b<0\), so \(j_{2,1}<b\). Finally \(J_0(x)\ge1-x^2/4>0\) for \(0\le x<2\), and at \(2\) the remaining series is strictly positive. Thus \(j_{0,1}>2\). [Derivative and recurrence relations](https://dlmf.nist.gov/10.6) · [Interlacing and monotonicity of zeros](https://dlmf.nist.gov/10.21)

On \(0\le x\le11/4\), row five and monotonicity give \(J_1(x)/x>1/7\), with the continuous limiting value at zero. On \(11/4\le x\le\alpha\), \(J_0'=-J_1\le0\), so row six gives \(J_1'(x)=J_0(x)-J_1(x)/x<-1/7\). Finally \(J_0^2+2\sum_{m\ge1}J_m^2=1\) gives \(J_1^2\le1/2\). Consequently the squared norm of the unnormalized cosine dipole in the unit disk is at most \(\pi/4\), so \(c^2\ge4/\pi\). Combining these bounds gives (2), since \((4/\pi)(7/2)^2/7^2=1/\pi\). [Bessel square-sum identity](https://dlmf.nist.gov/10.23.E3)
