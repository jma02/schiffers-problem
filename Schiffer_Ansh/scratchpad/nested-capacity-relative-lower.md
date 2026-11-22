# A quadratic one-receiver lower bound for a nested capacity increment in three dimensions

Let \(K\subset D\subset B_R(c)\) be bounded \(C^2\) sound-soft solids with connected exteriors. They may share wall patches and either solid may have any finite number of components. Normalize \(\operatorname{cap}(B_a)=4\pi a\) and \(U^s(x)\sim e^{ik|x|}F(\hat x,d)/|x|\). Write \(t=kR\). After centering the ball at zero, for \(0<t\le1/20\) the following estimate holds for **every** single incident \(d\) and single receiver \(\omega\):
\[
 \Re\{4\pi(F_K(\omega,d)-F_D(\omega,d))\}
 \ \ge (1-95t^2)\{\operatorname{cap}(D)-\operatorname{cap}(K)\}.
\]
In original coordinates multiply the far-field difference by \(e^{-ik(d-\omega)\cdot c}\). This is a lower estimate on the signed real projection. In particular the complex far fields at that individual receiver differ by at least the right side divided by \(4\pi\).

## Physical field on the enclosing sphere

Work with either solid \(J\). Its positive Newton equilibrium measure is \(\mu\), its mass is \(4\pi a\), and \(p=N*\mu\), \(N(r)=1/(4\pi r)\). By comparison with the enclosing ball, \(a\le R\) and \(p\le1/3\) on \(\Sigma=\partial B_{3R}(0)\). Set \(h=1-p\), \(I=e^{ikd\cdot x}\), \(G=e^{ikr}N\), and use the trial \(U_{\rm tr}=I-G*(I\mu)\). Its discrepancy from \(Ih\) is at most \(2ka\) everywhere, since
\[
 |e^{ikd\cdot x}-e^{ik(|x-y|+d\cdot y)}|\le 2k|x-y|.
\]
Thus \(g=-U_{\rm tr}|_{\partial J}\) obeys \(\|g\|_\infty\le2t\). Both input points are in \(B_R\) there, so \(|A|+|B|\le4t\) for phases \(A=kd\cdot x,\ B=k(|x-y|+d\cdot y)\). The bound \(|\cos A-\cos B|\le|A-B|(|A|+|B|)/2\) gives \(\|\Re g\|_\infty\le4t^2\).

For clarity, the small correction uses the real Yukawa lift \(V[f]\), solving the homogeneous screened equation at mass \(k\) on both sides of \(\partial J\), decaying outside with continuous trace \(f\). Set \(Y=e^{-kr}N,\ b=(N-Y)*\mu\). Then \(b\le ka\le t\), and comparison on both sides gives \(|V[f]|\le(p-b)\|f\|_\infty/(1-t)\). The radiating field from this lifting is \(V[f]+T f\), \(Tf=2k^2 G*V[f]\). The identity \(k^2 N*Y=N-Y\) yields \(|Tf|\le2b\|f\|_\infty/(1-t)\). For real \(f\) also \(|\Im Tf|\le2t\|f\|_\infty/(1-t)\), directly from \(|\Im G|\le k/(4\pi)\) and \(\int Y*\mu=4\pi a/k^2\). On the wall solve \(f+(Tf)|_{\partial J}=g\) by contraction. This gives
\[
 \|f\|\le {1-t\over1-3t}\|g\|,\quad
 \|\Re f\|\le{1-t\over1-3t}
       \left(\|\Re g\|+{2t\over1-3t}\|g\|\right).
\]
The second estimate follows by taking real parts in the boundary equation and separating the real and imaginary boundary inputs. The same conclusion for the imaginary transfer follows already from the bound on \(|T|\), since \(b\le t\). [Screened transfer construction](soft-yukawa-comparison.md)

Write \(w=V[f]+Tf\) for the exact outgoing correction. Then \(|w|\le (p+b)\|g\|/(1-3t)\), while on \(\Sigma\)
\[
 |\Re w|\le \left[{1/3+t\over1-3t}\left(4+{4\over1-3t}\right)
                         +{4\over1-3t}\right]t^2 .
\]
On this sphere the real part of the trial obeys
\[
 \Re U_{\rm tr}-h=(\cos(kd\cdot x)-1)+\int N(x-y)(1-\cos B)\,d\mu(y)
                       \ge-\tfrac92 t^2 .
\]
Since \(h\ge2/3\), the preceding inequalities give for \(U=U_{\rm tr}+w\)
\[
 \Re U/h\ge1-20t^2,\qquad
 |\Im U|/h\le |U/h-1|
 \le\left[3+3\left(1+{1/3+t\over1-3t}\right)\right]t<7.36t .
\]
All constants use only the enclosing radius.

## Positive propagation and the exact capacity endpoint

On \(B_{3R}\setminus J\), let \(h_k\) solve the Helmholtz equation with zero data on the solid and \(h\) on \(\Sigma\). Since \(k^2<\lambda_1(B_{3R})=\pi^2/(9R^2)\), the Dirichlet maximum principle holds on every component. The difference \(h_k-h\) has zero data and satisfies \((-\Delta-k^2)(h_k-h)=k^2 h\ge0\), so \(h_k\ge h\). The sector bounds on \(\Sigma\) propagate as
\[
 \Re U\ge(1-20t^2)h_k,\qquad |\Im U|\le7.36t\,h_k .
\]
At the true wall, the one-sided normal difference quotients give the same inequalities for the conormals relative to \(\partial_\nu h_k\), and \(\partial_\nu h_k\ge\partial_\nu h>0\). All normals here point out of the solid into fluid. For \(J=K\) evaluate the field bounds on \(\partial D\); the value is zero at points of a shared wall. For \(J=D\) use the conormal bounds for the opposite receiving incidence \(-\omega\). Multiplication then yields
\[
 \Re[(\partial_\nu U_D^{-\omega})U_K^d]\ge
 \left[(1-20t^2)^2-(7.36t)^2\right](\partial_\nu h_D)h_K
 \ge (1-95t^2)(\partial_\nu h_D)h_K .
\]
Positive propagation suffices. It does not invoke any reverse bound on \(h_k/h\) in winding thin fluid channels.

The radiating difference \(U_K^d-U_D^d\) in \(E_D\) has trace \(U_K^d\) on \(\partial D\). Dirichlet far-field reciprocity gives
\[
 4\pi(F_K-F_D)=\int_{\partial D}(\partial_\nu U_D^{-\omega})U_K^d\,dS.
\]
This identity uses Green's formula on the smooth true exterior and needs no boundary decomposition of \(D\setminus K\). Finally \(d\mu_D=(\partial_\nu h_D)dS\) in the stated capacity normalization. Symmetry of the Newton kernel and \(p_D=1\) on \(K\) give the exact endpoint identity
\[
 \int_{\partial D}(\partial_\nu h_D)h_K\,dS
 =\operatorname{cap}(D)-\int p_K\,d\mu_D
 =\operatorname{cap}(D)-\int p_D\,d\mu_K
 =\operatorname{cap}(D)-\operatorname{cap}(K).
\]
For a proper inclusion the increment is positive: a point of the nonempty open difference can reach infinity in \(E_K\), and a resulting open patch of \(\partial D\cap E_K\) has \(h_K>0\). These arguments include touching components.

## Concentric endpoint check

For a sphere of radius \(a\) at the normalization center, the spherical partial waves give
\[
 F_a(\omega,d)=\frac{i}{k}\sum_{\ell\ge0}(2\ell+1)
  \frac{j_\ell(ka)}{h_\ell^{(1)}(ka)}P_\ell(\omega\cdot d)
 =-a+ika^2+k^2a^3(2/3-\omega\cdot d)+O(k^3a^4).
\]
The degree-zero term is exactly \(-e^{-ika}\sin(ka)/k\). Degree one supplies \(-k^2a^3(\omega\cdot d)\) at second order, while degree two and above start at order \(k^4a^5\). Their low-argument series converge normally on small compact argument disks and \(\Re F_a\) is even in real \(k\), so the real error and its radius derivative cost \(O(k^4 a^5)\) and \(O(k^4a^4)\), respectively. For concentric radii \(b<a\), the signed ratio at backscatter is consequently
\[
 \frac{\Re(F_b(-d,d)-F_a(-d,d))}{a-b}
 =1-\frac53 k^2(a^2+ab+b^2)+O((ka)^4).
\]
As \(b/a\uparrow1\), the second-order coefficient approaches 5 for \(R=a\). Thus the power two of the universal signed lower estimate is sharp; its constant 95 can have room for improvement down to a lower limit of at least 5.

## An upper estimate when the increment is arbitrarily small

For unrestricted nested geometry there is a uniform Hölder upper bound. The explicit constants below use \(t\le1/20\). On the guard, the reverse trial inequality \(\Re U_{\rm tr}-h\le25t^2p/2\) follows from \(|B|\le5t\). The same real correction bound already used on the lower side gives \(|\Re(U/h)-1|\le20t^2\). Consequently, for
\[
 M_t^2=(1+20t^2)^2+(7.36t)^2\le1+96t^2
\]
we have \(|U|\le M_t h_k\) in the guard, by maximum principle for all rotated real phases, and likewise \(|\partial_\nu U|\le M_t\partial_\nu h_k\) on the native wall.

In this section only let \(h_s\) use the spectral parameter \(s\) (squared wavenumber) and the same outer datum \(h=1-p\); the previous \(h_k\) is now \(h_{k^2}\). Choose \(k^2<\Lambda<\pi^2/(9R^2)\), and put \(\theta=1-k^2/\Lambda\). The positive geometric mean \(h^\theta h_\Lambda^{1-\theta}\) is a supersolution at \(k^2\), as follows from
\[
 \frac{\Delta(h^\theta h_\Lambda^{1-\theta})}{h^\theta h_\Lambda^{1-\theta}}
 =-k^2-\theta(1-\theta)|\nabla\log h-\nabla\log h_\Lambda|^2 .
\]
It has the same boundary values as \(h_{k^2}\), giving \(h_{k^2}\le h^\theta h_\Lambda^{1-\theta}\). The scalar comparison can equivalently use a positive ball supersolution to remove any boundary regularity question for this geometric mean. Dividing by normal distance gives \(q_{k^2}\le q_0^\theta q_\Lambda^{1-\theta}\) for the corresponding inner conormals. Hölder's inequality in the nested identity therefore yields
\[
 |4\pi(F_K-F_D)|\le M_t^2\{\Delta\operatorname{cap}\}^{\theta}
 \left(\int_{\partial D}q_{\Lambda,D}h_{\Lambda,K}\,dS\right)^{1-\theta}.
\]
For \(\Lambda=\pi^2/(36R^2)\), a radial ball supersolution \((\pi/2)j_0(\sqrt\Lambda|x|)\) gives \(0\le h_{\Lambda,J}\le\pi/2\) uniformly. The nonnegative conormal measure of the zero extension of \(h_{\Lambda,D}\) is \((\Delta+\Lambda)h_{\Lambda,D}\) inside the guard. Test by \(0\le\chi\le1\), equal to 1 on \(B_R\), zero outside \(B_{2R}\), with \(|\Delta\chi|\le9/R^2\); on \(R<r<2R\) use \(1-3u^2+2u^3,\ u=r/R-1\). This gives
\[
 \int_{\partial D} q_{\Lambda,D}h_{\Lambda,K}
 \le(\pi/2)^2(84\pi+8\pi^3/27)R <700R .
\]
Accordingly
\[
 \frac{|4\pi(F_K-F_D)|}{\Delta\operatorname{cap}}
 \le (1+96t^2)
 \left(\frac{700R}{\Delta\operatorname{cap}}\right)^{36t^2/\pi^2}.
\]
In particular, as \(t\downarrow0\), the signed real and absolute capacity-normalized increments tend to 1 whenever \(t^2\log(R/\Delta\operatorname{cap})\to0\). There is no requirement of fixed shapes along such a sequence. If desired, taking a guard \(B_{sR}\) with arbitrary \(s>1\), a cutoff supported strictly in that guard, and \(\Lambda<\pi^2/(sR)^2\) gives any Hölder exponent \(0<\theta<1-t^2/\pi^2\). The finite constants then depend on the chosen exponent and \(t\), since \(1-p\ge1-1/s\) on that guard.

## Matching upper bound on separately star-shaped solids

If \(J\) is star-shaped about \(o\in B_R\), its full capacitary escape \(h\) is radially nondecreasing about \(o\). Indeed \(h(o+s(x-o))\ge h(x)\) for \(s\ge1\) follows by exterior harmonic comparison with the zero native wall and common limit at infinity. The positive Dirichlet Green operator \(\mathcal G\) of the same \(B_{3R}\setminus J\) then satisfies
\[
 \mathcal Gh\le(16R^2-|x-o|^2)h/6\le(8R^2/3)h .
\]
The comparison follows by differentiating the product: its negative Laplacian before division by 6 is \(6h+4(x-o)\cdot\nabla h\ge6h\), and the barrier is nonnegative on the enclosing sphere since \(|x-o|\le4R\). The convergent positive Green series for the lift \(h_{k^2}\) gives \(h_{k^2}\le h/(1-8t^2/3)\), with the same bound on native conormals. The star centers of \(K,D\) can differ. The nested and static identities imply
\[
 \frac{|4\pi(F_K-F_D)|}{\Delta\operatorname{cap}}
 \le \frac{(1+20t^2)^2+(7.36t)^2}{(1-8t^2/3)^2}
 \le1+104t^2,\qquad t\le1/20 .
\]
These estimates use the full escape \(1-p_J\) as common outer datum, preserving its second-order relative real accuracy. [Independent star comparison and unrestricted upper counterexample](capacity-gap-folded-passages.md)

**What worked.** The equilibrium source carries the local incident phase, giving a first-order complex boundary residual with a second-order real part. The real screened transfer preserves that second-order improvement. Multiplication after positive propagation retains the squared error in the signed real capacity estimate. **Remaining scope.** This argument does not bound the far-field difference above by the same capacity increment: the positive Helmholtz lift can exceed the static lift in poorly accessible rooms. It also does not impose an order on nonnested obstacles.
