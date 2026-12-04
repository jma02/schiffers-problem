# A calibrated single angular integral for arbitrary buried resonant rivals

Use the planar asymmetric host, \(k=6.3\), centered half-radius guard and **any one prescribed incidence** from the [quantitative aperture example](buried-aperture-noise.md). Use the same native column \(y=-F/c_k\) and angular probability measure \(\mathrm d\mu=\mathrm d\theta/(2\pi)\), with \(\theta=0\) forward. The following is a single real linear instrument with a finite-width angular weight. It has no point receiver. Define the normalized Fejér kernels and their difference by
\[
 {\cal F}_n(\theta)=\frac{\sin^2(n\theta/2)}{n\sin^2(\theta/2)},\qquad
 V=2{\cal F}_{2408}-{\cal F}_{1204}.
\]
Use continuous values at zero. Let \(T_{14}\) be the explicit degree-14 disk pattern from the aperture example, \(E\) the circle less the interval \((0.430,0.442)\), and \(w={\bf1}_E e^{(\cos\theta-1)/500}T_{14}\). Compute
\[
 {\cal R}(y)=\Re\int_E
 \left[4i\,{\bf1}_{[-0.4,0.4]}(\theta)V(\theta)-2\overline{w(\theta)}\right]
               [y(\theta)-T_{14}(\theta)]\,\mathrm d\mu(\theta).
 \tag{1}
\]
For the actual asymmetric true host, \(|{\cal R}|<0.004\). Every compact variational sound-soft \(K\subset\overline B_{1/2}\) with connected exterior satisfies \({\cal R}>0.172\), including a class with an exactly ground-resonant limiting pocket. The weight has angular-mean \(L^2\) norm \(<249\). **Threshold \(0.085\) separates the two classes for every additive error of angular-mean \(L^2(E)\) norm at most \(0.0003\).** The reference subtracted in (1) is explicit and requires no true-wall simulation. An eccentric core \(\overline B_{0.48}((0.02,0))\) is allowed. All claimed inequalities, including the propagation of noise through (1), are tested by the [128-bit interval checker](buried_forward_window_check.py).

**Sharper instrument.** Section 4 replaces \(V\) in (1) by a degree-144 polynomial before the same finite angular cutoff. Its certified noise tolerance is **\(0.0017\)** with threshold **\(0.099\)**. Its weight norm is below \(57\).

## 1. Bound the regular part of the reporting operator without a geometric regularity constant

First allow smooth rivals inside radius \(0.501\) to leave room for approximation. Set \(b=0.55,\ z=kb=3.465\), \(G=B_b\setminus K\), let \(f\) be the total field's trace on \(\Gamma=\partial B_b\), and write \(L_f=\|f\|_{L^2(d\mu)}\). Interior integrals in the operator forms are scaled by \(1/(2\pi)\), so the conormal in the form is \(b\partial_\nu\). The domain \(G\) is connected since every fluid point can escape to the connected free collar. Its second Dirichlet eigenvalue exceeds \(k^2+8\), by comparison with \(B_b\) and the certified first zero \(j_{1,1}>3.8\).

Let \(E_0f\) be the harmonic lift with zero trace on \(K\), and \(L_0\) its Dirichlet-to-Neumann form. The Poisson extension of \(|f|\) in the **whole disk** dominates \(|E_0f|\) by the maximum principle (or test every constant real phase first). The disk Poisson operator contracts the angular \(L^2\) norm on each centered circle. Radial integration therefore gives
\[
 \|E_0f\|_{L^2(G,dx/(2\pi))}^2\le b^2 L_f^2/2 .
\]
Denote the Dirichlet eigenpairs on \(G\) by \((\lambda_j,e_j)\) using that scaled interior measure. If \(\lambda_1<k^2+8\), reserve \(e_1\) and impose orthogonality to it on the regular Helmholtz lift \(w_f\); otherwise reserve no mode. The lift has trace \(f\) and solves the Helmholtz equation weakly against zero-trace tests perpendicular to the reserved mode. Its form \(L(f,h)=Q(w_f,w_h)\), \(Q(u,v)=\int_G(\nabla u\cdot\nabla\bar v-k^2u\bar v)\,dx/(2\pi)\), satisfies
\[
 L=L_0+B,\qquad \|B\|_{L^2(d\mu)\to L^2(d\mu)}<36.             \tag{2}
\]
Indeed write \(c_j(f)=(E_0f,e_j)\). Each nonreserved correction in \(w_f-E_0f\) has coefficient \(k^2c_j(f)/(\lambda_j-k^2)\); the reserved correction is \(-c_1(f)\). Harmonic gradient orthogonality gives \(B(f,h)=\sum D_j c_j(f)\overline{c_j(h)}\), where \(D_j=-k^2\lambda_j/(\lambda_j-k^2)\) for nonreserved modes and \(D_1=\lambda_1\) if reserved. The supremum of the absolute diagonal is at most \(\max(k^2+8,k^2(1+k^2/8))\). Multiplication by \(b^2/2\) gives \(35.787\) as a strict upper bound.

For the constant trace one, \(0\le b\partial_\nu E_0 1\le1/\log(b/0.501)<11\) pointwise. The radial function \(\log(r/0.501)/\log(b/0.501)\) bounds \(E_0 1\) from below in the free outer ring, and both equal one on \(\Gamma\); the upper bound \(E_0 1\le1\) gives the other derivative sign.

## 2. Bound the positive ground conormal and absorb the high reporting modes

When there is a reserved ground mode set \(q=b\partial_\nu e_1\) on \(\Gamma\), \(p=q/\|q\|_{L^1(d\mu)}\), so \(\widehat p_0=-1,\ |\widehat p_n|\le1\) by the sign of the ground and Hopf's lemma. In fact \(\|p\|_{L^2(d\mu)}<9\). In the free log-radius strip \(t=\log(b/r)\), the ground's \(n\)-th angular coefficient is proportional to
\[
 -\widehat q_n W_n(t),\qquad
 W_n(0)=0,\quad W_n'(0)=1,\quad
 W_n''=(n^2-\lambda_1 b^2e^{-2t})W_n.
\]
These formulas follow by solving the scalar mode equation from the zero Dirichlet reporting trace of \(e_1\). Positivity on the real circle yields \(|(e_1)_n(r)|\le(e_1)_0(r)\), and \(0<W_0(t)\le t\) on the free strip by concavity and the positive mean. At \(t_0=0.09<\log(b/0.501)\) and \(n\ge8\), \(\lambda_1 b^2<15\) gives \(W_n(t_0)\ge\sinh(nt_0/2)/(n/2)\) by scalar comparison. Hence \(|\widehat p_{\pm n}|\le(nt_0/2)/\sinh(nt_0/2)\). Squaring and summing gives the asserted bound; the checker bounds the remaining sum at \(n\ge200\) by a geometric series.

The outgoing exterior DtN \(T\) has multiplier \(T_n=z(H^{(1)}_{|n|})'(z)/H^{(1)}_{|n|}(z)\). The regularized transmission equation on \(\Gamma\) is
\[
          (L_0+B-T)f+a p=g,\qquad
          g=b(\partial_\nu-T/b)e^{ikd\cdot x}.
 \tag{3}
\]
If a mode is reserved, \(a=(U,e_1)\|q\|_1\); take \(a=0\) and omit \(p\) otherwise. Testing the interior Helmholtz equation against each regular lift gives (3), since \(Q(e_1,w_h)\) is its outer conormal form. Thus (3) also holds at exact resonance. The Wronskian gives \(|\widehat g_n|=2/(\pi|H^{(1)}_{|n|}(z)|)\); the checker verifies \(\|g\|_2<4,\ |T_0|<4\). Testing (3) against the constant, using (2) and the bound for \(L_0 1\), gives
\[
                              |a|\le 4+51L_f .
\]
For \(n\ne0\), the Hankel derivative recurrence and monotonicity of \(|H^{(1)}_n(z)|\) in nonnegative integer order imply \(-\Re T_n\ge |n|-z\); for every \(n\), including zero, use \(|n|-4\). Testing the real part of (3) against \(f\), using \(L_0\ge0\), gives
\[
 \sum_n |n||\widehat f_n|^2
   \le (4+36+9\cdot51)L_f^2+40L_f\le550L_f^2+25 .
\]
In particular the portion \(|n|>1200\) has squared norm at most \((550L_f^2+25)/1200\). Absorb it to get \(L_f\le2\|\widehat f_{|n|\le1200}\|_{\ell^2}+1\). On the reporting circle \(f_n=I_n+b_n H_{|n|}^{(1)}(z)\), \(\|\widehat I\|_{\ell^2}=1,\ \|(b_n)\|_{\ell^2}=\|y_K\|_2/4\). Consequently
\[
                 L_f\le3+2|H_{1200}^{(1)}(z)|\,\|y_K\|_2/4 .    \tag{4}
\]
The large Hankel multiplier in (4) cancels when only the far modes of order greater than 1204 are needed.

Specifically \(Y_8(z)<Y_7(z)<-1\); the order recurrence propagates negativity and increasing absolute value, and \(|Y_{n+1}(z)|\ge600|Y_n(z)|\) once \(n\ge1200\). Also \(|H_{1200}^{(1)}(z)|\le2|Y_{1200}(z)|\) since \(|J_n(z)|\le1\). The reciprocal Hankel \(\ell^2\) norm for \(|n|>1204\) is at most \(2/(600^5|Y_{1200}(z)|)\). Cauchy–Schwarz in \(|\widehat y_n|=4|f_n-I_n|/|H_{|n|}^{(1)}(z)|\) and (4) give the explicit tail estimate
\[
        \sum_{|n|>1204}|\widehat y_{K,n}|
                    \le 10^{-8}(1+\|y_K\|_2).                  \tag{5}
\]
Smooth approximation inside the slightly extended guard \(B_{0.501}\) passes this bound to compact variational \(K\subset\overline B_{1/2}\) with connected exterior. For each fixed \(K\), the approximation gives smooth far convergence and hence Fourier coefficient convergence. Fatou for the tail passes (5). [Approximation detail](nonround-second-guard-audit.md)

**What worked.** The reserved resonance affects (3) only through a single conormal of fixed sign. Its mean controls the scalar pole coefficient, and positivity in a fixed elementary annulus bounds its high angular content. This gives an explicit relative estimate for the missing far modes even if the interior field grows.

## 3. Quantify the finite forward window and the single scalar

Let \(N=1204\), \(V=2{\cal F}_{2N}-{\cal F}_{N}\). Its Fourier coefficients equal one for \(|n|\le N\), are \(2-|n|/N\) for \(N<|n|<2N\), and vanish afterwards. Equation (5) bounds the error of \(\int V y_K\,d\mu\) as an approximation to \(y_K(0)\). For the unit disk \(y_0\), the previously certified absolute Fourier tail after order 14 is \(<10^{-6}\). Parseval gives \(\|V\|_2^2=8N/3+1/(3N)\). With \(h=0.4\),
\[
 \beta=\|{\bf1}_{|\theta|>h}V\|_2
 \le \frac1N\sqrt{\frac8\pi\left(\cot(h/2)+\tfrac13\cot^3(h/2)\right)}
 <0.008887 ,
\]
by integrating \(|V(\theta)|^2\le4/[N^2\sin^4(\theta/2)]\) on \([-\pi,\pi]\). The forward window therefore occupies only \([-0.4,0.4]\), entirely in \(E\). The overall integrand weight in (1) has norm at most \(4\|V\|_2+2\|w\|_2<249\).

For \(f=y_K-y_0,\ x=\|f\|_2>0.95\), the forward optical identity and the aperture approximation \(\|w-y_0\|_2<0.36634\) give \(-4\Im f(0)-2\Re\int\bar w f\,d\mu\ge x(x-2\cdot0.36634)\). Replacing \(f(0)\) by the truncated forward integral loses at most \(4\beta x+4\cdot10^{-8}(1+x+10.75)+4\cdot10^{-6}\). Replacing the disk baseline by \(T_{14}\) costs another \(249\cdot10^{-6}\). The quadratic lower bound increases on \(x\ge0.95\); inserting \(0.95\) gives \({\cal R}(y_K)>0.172\). Meanwhile \(\|y_D-y_0\|_\infty<0.000015\) gives \(|{\cal R}(y_D)|<249(0.000015+0.000001)<0.004\). An input perturbation of norm \(0.0003\) changes the scalar by less than \(0.075\), proving the threshold in the opening statement. [Disk gap checker](buried_aperture_guard_check.py) · [Degree-14 and true-wall comparison checker](buried_aperture_weight_check.py)

**What failed.** Applying a generic pointwise derivative estimate for the full trace in (4) retains the enormous factor at order 1200. Exact reproduction of the first 1204 modes lets the direct far-field decay cancel that factor. A positive Gaussian alone does not have the required flat Fourier response; the explicit instrument uses a signed window and a known complex background weight.

## 4. Reduce the required angular degree and raise the noise tolerance

For \(n\ge8\), \(n^2-15\ge(n-1)^2\). Use the stronger comparison \(W_n(t_0)\ge\sinh((n-1)t_0)/(n-1)\) in §2. Summing the squared coefficient bounds gives \(\|\widehat p_{|n|>60}\|_{\ell^2}<0.19\). Let \(Y=\|\widehat f_{|n|\le60}\|_{\ell^2}\) and \(L_f=\|f\|_2\). In (3) use \(|\langle f,p\rangle|\le9Y+0.19L_f\) to get
\[
 60(L_f^2-Y^2)
       \le 40L_f^2+4L_f+(4+51L_f)(9Y+0.19L_f).
\]
Since \(Y\le L_f\), absorbing the right-hand quadratic term gives \(L_f\le51Y+4\). Hence \(L_f+1\le56+51|H_{60}^{(1)}(z)|\|y_K\|_2/4\). The order recurrence gives \(|Y_{n+1}(z)|\ge30|Y_n(z)|\) for \(n\ge60\). Using the same reciprocal-Hankel bound and nine successive order steps proves the much earlier tail cutoff
\[
                 \sum_{|n|>68}|\widehat y_{K,n}|
                    \le 10^{-8}(1+\|y_K\|_2).
\]

In (1) replace \(V\) by the real polynomial
\[
 A(\theta)= D_{106}(\theta)\,[{\cal F}_{20}(\theta)/20]^2,
 \qquad D_{106}(\theta)=\sum_{n=-106}^{106}e^{in\theta}.
\]
The squared factor has degree 38 and nonnegative coefficients summing to one. Thus \(\widehat A_l=1\) on \(|l|\le68\), \(0\le\widehat A_l\le1\) everywhere, and \(\widehat A_l=0\) on \(|l|>144\). Its integer coefficient numerators with denominator \(20^4\) give \(\|A\|_2<14.14\) by exact convolution and Parseval. Write \(J=[-0.4,0.4]\). Off \(J\), use \(|A|\le20^{-4}|\sin(\theta/2)|^{-5}\) and integrate its square to obtain
\[
 \beta_A=\|{\bf1}_{J^c} A\|_2\le\frac1{20^4}
 \sqrt{\frac2\pi\left(c+\tfrac43 c^3+\tfrac65 c^5+\tfrac47c^7+\tfrac19c^9\right)}
 <0.002426,\qquad c=\cot(0.2).
\]

The two terms of the calibrated receiver also partially cancel in its squared norm:
\[
 \|4i{\bf1}_J A-2\bar w\|_2^2\le
    16\|A\|_2^2+4\|w\|_2^2+16\int_J A\,\Im w\,d\mu .
\]
The last integral is below \(-28.7\). Indeed \(\Im y_0(0)<-28.84\) follows from its first 15 orders, all remaining imaginary contributions being nonpositive. Replacing that point value by \(\int A\,\Im y_0\,d\mu\) costs \(<10^{-6}\) by exact low-mode reproduction. Removing \(J^c\) costs at most \(\beta_A\|y_0\|_2\). On \(J\subset E\), replacing \(y_0\) by \(w\) costs at most \(\|A\|_2[39(1-\exp((\cos(0.4)-1)/500))+10^{-6}]\), using the certified disk supremum \(<39\). The resulting receiver norm is below \(57\).

Insert \(\beta_A\) and (5)'s order-68 improvement into the calculation of §3. With the explicit baseline \(T_{14}\), the absolute reading from the actual asymmetric host is \(<0.001\), while the reading from every buried rival is \(>0.197\). Angular-mean \(L^2(E)\) noise of \(0.0017\) changes either reading by below \(0.097\). Thus threshold \(0.099\) works without a separate forward sample. The common [interval checker](buried_forward_window_check.py) verifies all these constants.

**What worked.** Only the high-frequency part of the normalized pole conormal needs absorption in the energy estimate. Once its small tail is retained, the 68 reproduced orders suffice and a squared Fejér envelope controls the finite window's angular leakage. The result concerns continuous angular averages, with a deterministic error budget for the actual one-wave data.

## 5. Why the projected energy inequality alone did not produce a single regular receiver

Consider only the far-mode energy inequality from the [disk guard test](buried-aperture-noise.md), together with reciprocity and lossless flux. The following formal model can approximate the response of the reference to **any one prescribed complex \(L^2\) receiver**, including a positive Gaussian. It shows why the additional positive-conormal estimate used above carries information beyond these far-field constraints. Geometric realization of the formal kernels is not asserted.

In the \(b_l\) coordinates let \(\mathcal P\) consist of finitely supported coefficients \(p_{-l}=\overline{p_l}\), so their angular Fourier series are real. Take \(b=e^{i\phi}p\); with this real-phase choice the irregular coefficients \(h_l\) in the projected guard inequality all vanish. Any nonzero complex-linear bounded receiver attains any prescribed complex value on the union of these phase-rotated spaces: its restriction to \(\mathcal P\) is nonzero since the complex span is dense, and the amplitude and phase are free.

The exact native flux relation for \(a_l=i^{|l|}\), the incident plane directed at angle zero, is \(\|b\|_2^2+\Re\sum b_l\bar a_l=0\). Start with any such target-reading \(e^{i\phi}p\) and let \(R\) be its flux defect. Choose a residue class mod four with \(c=|\Re(e^{i\phi}\overline{i^n})|>0\). On \(M\) new positive orders in that class and their opposites add equal real coefficients \(\pm s/M\) to \(p\), with the sign aligned so that the linear flux change is \(2cs\). The full defect is now \(R+2cs+2s^2/M\). For large \(M\) a bounded real root tends to \(-R/(2c)\), and the correction's \(\ell^2\) norm tends to zero. Thus the receiver value tends to the prescribed one, with exact flux and \(h=0\) at every stage.

These corrected finite columns even extend to reciprocal lossless rank-one angular models. Write \(u=p/\|p\|\) for the corrected real Fourier vector and \(m=\sum a_l\bar u_l\ne0\), the latter following from exact flux for a nonzero column. Set \(\tau=e^{i\phi}\|p\|/m\). Then \(\Re\tau=-|\tau|^2\); hence the channel scattering matrix \(I+2\tau uu^*\) is unitary. For arbitrary incidence \(d\) the far kernel has form \(4i\tau v(\theta)v(d+\pi)\) where \(v(\theta)=\sum i^{-|l|}u_l e^{il\theta}\). It obeys the physical antipodal reciprocity identity. Every angular incident density produces a scalar multiple of \(u\) in the outgoing \(b\) coordinates, so some real phase still has \(h=0\). The construction moves arbitrarily much linear plane-wave flux into a large number of remote orders at arbitrarily small angular \(L^2\) cost. The physical bound (5) and its improvement explicitly exclude this behavior.
