# Physical conormal control along the complete three-lobed deformation

Let the sound-soft wall be \(r=\rho_t(\theta)=1+t\cos3\theta\), \(0\le t\le .13\), with \(k=8\). For the true total \(U\) and any trial \(T\) with the same incident wave and outgoing Helmholtz correction smooth in the closed exterior, put \(w=U-T,\ f=w|_{\partial D_t}\), and \(F_j=\|\partial_\theta^j f\|_\infty\). Uniformly in \(t\),
\[
 \|\partial_r w\|_{\infty,\partial D_t}
  \le 2443F_0+349F_1+.331F_2,\qquad
 \|\partial_\nu w\|_{\infty,\partial D_t}
  \le 2677F_0+384F_1+.362F_2 .
\]
For wall nonvanishing one can compare just the first quantity to the trial's radial derivative. The true wall has zero Dirichlet trace, hence \(\partial_r U=(e_r\cdot\nu)\partial_\nu U\) with \(e_r\cdot\nu>0\). [Constants verifier](three-lobe-uniform-conormal.py) · [Checked values](three-lobe-uniform-conormal.log)

## 1. A radial collar throughout the deformation

The geometric inputs are \(r_0=.87,\ R=1.13,\ |\rho'|\le.39,\ |\rho''|\le1.17\). Set \(L=2\pi\sqrt{R^2+.39^2}\), an upper bound on the wall length, and \(\beta=r_0/\sqrt{1+(.39/r_0)^2}\), a lower bound on \(x\cdot\nu\). The exterior star-shaped multiplier gives
\[
 P=\|\partial_\nu w\|_{L^2(ds)}
 \le P_0F_0+P_1F_1,\quad
 P_0=\frac{2(1/2+8R)}{\beta}\sqrt L,\quad
 P_1=\left(\frac{2R}{\beta}+\sqrt{R/\beta}\right)\frac{\sqrt L}{r_0}.
\]
Numerically \(P_0<67,\ P_1<13\). [Multiplier derivation](../scratchpad/winding-error.md)

Let \(h=r-\rho_t(\theta)\), \(\delta=.1,\ \sigma=\sqrt{1+(.39/r_0)^2}<1.10\). Every point on \(h=\delta\) is at distance at least \(\delta/\sigma\) from the wall. Otherwise the segment to the nearest boundary point has length less than \(\delta\), stays at radius at least \(r_0\), and violates the bound \(|\nabla h|\le\sigma\) by comparing its endpoint values. At the Green-kernel arguments \(z\ge8\delta/\sigma>1/2\), the energy identity \((|H|^2+|H'|^2)'=-2|H'|^2/z\) for \(H=H_0^{(1)}\) gives \(|H|,|H'|<2\) from the Arb-checked energy at \(1/2\). The value and unit directional derivative of \(\Phi=iH(8r)/4\) thus have bounds \(1/2\) and \(4\). Green representation gives the outer face bound
\[
       |w|\le M_\delta=4LF_0+\tfrac12\sqrt L(P_0F_0+P_1F_1).
\]

Extend \(b=f(\theta)\) constantly on radial rays. For \(\mathcal L=-\Delta-64\), \(|\mathcal Lb|\le B=64F_0+F_2/r_0^2\). On the collar set \(H_c=h-5h^2\), so \(H_c(\delta)=.05\) and \(0\le H_c'\le1\). Since \(|\nabla h|\ge1\) and \(\Delta h=1/r-\rho''/r^2\le1/r_0+1.17/r_0^2<2.70\), one has \(\mathcal L H_c\ge10-2.70-64(.05)>4\). The strictly positive supersolution \(H_c+.01\) gives the comparison principle by division. Apply it to \(A H_c\pm\operatorname{Re}(\xi(w-b))\) for every unit phase \(\xi\), where
\[
       A=(M_\delta+F_0)/H_c(\delta)+B/4.
\]
These functions are nonnegative on both faces and their images under \(\mathcal L\) are nonnegative. Thus \(|w-b|\le A H_c\), giving \(|\partial_r w|\le A\) and \(|\partial_\nu w|\le\sigma A+F_1/r_0\) at the wall. Substitution gives the two claimed triples.

**What worked.** The radial barrier uses the lower radius and two wall-derivative bounds. The proof covers the nonconvex members near the end of the parameter interval without requiring positive curvature.

## 2. Uniform sampling bounds for a normalized finite outgoing trial

For the shortened homotopy \(0\le t\le T_*=.12\), put \(t=(T_*/2)(1+\cos v)\). Suppose the trial correction is a finite sum over \(0\le m\le112\) of
\[
 c_m(v)(1-t)^m \frac{H_m^{(1)}(8r)}{H_m^{(1)}(8)}
               \cos(m\theta),\qquad c_m(v)=\sum_l c_{ml}\cos(lv).
\]
Any multiplicities in the outgoing representation are included in the coefficients. The dyadic trial coefficients need only be validated a posteriori by the resulting wall residual. For a strip \(|\Im\theta|\le u,\ |\Im v|\le b\), define
\[
 a=\frac{T_*}{2}(1+\cosh b),\quad \eta=a\cosh(3u),\quad
 q=8(1-\eta),\quad m_t=1-T_*/2+(T_*/2)\cosh b .
\]
At the wall \(z=8(1+t\cos3\theta)\) one has \(\Re z\ge q,\ |\Im z|\le8\eta,\ |1-t|\le m_t\). For \(q>0\), the Schläfli integral formulas at orders zero and one give
\[
 |H_0^{(1)}(z)|,\ |H_1^{(1)}(z)|\le B_0=B_1=2e^{8\eta}+2/(\pi q).
\]
For order zero the noncompact part of \(Y_0\) has integral bounded by \(1/q\) after removing the \(2/\pi\) prefactor. For order one it has \(\sinh s\, e^{-z\sinh s}\) in the integrand. After \(v'=\sinh s\) its absolute integral is again at most \(1/q\), since \(v'/\sqrt{1+(v')^2}\le1\). The angular compact parts have modulus at most \(e^{|\Im z|}\). The order recurrence then gives bounds \(B_{j+1}=2jB_j/q+B_{j-1}\). The bound for \(H'_m\) is \(D_m=(B_{m-1}+B_{m+1})/2\) if \(m\ge1\), \(D_0=B_1\). [Schläfli integrals](https://dlmf.nist.gov/10.9#E7) · [Bessel recurrences](https://dlmf.nist.gov/10.6)

The table gives convenient bounds for the maximum normalized mode and its **partial radial derivative** evaluated on the wall. Multiply by \(\sum_{ml}|c_{ml}|\cosh(lb)\). For the full field, add \(e^{8(1+\eta)\cosh u}\) for the incident wave; for its radial derivative add \(8\cosh u\) times that value.

| \((u,b)\) | \(\max_{0\le m\le112} m_t^m e^{mu}B_m/|H_m(8)|\) | \(\max_{0\le m\le112}8m_t^me^{mu}D_m/|H_m(8)|\) |
|---|---:|---:|
| \((.5,0)\) | \(4.03\,10^{44}\) | \(6.30\,10^{46}\) |
| \((0,2)\) | \(9.48\,10^{27}\) | \(1.49\,10^{30}\) |

Let \(M_\theta,M_v\) be the resulting two pure-strip bounds for \(f\). Take cutoffs \(n,p\) and real uniform grids of sizes \(N_\theta>3n,\ N_v>3p\). For each fixed sampled \(\theta\), the Fourier tail beyond order \(p\) in \(v\) is at most \(T_v=2M_v e^{-2(p+1)}/(1-e^{-2})\). If \(e\) bounds the residual on the sampled product, the discrete de la Vallée Poussin reconstruction applied in \(v\) first gives \(e_*=3e+4T_v\) on that same \(\theta\)-grid at **every** real \(v\). For fixed real \(v\), put
\[
 T_{\theta,j}=2M_\theta\sum_{m>n}m^j e^{-m/2}.
\]
An independent de la Vallée Poussin reconstruction in \(\theta\), followed by Bernstein's inequality, gives
\[
           F_j\le 3n^j(e_*+T_{\theta,0})+T_{\theta,j}\qquad (j=0,1,2).
\]
These formulas allow the finite-coefficient check to control the physical conormal throughout the homotopy. The source-free construction and the displayed constants alone do not certify the field-specific sample residuals or any vortex birth.

**What worked.** Extending in the deformation parameter at real sampled wall angles before extending in wall angle removes any need to bound mixed derivatives of the shape and angular parameters.
