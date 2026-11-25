# Uniform stretched-log capacity control for all nested soft pairs in three dimensions

For any bounded nested \(C^2\) soft solids \(K\subsetneq D\subset B_R\) with connected exteriors, put \(t=kR\le 1/20\) and \(c=\operatorname{cap}(D)-\operatorname{cap}(K)>0\), with capacity of a radius-\(a\) ball equal to \(4\pi a\). There is an absolute \(C\) such that every individual plane direction and every individual far-field receiver satisfy
\[
 \boxed{\quad
  |4\pi(F_K-F_D)|\ \le\
     c\exp\!\left\{C t^2\,[1+\log(4\pi R/c)]^{1/3}\right\}.
 \quad}
\]
The [signed lower bound](nested-capacity-relative-lower.md) gives the corresponding real projection at least \((1-95t^2)c\) after centering. Thus the normalized relative complex response converges to 1 whenever \(t^2[1+\log(4\pi R/c)]^{1/3}\to0\), even when the shapes vary. Each fixed exponent \(\theta<1\) gives a uniform upper \(C_\theta R^{1-\theta}c^\theta\). The folded-passage obstruction to an unrestricted linear bound concerns much smaller relative capacity gaps. [Deterministic passage construction](capacity-gap-folded-passages.md)

## 1. Any bounded nonnegative boundary illumination

In a connected guard domain \(\Omega\subset B_L\), let the harmonic lift \(h\) of a boundary datum \(0\le g\le1\) be nonzero, and let \(u\) be the Helmholtz lift at \(k\) with the same data. Suppose \(k^2L^2/6\le1/2\), as holds for \(L=3R\) above. Then
\[
 h(x)\le u(x)\le h(x)\exp\{C_0(kL)^2(1+\log(1/h(x)))^{1/3}\}. \tag{1}
\]
The constants are independent of the geometry and boundary datum.

Write \(\mathcal G\) for the positive zero-Dirichlet Laplace Green operator of \(\Omega\) and \(\mathcal R_V=(-\Delta-V)^{-1}\) for any measurable \(0\le V\le k^2\) with the same zero condition. By enclosing-ball comparison \(\|\mathcal G1\|_\infty\le L^2/6\). Newton potential domination and decreasing radial rearrangement give \(\|\mathcal G1_A\|_\infty\le (3|A|/(4\pi))^{2/3}/2\). The positive Green series therefore yields
\[
 \|\mathcal R_V1_A\|_\infty\le C_1|A|^{2/3},\qquad
 \|\mathcal R_V1\|_\infty\le C_2 L^2 . \tag{2}
\]

Partition the guard into \(A_j=\{2^{-j-1}<h\le2^{-j}\}\), \(j\ge0\). Initially turn off the potential everywhere. Activate \(k^2\) successively in \(A_0,A_1,\ldots\), leaving it zero on all deeper levels. Let \(u_{\rm old}\) and \(u_{\rm new}\) be successive lifts. If \(u_{\rm old}\le M h\) on the entire guard, then adding \(A_j\) gives the exact equation
\[
 u_{\rm new}-u_{\rm old}
       =\mathcal R_{V_{\rm new}}\big(k^2 1_{A_j}u_{\rm old}\big)
       \le M 2^{-j} C_1 k^2 |A_j|^{2/3}.
\]
It follows that \(u_{\rm new}/h\le M(1+2C_1 k^2 |A_j|^{2/3})\) on \(h\ge2^{-j-1}\). On \(h<2^{-j-1}\) the new solution and \(h\) are harmonic. The same comparison extends there from the level boundary and the original physical trace \(g=h\); the Dirichlet maximum principle needs no regular level hypothesis. Initially \(u_{\rm old}=h\), so after the first \(j+1\) levels
\[
 \frac{u_{\rm partial}}h\le
 \exp\!\left(2C_1k^2\sum_{\ell=0}^j|A_\ell|^{2/3}\right)
 \le \exp(2C_1k^2|\Omega|^{2/3}(j+1)^{1/3})=:M_j .
\]
For a given \(x\in A_j\), add **every remaining level in one step**. On the entire remaining region \(u_{\rm partial}\le M_j2^{-j-1}\), so (2) bounds the change at \(x\) by \(C_2(kL)^2 M_j h(x)\). Since \(j+1\le1+\log_2(1/h(x))\), this proves (1). The lower bound follows from positivity. Only elliptic comparison, a resolvent identity and the finite available volume enter this argument.

## 2. A conormal tested against a positive trace

Fix a soft \(J\subset B_R\). On \(B_{3R}\setminus J\) let \(q_J^0,q_J^k\) be the inner conormals of the positive harmonic and Helmholtz lifts with zero inner data and outer trace \(g_J=1-p_J\). Here \(p_J\) is the full Newton equilibrium potential. Then \(2/3\le g_J\le1\) on the outside sphere. For \(0\le f\le1\) on \(\partial J\), set \(m=\int_{\partial J}q_J^0 f\). When \(m>0\) one has
\[
 \int_{\partial J}q_J^k f
 \le m\exp\{C_3t^2[1+\log(4\pi R/m)]^{1/3}\}. \tag{3}
\]
When \(m=0\), continuity and strict positivity of \(q_J^0\) give \(f=0\) for continuous \(f\).

To prove (3), take the reverse lifts \(v_0,v_k\) of \(f\) on the solid and zero on \(|x|=3R\). By Green symmetry the two pairings against \(f\) equal the corresponding outgoing fluxes on \(|x|=3R\) against \(g_J\), using minus the outward derivative. If \(m_{\rm tot}\) is the unweighted outer flux of \(v_0\), then \(m\le m_{\rm tot}\le3m/2\). The spherical mean of \(v_0\) at radius \(2R\) equals \(m_{\rm tot}/(24\pi R)\), by the radial mean equation and zero outer data. A scale-independent positive harmonic Harnack chain in \(3R/2<|x|<5R/2\) implies \(v_0\ge c_0m/R\) throughout the middle sphere. Apply (1) to the reverse pair, obtaining there \(v_k\le E v_0\) with \(E=\exp\{C t^2[1+\log(4\pi R/m)]^{1/3}\}\).

It remains to transfer the weighted outer flux, retaining its leading factor one. On the *concentric annulus* \(2R<r<3R\) use the dual lifts \(y_0,y_k\) of zero inner trace and the original \(g_J\) on the outer sphere. Denote the unit outer trace radial lifts by \(s_0,s_k\). On this annulus \(2s_0/3\le y_0\le s_0\), and positivity of the Dirichlet Green series gives \(0\le y_k-y_0\le s_k-s_0\). At \(r=2R\), all vanish; normal difference quotients give
\[
 \partial_r y_k\le
 \left[1+\tfrac32(t/\sin t-1)\right]\partial_r y_0 .
\]
Indeed \(s_k=(3R/r)\sin(k(r-2R))/\sin(kR)\). Green symmetry on the annulus now compares the required outer fluxes by integrating \(v_k,\partial_r y_k\) and \(v_0,\partial_r y_0\) on \(r=2R\). The extra factor \(1+O(t^2)\) is absorbed into the exponential in (3).

## 3. Pairing the actual two shapes

Use the previous notation \(h_K=1-p_K\) and \(h_K^k\) for its guard Helmholtz lift. The scalar optical bounds for the physical solution and reciprocal conormal give
\[
 |4\pi(F_K-F_D)|\le(1+96t^2)\int_{\partial D}q_D^k h_K^k .
\]
This is an absolute upper use of the [two-sided phase bounds](nested-capacity-relative-lower.md), independent of the shape of either wall. The static endpoint identity is \(\int_{\partial D}q_D^0 h_K=c\). The uniform enclosing-ball supersolution gives \(h_K^k\le A_t=j_0(3t)^{-1}=1+O(t^2)\). Put \(f=h_K^k/A_t\) on \(\partial D\), and \(m=\int q_D^0 f\). Since \(h_K^k\ge h_K\), one has \(m\ge c/A_t\).

For the reverse bound on \(m\) use (1) for \(h_K^k\). The increasing concave function
\[
 \Psi(x)=x\exp[a(B+\log(1/x))^{1/3}],\qquad 0<x\le1,\quad\Psi(0)=0,
\]
majorizes its upper lift with \(a=Ct^2\). Choose one absolute \(B\ge1\) large enough for monotonicity over \(t\le1/20\). Indeed for \(y=B+\log(1/x)\), the derivative is \(e^{ay^{1/3}}(1-a y^{-2/3}/3)\); this derivative decreases in \(x\) whenever the bracket is nonnegative. Jensen for the probability measure \(q_D^0\,dS/\operatorname{cap}(D)\) yields
\[
 A_t m\le \operatorname{cap}(D)\Psi(c/\operatorname{cap}(D))
 \le c\exp[C' t^2(1+\log(4\pi R/c))^{1/3}].
\]
Apply (3) to \(f\) and use its lower mass bound \(m\ge c/A_t\) in the logarithm. Combining the prefactors into the same exponential proves the boxed bound.

### Explicit numerical constants

One may take \(C=152\) in the boxed bound. With \(L=3R\), the Neumann-series factor in (2) is at most \(1/(1-1.5t^2)\). The product \(2C_1|\Omega|^{2/3}\) in the level sweep is at most \(9R^2/(1-1.5t^2)\), and the cost of adding the remaining potential is at most \(1/(1-1.5t^2)\). Hence (1), in units of \(t=kR\), has upper factor
\[
 \exp[12t^2(1+\log(1/h))^{1/3}]
\]
on \(0<t\le.05\), using \((1+\log_2 q)^{1/3}\le(\log 2)^{-1/3}(1+\log q)^{1/3}\) for \(q\ge1\).

For the spherical Harnack constant, any two points on the radius-\(2R\) sphere can be connected along it by at most 26 steps of length \(R/4\). Each radius-\(R/2\) ball about a step center stays in \(B_{3R}\setminus D\). The Poisson kernel in a 3D ball, divided by its central value, is at least \((1-1/2)/(1+1/2)^2=2/9\) on the half-radius ball. Thus \(v_0\ge (2/9)^{26}m/(24\pi R)\) at every middle-sphere point. Relative to \(1+\log(4\pi R/m)\), the extra logarithmic cost is at most \(\log6+26\log(9/2)<41\). The annular perturbation factor is at most \(\exp(.26t^2)\). Also \(\log A_t=\log(3t/\sin(3t))<1.51t^2<1\), and the Jensen function with \(a=12t^2,\ B=1\) is increasing and concave.

Writing \(X=1+\log(4\pi R/c)\), the complete log upper factor is bounded by
\[
 t^2\bigl[97+12X^{1/3}+12(X+42)^{1/3}\bigr]\le152t^2 X^{1/3}.
\]
The first term includes \(\log M_t^2\le96t^2\) and the annulus factor. In the reverse logarithm \(m\ge c/A_t\) absorbs the extra unit beyond 41. All logarithms outside explicitly subscripted \(\log_2\) are natural.

## 4. The exponent \(1/3\) is attained by physical pairs

Normalize \(R=1\) and fix \(0<t\le1/20\). Use the smooth one-ended folded passage \(E_w\) of transverse width comparable to \(w\), with \(M\asymp w^{-2}\) parallel runs of length comparable to one. In its blind end choose a closed ball \(B\) of radius \(a w\), small fixed \(a>0\), whose doubled ball is in the fluid and lies on the blind side of the last gate. The existing Harnack chain and modified-Helmholtz gate comparisons hold **uniformly on \(B\)**. The chain needs only boundedly many further balls of radius comparable to \(w\) to cover \(B\), and attenuation in the final prefix bounds the supremum throughout the blind end. Thus for the unit-data positive guard lifts \(\widetilde h_0,\widetilde h_k\) in the folded construction,
\[
 \inf_B\widetilde h_0\ge e^{-Cw^{-3}},\qquad
 \inf_B(\widetilde h_k/\widetilde h_0)\ge e^{c_1t^2/w}.
\]
These follow from elliptic comparison and the positive geometric mean between a Yukawa lift with mass comparable to \(1/w\) and the Helmholtz lift. [Folded-lane estimates, equations (1)–(3)](capacity-gap-folded-passages.md)

Take \(K=E_w,\ D=E_w\cup B\). Use the original folded paper's guard \(B_4\), or the same construction with guard \(B_3\). Its static boundary \(1-p_K\) is bounded between \(1-1/L\) and 1 on the corresponding sphere \(r=L\), so positive comparison transfers the displayed bounds to \(h_K=1-p_K\) and the positive dynamic lift with those data, up to an absolute factor. In the exact nested far-field identity every old wall point contributes zero because \(U_K=0\) there. On the added sphere the uniform positive phase sector and \(q_D^k\ge q_D^0\) give the lower estimate
\[
  4\pi\Re(F_K-F_D)\ \ge\ c_2 e^{c_1 t^2/w}
          \int_{\partial B}q_D^0 h_K
  =c_2e^{c_1 t^2/w}\,\delta,\qquad
  \delta=\operatorname{cap}(D)-\operatorname{cap}(K).
\]
The capacity increment itself has a useful lower bound. The energy of \(p_D-p_K\) is exactly \(\delta\), by the static energy identity and \(p_D=1\) on \(K\). On \(B\) this function is \(h_K\ge c_3e^{-Cw^{-3}}\), so the capacity variational principle gives
\[
  C' w e^{-2Cw^{-3}}\le
       \operatorname{cap}(B)\inf_B h_K^2\le\delta
       \le\operatorname{cap}(B)=4\pi a w .
\]
The last inequality is subadditivity. Hence \(\delta\to0\) and \(\log(4\pi/\delta)\le C_4 w^{-3}\). Combining the two inequalities proves a lower bound \(c_2\exp[c_5t^2(\log(4\pi/\delta))^{1/3}]\) for the normalized ratio. The single sequence works for all pairs of directions at the fixed frequency. In particular no smaller logarithmic exponent can be a uniform upper at this fixed positive \(t\).

The satellite construction can be made connected and strictly nested by the zero-capacity tether and smooth-offset approximation of the folded-passage proof. For each already fixed \(w\), first retain at least half the stated signed far increment uniformly over the compact direction pair, and require the new capacity gap to lie between one half and twice the old gap. Continuity permits both strict choices. These constants preserve the logarithmic rate along the resulting connected sequence.

The level-volume argument in Section 1 also works on any \(\Omega\subset B_L\) in dimension \(n>2\). Replace the Newton bound in (2) by \(C_n|A|^{2/n}\); Hölder then bounds the cumulative cost by \(C_n(kL)^2(j+1)^{1-2/n}\). This gives the analogous exponent \(1-2/n\) for arbitrary positive boundary lifts. The physical scattering and normalization proved in this note remain three-dimensional.

**What worked.** Restoring the positive potential in decreasing order of the harmonic field leaves every deeper unprocessed region harmonic. The local cost at level \(A_j\) is proportional to \(|A_j|^{2/3}\), and the fixed total available volume makes the cumulative cost through \(j\) levels grow only as \(j^{1/3}\). The extra annular reciprocity step preserves the leading factor one for the conormal flux. **What failed.** Directly differentiating the pointwise estimate (1) at a wall gives an unbounded logarithmic factor; a reciprocal nonnegative test and a fixed ordinary annulus are needed instead. Interpolating against one higher subcritical frequency proves only one particular Hölder exponent for a fixed guard.
