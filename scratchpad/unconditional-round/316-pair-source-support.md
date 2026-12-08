# Changing a chamber mode forces its entire chamber into the filled source support

Fix a wavenumber \(k>0\) and one prescribed traveling plane wave. Let \(D\subsetneq H\) be matching compact regular closed sound-soft solids with connected exteriors in \(\mathbb R^n,\ n\ge2\). Suppose \(H=D\cup\overline C\), where \(C\) is one bounded component of the nonzero exterior field of \(D\). If the regular closed fiber contains exactly two solids, they have this form. There is no size bound or boundary smoothness assumption. Write \(W_D,W_H\) for the physical fields extended by zero through the solids, \(L=-\Delta-k^2\), and \(X=\ker(-\Delta_C^{\rm Dir}-k^2)\) over \(\mathbb C\). The physical chamber mode is \(u=U_D|_C\in X\), and \(W_D=W_H+\widetilde u\) as local Sobolev functions. Here the tilde is zero extension. The chamber-projection proof also shows that the two physical real quadratures are independent, by continuation to the incident traveling wave at infinity. [One-chamber reduction and field formula](../one-chamber-nested-reduction.md)

For every \(\phi\in X\) put
\[
       Z_\phi=W_H+\widetilde\phi,\qquad S_\phi=LZ_\phi,\qquad
       K_\phi=(\operatorname{supp}S_\phi)^f ,
\]
where filling a compact set adds every bounded component of its complement. These compact distributional sources all give exactly the same outgoing far field for the prescribed incidence. In fact \(Z_\phi-Z_\psi=\widetilde{\phi-\psi}\) is compactly supported, so the Fourier transform of \(S_\phi-S_\psi\) vanishes on the whole frequency sphere. The support of the source itself satisfies the exact dichotomy
\[
                   K_u=D,\qquad K_\phi=H\quad(\phi\ne u).       \tag{1}
\]
In particular, changing the physical chamber amplitude by an arbitrarily small nonzero amount forces all of \(\overline C\) into the filled support. The jump in Hausdorff distance is exactly \(d_{\rm H}(D,H)>0\), even though the sources converge to \(S_u\) in local \(H^{-1}\) as \(\phi\to u\) in \(X\).

For the proof, \(S_\phi\) is supported in \(H\), so \(K_\phi\subset H\) by connectedness of the exterior of \(H\). On the unbounded component \(G_\phi\) of \(\mathbb R^n\setminus\operatorname{supp}S_\phi\), the field \(Z_\phi\) solves the free equation and is nonzero near infinity. That component cannot meet \(D^\circ\), since \(Z_\phi\) vanishes there. Regular closedness of \(D\) and openness of \(G_\phi\) give \(D\subset K_\phi\). Now \(G_\phi\subset E_D\), so \(Z_\phi\) and the native \(U_D\) are both free there. Their agreement near infinity extends throughout \(G_\phi\). If it meets \(C\), their restrictions agree on a fluid ball and the two analytic chamber modes agree on all of connected \(C\). Consequently \(\phi\ne u\) forces \(K_\phi\) to contain \(D\cup\overline C=H\). For \(\phi=u\), the native source is supported in the filled solid \(D\), proving equality at the other endpoint.

**Only the choices \(\phi=0\) and \(\phi=u\) can give the zero-extended physical field of any compact sound-soft obstacle, including a screen.** Indeed, if a compact competitor \(A\) has extension \(Z_\phi\), its filled material \(A^f\) contains \(\operatorname{supp}S_\phi\) and hence \(K_\phi\). When \(\phi\ne u\), (1) forces the extension to vanish on \(C\), so \(\phi=0\). The two surviving extensions occur at \(H\) and \(D\), respectively. This conclusion concerns fields. Adding a zero-capacity set can change a compact obstacle while preserving its field. Previous source tests classify conormals of smooth nested walls and their radiated patterns. The filled-support statement applies even when the original walls meet. [Nested conormal tests](83-nested-source.md) · [Source support for compact scatterers](312-rough-recovery.md#what-the-data-say-about-material-and-screens)

## A local test for the missed source

Take any bounded connected smooth open tube \(T\Subset E_D=\mathbb R^n\setminus D\) that meets both \(E_H\) and \(C\). Such a tube can be chosen around a compact path in the connected native exterior, open at both ends. Then a constant \(\sigma_T>0\), depending on \(C,T,k\), satisfies
\[
        \|S_\phi|_T\|_{H^{-1}(T)}
                \ \ge\ \sigma_T\,\|\phi-u\|_{L^2(C)}.            \tag{2}
\]
To compute the optimal constant, take an \(L^2(C)\)-orthonormal basis \(e_1,\ldots,e_m\) of \(X\) and put \(\ell_j=(L\widetilde e_j)|_T\). Each functional can be evaluated by integrating \(e_j L\overline h\) over \(C\cap T\) for \(h\in C_c^\infty(T)\). Equip \(H^{-1}(T)\) with the dual of the full \(H_0^1(T)\) norm. Then \(\sigma_T^2\) is the smallest eigenvalue of the Gram matrix of the \(\ell_j\) in that norm. It is positive: if \(L\widetilde e=0\) on \(T\), the extension is free there and vanishes on \(T\cap E_H\). Continuation in \(T\), followed by continuation in \(C\), forces \(e=0\). The finite-dimensional restriction is injective. Finally \(S_u|_T=0\) and \(S_\phi-S_u=L\widetilde{\phi-u}\), giving (2). Equivalently, \(m\) test functions in \(C_c^\infty(T)\) can be chosen with an invertible pairing matrix, by independence of the functionals. These tests use no wall conormal.

## Where continuation of the radiation loses the chamber

For complex spatial frequencies \(\zeta\in\mathbb C^n\) the exact identity is
\[
 \widehat{S_\phi-S_\psi}(\zeta)
       =(\zeta\cdot\zeta-k^2)\widehat{\widetilde{\phi-\psi}}(\zeta).
\]
Thus even all complex receiver directions on the characteristic quadric \(\zeta\cdot\zeta=k^2\) give identical values. Away from it the whole mode space can be separated arbitrarily close to that same sphere. In any open observation aperture there are \(m=\dim_\mathbb C X\) directions \(\omega_j\) and fixed numbers \(1<t_j<2\) such that the \(m\) complex readings at \(\zeta_j=(k+\epsilon t_j)\omega_j\) distinguish every \(S_\phi\) for all sufficiently small \(\epsilon>0\).

Indeed the entire Fourier transforms \(\widehat{\widetilde e_i}\) are linearly independent on every real open frequency sector, by analytic continuation and Fourier uniqueness. In the sector \(k+1<|\zeta|<k+2\) and the chosen aperture, select \(m\) point evaluations with independent rows. Set \(t_j=|\zeta_j|-k\) at those points. The determinant of the evaluation matrix for \(L\widetilde e_i\) at \((k+\epsilon t_j)\omega_j\) is analytic in \(\epsilon\) and nonzero at \(\epsilon=1\). Its zero at zero has finite order, proving the assertion. These are readings of a **fixed source distribution** as its Fourier radius changes. The frequency response of the actual obstacle also changes its physical wall source. [Frozen-source and physical frequency measurements](116-delay.md)

## The cost of starting a confined mode from rest

Set the wave speed to one. Fix \(T_0>0\) and \(0\ne e\in X\). Allow complex finite-energy fields \(V\) with \(V(t)\in H^1_0(C)\), extended by zero in space, supported in time on \([0,T_0]\), and with \(\widehat V(k)=e\) for the temporal Fourier convention \(e^{-i\omega t}\). Allow arbitrary boundary distributional forces. Require that the restriction of \((\partial_t^2-\Delta)V\) to the open chamber over **all** time is \(F\in L^2(\mathbb R\times C)\), so impulses in the chamber at the two temporal endpoints are included in this requirement. Then
\[
 \min \|F\|_{L^2(\mathbb R\times C)}
 =\frac{2k\|e\|_{L^2(C)}}
        {\|P^\perp(t e^{ikt})\|_{L^2(0,T_0)}}
 \ \ge\ \frac{4\sqrt3\,k}{T_0^{3/2}}\|e\|_{L^2(C)} .          \tag{3}
\]
Here \(P^\perp\) is the orthogonal projection onto the complement of the span of \(e^{ikt},e^{-ikt}\) in \(L^2(0,T_0)\). The norm in the denominator is positive since \(t e^{ikt}\) does not solve the homogeneous oscillator equation.

Project the interior equation onto the unit vector \(e/\|e\|_2\) to get \(b=v''+k^2v\), with \(b,v\) the projections of \(F,V\). The weak test extends from compact smooth spatial tests to \(H^1_0(C)\), so no smooth wall is required. Compact time support gives \(\widehat b(\pm k)=0\) and \(\widehat b'(k)=-2k\widehat v(k)=-2k\|e\|_2\). Thus \(b\) is in the range of \(P^\perp\), and its pairing with \(t e^{ikt}\) has magnitude \(2k\|e\|_2\). Cauchy–Schwarz proves the lower bound with the projection. Subtracting \((T_0/2)e^{ikt}\) bounds the denominator by \(T_0^{3/2}/\sqrt{12}\).

For equality choose \(b\) proportional to \(P^\perp(t e^{ikt})\), with the required complex pairing, extend it by zero, and solve the causal oscillator from rest. The two conditions \(\widehat b(\pm k)=0\) make its retarded sine convolution vanish for \(t>T_0\). The derivative identity fixes \(\widehat v(k)=\|e\|_2\). Taking \(V=v\widetilde e/\|e\|_2\) attains (3). Its spatial extension contributes only boundary force in addition to the displayed interior force. This pulse radiates nothing at any time and has frozen force \(L\widetilde e\) at frequency \(k\).

There is also an exact real-force version for the prescribed complex coefficient \(e=e_1+ie_2\). In the real time space project off \(\cos kt,\sin kt\), and let \(g_1,g_2\) be the resulting projections of \(t\sin kt,t\cos kt\), respectively. Their real Gram matrix \(G\) is positive definite, since applying \(\partial_t^2+k^2\) to \(t(a\sin kt+b\cos kt)\) gives \(2k(a\cos kt-b\sin kt)\). The minimum squared real bulk-force norm is
\[
            4k^2\sum_{i,j=1}^2 (G^{-1})_{ij}\langle e_i,e_j\rangle_{L^2(C)}.
\]
Indeed the projection \(B(t)\) of the real bulk force onto the real shell eigenspace is orthogonal in time to both original harmonics. The real and imaginary parts of its Fourier derivative impose \(\int g_i B=2k e_i\). The least-norm solution is \(B(t)=2k\sum_{i,j}g_i(t)(G^{-1})_{ij}e_j\). Its retarded shell oscillators return to zero after \(T_0\) by the same two moment conditions. Thus wall forces alone cannot achieve the specified preparation from rest while the field remains confined. An eternal monochromatic shell mode already has stored energy, and a transient obstacle experiment may radiate while building its field. The original nested traveling-wave pair remains possible.
