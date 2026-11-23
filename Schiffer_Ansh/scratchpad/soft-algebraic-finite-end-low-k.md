# The logarithmic charge on finite Puiseux ends of soft planar algebraic ovals

Let a fixed analytic planar Jordan solid have an algebraic germ as its normalized exterior Riemann map. At all sufficiently small positive frequencies its **sound-soft** total field for any one traveling plane wave identifies both the true footprint and its label among arbitrary admissible componentwise soft or hard rivals. The positive threshold is uniform over incident directions. The rational-map case has a shorter [return-gradient proof](low-k-unmodified-ovals-unknown-rival-labels.md). Here a finite Puiseux end over the reflected infinity is allowed.

## 1. Static phases leave only the incidence diameter

Translate the conformal center to zero, so \(f(t)=at+O(1/t)\), \(a>0\), and normalize the incident phase by the translation. Put \(L=\log(1/k)\), \(a_k=(L+\log2-\gamma_E)/(2\pi)+i/4+c_D\), \(\gamma_k=a_k/|a_k|\), \(\eta_k=(4\pi |a_k|)^{-1}\). Denote by \(\mu\) the real unit equilibrium measure. The [augmented soft static layer inverse](soft-exterior-pointwise-low-frequency.md) gives the physical outgoing density
\[
     \sigma_k=-\mu/a_k+ik\sigma_1+O(k^2(1+L)^p)
\]
in \(L^2\), with a real zero-mass static \(\sigma_1\) for the linear incident potential. Indeed the harmonic function \(X=a\Re(\bar d\,t-d/t)\) vanishes on the unit circle and differs from the incident linear physical potential by \(O(1/|x|)\) at infinity. Its scattered part is a static single layer of zero mass, by the exterior/interior harmonic Dirichlet representation and the zero far constant. The boundary residual of the displayed expansion then has the stated bound by the Hankel kernel expansion, and the augmented inverse is uniformly bounded. Here and below \(p\) denotes an unimportant fixed log power. On any fixed regular compact continuation path inside the parameter disk and its endpoint neighborhoods the physical pullback is
\[
     \gamma_k U_k={\log|t|\over 2\pi |a_k|}+i k\gamma_k X
                           +O_{C^2}(k^2(1+L)^p).                         \tag{1}
\]
The static harmonic logarithmic Green function in the physical exterior is \(\log|t|/(2\pi)\). Formula (1) holds first on the real exterior and up to the analytic soft wall by elliptic estimates for the fixed physical layer expansion. Its propagation through a compact path follows from the characteristic Riemann formula: continue the separately exterior edge using the fixed single layer, use the soft zero-diagonal relation to supply the other edge, and use the two-axis Goursat formula to return to the physical diagonal. At \(k=0\) the kernel is one and all its endpoint derivatives start at order \(k^2\). The variable-dependent static log-charge and dipole terms consequently continue as the harmonic functions already displayed, by uniqueness of analytic continuation. On a compact path all analytic kernels and their fixed derivatives are bounded; the incident/scattered parts are bounded separately, and subtracting the two specified static terms leaves \(O(k^2(1+L)^p)\). One can use small complex endpoint neighborhoods before differentiating. Paths avoid geometric singularities and \(t=0\), with the exterior reflected coordinate of every inner point available. [Characteristic edge transfer](hard-rational-all-rivals.md)

On any inner closed patch off the incidence diameter, \(\nabla\log|t|\) and \(\nabla X\) are independent: in polar variables the angular derivative of \(X\) is \(-a(|t|-|t|^{-1})\sin(\theta-\arg d)\). Equation (1) therefore rules out a hard first contact there and its negative physical real phase rules out soft contact. At the initial unit wall both phases vanish, but one can divide their angular derivatives by \(s=\log|t|\), using the fixed \(C^2\) expansion and the exact soft trace. The angular derivative of \(X/s\) has the nonzero value \(-2a\sin(\theta-\arg d)\) at a starting mark strictly off the incidence diameter. The normalized determinant divided by \(s\) remains nonzero on a short inward collar, uniformly for a subsequence of \(d_k\to d\). Also \(\partial_s\Re(\gamma_k U_k)>0\) there. By the current and contact proof in the preceding note every distinct rival is strictly buried, so the chosen wall start is physically free.

Choose a regular compact connector in one open half of the parameter disk, followed by the straight ray \(t=\lambda/S,\ \lambda=i d,\ S\ge S_0\), avoiding all finite geometric singularities and derivative zeros. One may choose \(S_0\) sufficiently large that the tail is a single local Puiseux determination, with no further singularity or zero of \(f'\); the preceding path can avoid the finitely many preimages of such points. Slight changes within the half-disk handle any intervening singularity. If the reached determination has a pole at zero the source-winding obstruction of [the algebraic hard proof, §5](hard-algebraic-matched-end.md) applies with the true soft outer trace instead. A full sufficiently small Puiseux loop winds both physical characteristic coordinates in the same orientation around every rival source if no rival has been hit before the loop, so the true far column would be orthogonal to itself. Accordingly a first contact must occur on the regular compact connector up to that pole neighborhood, which (1) forbids. The rest of this note studies the finite, possibly branched end.

**What worked.** After the constant rotation \(\gamma_k\), the full logarithmic charge on every compact physical branch is real. The independent static dipole uses the minus sign in the reflected conformal coordinate appropriate to a soft wall. Their determinant is explicit and has no exceptional height other than the incidence diameter.

## 2. The two endpoint slopes on \(S_0\le S\le M/k\)

Write \(F(S)=f(\lambda/S)\to p_0\), \(H(S)=f^*(S/\lambda)\) on the reflected physical exterior sheet. For some \(\delta>0\) these satisfy \(F'=O(S^{-1-\delta})\), \(H=aS/\lambda+O(1)\), \(H'=a/\lambda+O(S^{-2})\); one can decrease \(\delta\le1\). The opposite physical edge has coordinates \(\bar H,\bar F\). Put
\[
   z_k={i d_k a\over 2\lambda}\longrightarrow {a\over2},\qquad w=kS .
\]
As in the hard proof let \(D_+=t'(S)\partial_t,\ D_-=\bar t'(S)\partial_{\bar t}\) at the true physical parameter point. Their sum is \(d/dS\) on the ray and equality of their moduli is necessary for Neumann contact. Let
\[
 B(S)=\int {H'(S)\over H(S)-\bar y}\,d\mu(y)
                  ={1\over S}+O(S^{-1-\delta}).
\]
For each fixed \(M\), uniformly on \(S_0\le S\le M/k\),
\[
\begin{split}
 D_+(\gamma_k U)&=-\eta_k B(S)-\gamma_k k z_k e^{z_k w}
                           +O_M(kS^{-\delta}+k^2(1+L)^p),\\
 D_-(\gamma_k U)&=-\eta_k \overline{B(S)}
                  +\gamma_k k\bar z_k e^{-\bar z_k w}
                           +O_M(kS^{-\delta}+k^2(1+L)^p).              \tag{2}
\end{split}
\]
Crucially the leading equilibrium derivatives in these two formulas are exact conjugates.

Here are the coefficient and error details. On a native edge with a fixed opposite exterior characteristic the physical squared source distance has the form \((z_0-y)(H(S)-\bar y)\). The derivative of the Laplace part of \(\Phi_k\) is \(-(4\pi)^{-1}H'/(H-\bar y)\). This expression is independent of the opposite anchor and its logarithmic sheet. Inserting the real leading charge gives \(+\eta_k B\) in the rotated scattered *known* edge derivative, and \(+\eta_k\bar B\) on the opposite known edge. The other density gives \(O(k/S+k^2(1+L)^p/S)\). From the small-argument Hankel kernel the derivative remainder is \(O(k^2(1+L+\log S))\) times the bounded density norm; this estimate is valid throughout the stated range since \(k^2 S\le M k\). Moving the fixed opposite anchor to the physical wall anchor changes the derivative only by \(O_M(k^2(1+L)^p)\). Indeed the fixed rectangular Riemann kernel endpoint derivative is \(O_M(k^2)\), the compact scattered anchored data are \(O(1)\), and the absolute known derivative integrated to \(S\) is \(O_M(1+\log S/(1+L)+k\log S+k^2(1+L)^pS)=O_M(1)\). There is no change to the displayed exact static \(B\). The same estimates hold on the opposite native edge.

The Dirichlet diagonal relation for the *scattered* field on the mixed characteristic square is \(G=-I\). Differentiate its Riemann formula on this curve. The missing edge derivative is minus the known edge derivative minus the derivative of the physical incident expression there, plus kernel histories. For the inner edge that incident derivative is
\[
 {ik\over2}(\bar d_kF'+d_kH')
       e^{(ik/2)(\bar d_k F+d_kH)}
       = k z_k e^{z_kw}+O_M(k S^{-\delta}+k^2).
\]
For the other edge it is \(-k\bar z_k e^{-\bar z_kw}+O_M(k S^{-\delta}+k^2)\). The swapped coefficients here come from the true, rather than conjugated, physical incident wave. The histories have kernels \(O_M(k^2)\): in the differentiated left-edge representation they contain either \(F'(S)[H(S)-H(T)]\) or \(H'(S)[F(S)-F(T)]\), or the version with a fixed opposite anchor, all bounded for \(S\ge T\ge S_0\). The entire Bessel kernels are bounded when \(k^2S\le Mk\). Fixed-prefix terms involving scattered data are \(O_M(k^2)\). The accumulated missing derivatives have bounded total variation up to \(S=M/k\): their direct projected incident variations cost \(O_M(kS)\), the known-edge variation is bounded as above, and Volterra Grönwall multiplies by \(e^{C_M k^2 S}=O_M(1)\). Thus substitution makes the histories \(O_M(k^2)\). Finally the reconstructed physical diagonal uses bounded endpoint characteristics \(F,\bar F\); its differentiated integral histories give \(O_M(k^2)\) times the bounded accumulated variations, and its incident derivative at the finite physical point is \(O(k S^{-1-\delta})\). Together these facts prove (2).

For every sequence \(S\to\infty,\ k\to0,\ kS\le M\), the imbalance of the squared leading moduli in (2) is bounded below by a positive constant times
\[
                {k\over (1+L) S}+k^3 S.                               \tag{3}
\]
The pure log squares cancel. The pure incident contribution is \(2k^2|z_k|^2\sinh(2\Re z_k\,w)\ge c k^3S\). The cross term is positive and \(\ge c_M k/((1+L)S)\) by \(SB\to1,\ z_k\to a/2,\gamma_k\to1\), uniformly in \(0\le w\le M\); at these limiting phases its coefficient is a positive multiple of \(\cosh(a w/2)\). The squared-error comparison costs \(O_M((\eta_k/S+k)(kS^{-\delta}+k^2(1+L)^p)+(kS^{-\delta}+k^2(1+L)^p)^2)\). This is little-oh of (3). To see the only possible scale issue, if \(S\le k^{-1/2}\) then \(\eta_k/S\gg k\) and the error divided by \(k\eta_k/S\) tends to zero. If \(S\ge k^{-1/2}\) then \(S^{-\delta}\le k^{\delta/2}\) and (3) is at least \(c k^2/\sqrt{1+L}\) by the arithmetic-geometric mean. Direct comparison gives the claim. Thus no hard first contact can escape into this regime.

In addition, along such sequences
\[
     {d\over dS}\Re(\gamma_k U)
              \le -c_M\big( ((1+L)S)^{-1}+k^2S\big).                  \tag{4}
\]
The logarithmic contribution is \(-2\eta_k\Re B\). With \(z_k=b+iv\), the real part of the combined incident *before* its negative sign is
\[
  2k\Re\{\gamma_k e^{ivw}[b\sinh(bw)+iv\cosh(bw)]\}.
\]
Here \(b\to a/2,\ v=o(1)\). The first term is \(\ge c_M k^2 S\); the possible negative part of the second is \(O_M(k|v|/(1+L)+k v^2w)\). The first of these is negligible compared to \(((1+L) S)^{-1}+k^2S\ge 2k/\sqrt{1+L}\), the second compared to \(k^2 S\). Errors from (2) are negligible relative to the same sum by the split at \(S=k^{-1/2}\). For bounded \(S\) on the fixed ray, (1) gives a strictly negative real value and strictly negative \(S\)-derivative for small \(k\). A sequence contradiction therefore makes (4), or just strict negativity of the derivative, uniform after a fixed sufficiently large \(S_0\) and small \(k\). Integrating from \(S_0\), where the real value is already negative, excludes soft contact throughout the bounded-\(kS\) regime.

**What worked.** Checking the two slopes separately with relative error only does not control the determinant when the leading equilibrium slopes dominate. Keeping their exact conjugacy cancels their squares, and the two remaining terms have the same sign at the transition \(kS\sim1/\sqrt{\log(1/k)}\).

## 3. The unbounded-\(kS\) regime

Put \(\sigma=\Re(z_k)k\), \(E=\exp((ik/2)(\bar d_kF+d_kH))\), so \(|E|=\exp(\sigma S+O(k))\). The weighted estimates on the derivative Volterra equation from [the finite hard-end proof](hard-algebraic-matched-end.md), §1, apply to the soft scattered problem after the following explicit changes. Its sign on the incident forcing and the given edge is reversed; absolute kernel bounds are unchanged by the soft reflection. Its compact scattered anchor field is now \(O(1)\) instead of \(O(k(1+L)^p)\), so the derivative of its corner-kernel contribution is \(O(k^2 e^{Ck\sqrt S})\), which is \(o(k e^{\sigma S})\) in the joint limit. On \(S_0\le S\le 1/k\) use the already proved **bounded total variation** of both the known and the missing scattered derivatives. Thus this entire early part costs at most \(C k^2 e^{C k\sqrt S}\) in a derivative history at \(S\ge 2/k\).

On \(S\ge1/k\) the given edge derivative, including a fixed anchor move, is bounded by \(C k e^{Ck\sqrt S}\). To see this directly at the separately exterior anchor, if \(k^2 S\le c\) use the log derivative \(O(1/((1+L)S)+k/S)\) and the small Hankel derivative remainder \(O(k^2(1+L+\log S))=O(k)\). The bound with a larger constant also holds on compact argument annuli \(c\le k^2 S\le C\). If \(k^2 S\ge c\), \(\partial_S(k\sqrt{(z_0-y)(H-\bar y)})=O(k/\sqrt S)\), and the fixed-sector, fixed-sheet Hankel derivative is bounded by a polynomial times \(e^{C k\sqrt S}\). Polynomial factors in \(k\sqrt S\) are absorbed by another such exponential. A finite rectangular Riemann transfer changes the anchor. Its terminal derivative kernel is \(O(k^2 e^{C k\sqrt S})\); integrate the early unit variation and the later \(C k e^{Ck\sqrt S}\) bound, obtaining \(O((k^2+k^3S)e^{C k\sqrt S})\). The factor \(k^2 S\) in comparison with \(k e^{C'k\sqrt S}\) is absorbed by increasing \(C'\). Fixed-prefix terms obey the same estimate.

The kernel multiplying the unknown edge derivative integrated at \(1/k\le T'\le S\) is bounded by
\[
 \begin{cases}
 C k^2 e^{C k\sqrt S}, & T'\le S/2,\\
 C k^2\{ S^{-\delta}+(S-T')S^{-1-\delta}\}
                  e^{C k\sqrt{(S-T')S^{-\delta}}}, & S/2\le T'\le S .
 \end{cases}
\]
These are the same differentiated rectangle bounds as in the hard-end estimate; they use the small difference \(F(S)-F(T')=O((S-T')S^{-1-\delta})\) in the second range. With weight \(e^{-\sigma(S-T')}\), their row norms are \(O(k)\) and \(O(k S^{-\delta})\), respectively, uniformly for sufficiently small \(k\) and large \(S\). The same bounds hold with half the growth weight. The kernel multiplying the given edge has size at most \(C k^2 e^{Ck\sqrt S}\), since its other same-coordinate difference stays bounded and every factor involving the large coordinate is accompanied by \(F'(S)\). Integrating the preceding known derivative estimates contributes only \(O((k^2+k^3 S)e^{C k\sqrt S})=o(k e^{\sigma S})\) in the joint limit \(kS\to\infty\). These bounds and contraction in the weighted sup norm give \(O(k e^{\sigma S})\) for the growing missing derivative on \(S\ge1/k\); on \(1/k\le S\le 2/k\) its initial uniform bound already follows from (2) and its derivation. Substitution into the same equation gives its leading value \(-E'+o(k e^{\sigma S})\). The opposite edge has decaying incident forcing and admits the smaller weight \(\sigma/2\).

In the final diagonal reconstruction both physical endpoint characteristics are bounded, their derivatives are \(O(S^{-1-\delta})\), and their history kernels start at \(O(k^2)\). The accumulated variations are \(O(e^{\sigma S})\), including the entire bounded early part. Thus the differentiated final histories cost \(O(k^2 S^{-1-\delta}e^{\sigma S})\). We arrive at
\[
   D_+U=-E'+o(k e^{\sigma S}),\qquad
                    D_-U=o(k e^{\sigma S}).
\]
In particular the two endpoint moduli differ by order \(k e^{\sigma S}\), excluding a hard contact. Integrating \(dU/dS=-E'+o(k e^{\sigma S})\) from \(M/k\) now gives \(U/(-E)\to1\) in the joint limit. Indeed for each \(\varepsilon\) take \(M\) so the derivative error on \(kS\ge M\) is \(\le\varepsilon k e^{\sigma S}\) at sufficiently small \(k\); its primitive costs at most \(\varepsilon (k/\sigma)e^{\sigma S}\). At \(M/k\), \(U,E\) are bounded for fixed \(M\) by the early total variation bounds. This excludes a soft contact as well. For each fixed sufficiently small \(k\) the same asymptotic holds as \(S\to\infty\): the upper-half weighted feedback norm tends to zero with \(S\), and the lower-half norm tends to zero exponentially because \(\sigma>0\). In particular the true parameter field is unbounded at this finite physical end.

If a same-column mixed rival existed along a sequence \(k_j\downarrow0,d_j\to d\), (1) excludes contact on each fixed compact prefix; on the finite end a complete contact-free ray is impossible for each fixed \(k_j\) by this divergence, since the physical images converge to \(p_0\) and the competitor solution is locally bounded up to its compact smooth walls. The resulting escaping contacts have either bounded or unbounded \(k_j S_j\). Sections 2 and 3 exclude both labels in both regimes. The pole alternative in §1 already forced compact contact. Compactness of directions gives a single threshold for every incidence. Together with the [hard-label argument](low-k-unmodified-ovals-unknown-rival-labels.md), this treats an arbitrary **unknown** homogeneous true label on a fixed algebraic Jordan wall and arbitrary labels on the competing components.

**What worked.** The logarithmic charge changes the early total variation from \(O(kS)\) to \(O(1+kS)\); splitting at \(S=1/k\) gives the same large-tail contraction after accounting for the additional \(O(k^2)\) forcing. Integrating the dominant complex exponential also treats directions varying with \(k\), for which its phase at very large \(S\) can oscillate. **Scope.** The proof uses a finite list of geometric branch points, or a path with the same regularity, and the Puiseux asymptotics of the reached finite end. It gives a shape-dependent positive threshold, not a numerical bound for an arbitrary input shape.

## 4. Numerical cross-check at the transition scale

The [standalone deterministic test](soft_matched_end_check.py) uses the smooth inverse-rational oval \(f(t)=0.4+(t-0.4+\sqrt{(t-0.4)^2-0.04})/2\), on the physical branch through infinity. It fits the genuine soft exterior solution by 40 interior monopoles, takes their two available exterior characteristic-edge derivatives, and reconstructs both missing edges by independent Dirichlet Volterra equations. For horizontal incidence it samples the two physical endpoint slopes and the field on \(t=i/S\). The following ratios divide the computed determinant and signed real derivative by those from (2) with \(B\) replaced by \(1/S\).

| \(k\) | \(kS\) | \(\Re(\gamma_k U)\) | determinant ratio | signed slope ratio |
|---:|---:|---:|---:|---:|
| .040000 | \(1/\sqrt L\) | −0.785470 | 0.991949 | 0.999687 |
| .010000 | \(1/\sqrt L\) | −0.823864 | 0.999259 | 0.999946 |
| .002500 | \(1/\sqrt L\) | −0.848751 | 0.999936 | 0.999990 |
| .000625 | \(1/\sqrt L\) | −0.866420 | 0.999994 | 0.999998 |
| .000625 | \(1\) | −1.213504 | 0.999997 | 0.999997 |
| .000625 | \(3\) | −3.754613 | 0.999999 | 0.999998 |

Increasing to 52 sources and 600 integration panels from 350 at \(k=.0025\) changed the displayed slope and determinant ratios by at most two units in the seventh decimal place. **What worked.** The two separately reflected characteristic edges give the predicted signs and relative sizes even where the logarithmic and incident contributions to the determinant balance. **Limit.** The slowly integrated field values change by up to \(1.3\,10^{-4}\) under this refinement and all the displayed numbers are floating-point checks. The uniform theorem rests on §§1–3.
