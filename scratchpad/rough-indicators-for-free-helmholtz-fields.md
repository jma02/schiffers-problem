# Multiplying free Helmholtz fields by moving domain indicators

Let \(n\ge2\), \(h\downarrow0\), \(k=h^{-1}\), and \(D_h\subset B(0,R_0)\) be measurable. Write \(m_h=1_{D_h}\). Assume one of the following uniform perimeter bounds.

* In dimension two, \(\operatorname{Per}(D_h)\le C\).
* In dimensions \(n\ge3\), \(\operatorname{Per}(D_h;B(x,s))\le C s^{n-1}\) for all \(x\) and \(s>0\).

Both assumptions hold for bounded convex bodies, with constants depending only on \(n,R_0\). Let \(v_h\in H^2(\mathbb R^n)\) satisfy

\[
\|v_h\|_2\le C,\qquad \|(-h^2\Delta-1)v_h\|_2\le Ch .
\]

Then every fixed \(a\in C^\infty_c(\mathbb R^n_\xi)\) satisfies

\[
\big\|[a(hD),m_h]v_h\big\|_2\longrightarrow0,
\qquad D=-i\nabla. \tag{1}
\]

In particular, if \(a(hD)v_h=v_h+o_{L^2}(1)\), the same momentum cutoff recovers \(m_hv_h\) up to \(o_{L^2}(1)\). This applies to a fixed smooth localization of a free Helmholtz solution \(u_h\) with locally uniformly bounded \(L^2\) norm, and to each similarly localized component of \(h\nabla u_h\). Indeed, the interior Caccioppoli estimate, applied successively on nested neighborhoods to \(u_h\) and its derivatives, gives the requisite bounded semiclassical derivatives. Commutation of the spatial cutoff with \(-h^2\Delta\) costs \(O(h)\). These are the local frequency cutoffs used in the [convex silhouette theorem](convex-silhouettes-without-curvature-bounds.md).

## The sets changed by translation

For a fixed \(z\in\mathbb R^n\) put \(F_{h,z}=D_h\mathbin{\triangle}(D_h-hz)\). In dimension two the BV translation inequality gives \(|F_{h,z}|\le h|z|\operatorname{Per}(D_h)\). In any dimension its local version gives

\[
 |F_{h,z}\cap B(x,s)|
 \le h|z|\operatorname{Per}(D_h;B(x,s+2h|z|)) \quad(z\ne0).
 \tag{2}
\]

To see (2), smooth the indicator, integrate its directional derivative along segments of length \(h|z|\), and pass to the limit. Under the local perimeter bound, for every \(s\ge h/2\) the right side is at most \(C_z h s^{n-1}\). The set \(F_{h,z}\) lies in a fixed ball for fixed \(z\) and all sufficiently small \(h\).

For convex \(D_h\) the volume estimate also follows by slicing with lines parallel to \(z\). Each line section is an interval. The symmetric difference with its translate has length at most \(2h|z|\). The orthogonal projection of \(B(x,s)\) has \((n-1)\)-volume \(\omega_{n-1}s^{n-1}\). Thus the local volume estimate holds for every \(s>0\). The same slicing argument in each coordinate direction bounds \(|D_i1_{D_h}|(B(x,s))\) by \(2\omega_{n-1}s^{n-1}\), since an interval indicator has at most two jumps. Summing over \(i\) proves the stated uniform perimeter density, including for nonsmooth convex bodies.

## Concentration on a translated symmetric difference

Fix \(M\ge1\), and write \(\Pi_{k,M}\) for the orthogonal Fourier projector onto the Euclidean annulus \(||\eta|-k|\le M\) in ordinary frequency \(\eta\). Off this annulus,

\[
 |h^2|\eta|^2-1|=h\,\big||\eta|-k\big|(h|\eta|+1)\ge hM .
\]

Plancherel bounds \(\|(I-\Pi_{k,M})v_h\|_2\le C/M\). It suffices to show that \(\|1_{F_{h,z}}\Pi_{k,M}\|_{2\to2}\to0\) for each fixed \(M,z\).

**Dimension two.** The convolution kernel of the orthogonal projector is, up to a fixed constant, \(\int_{k-M}^{k+M}r J_0(r|x|)\,dr\) when \(k>2M\). The circle stationary-phase bound \(|J_0(t)|\lesssim(1+t)^{-1/2}\) gives

\[
 |K_{k,M}(x)|\lesssim_M k(1+k|x|)^{-1/2}
 \le C_M k^{1/2}|x|^{-1/2}.
\]

Write \(F=F_{h,z}\). For any \(x\), integrate over \(F\cap B(x,h^{1/2})\) using the full disk, and over its complement using \(|F|\le C_z h\). The two contributions to \(\int_F |K_{k,M}(x-y)|\,dy\) are each \(O_{M,z}(h^{1/4})\). Schur's test for \(1_F\Pi_{k,M}1_F\) and \(\Pi_{k,M}^2=\Pi_{k,M}\) yield

\[
 \|1_F\Pi_{k,M}\|_{2\to2}\le C_{M,z} h^{1/8}.
\]

**Dimensions \(n\ge3\).** For \(Eg(y)=\int_{S^{n-1}}e^{iy\cdot\omega}g(\omega)\,d\sigma(\omega)\), the weighted spherical extension estimate gives

\[
 \|Eg\|_{L^2(B(0,L),H\,dy)}
 \le C_\varepsilon L^{\alpha/(2n)+\varepsilon}\|g\|_2
 \quad (L\ge1,\ n/2<\alpha<n)
 \tag{3}
\]

whenever \(H\ge0\) and \(\int_{B(y,s)} H\le s^\alpha\) for every \(s\ge1\). Xiumin Du defines \(E\) for the unit sphere and the truncated paraboloid in §2, Definition 2.1 and the text immediately after it, and states (3) for both in Theorem 2.3(2), equation (2.4). Take \(\alpha=n-1\), which lies strictly in that range also for \(n=3\). The original Du–Zhang fractal restriction estimate appears in Corollary 1.7 in its paraboloid formulation. [Du, *Weighted Fourier extension estimates and applications*, pp. 3193–3194](https://ems.press/content/book-chapter-files/33240) · [Du and Zhang, *Sharp \(L^2\) estimates of the Schrödinger maximal function in higher dimensions*](https://arxiv.org/abs/1805.02775)

For \(k-M\le r\le k+M\), take \(H(y)=C_z^{-1}1_{rF}(y)\) with a sufficiently large constant. For \(s\ge1\), \(s/r\ge h/2\) and (2) gives

\[
 |rF\cap B(y,s)|=r^n|F\cap B(y/r,s/r)|\lesssim_z rh\,s^{n-1}\lesssim_z s^{n-1}.
\]

The support lies in \(B(0,C_z k)\). For \(w=\Pi_{k,M}v\) define \(g_r(\omega)=r^{(n-1)/2}\widehat w(r\omega)\), with unitary ordinary Fourier transform. Then \(\int\|g_r\|_2^2\,dr=\|w\|_2^2\). Fourier inversion in polar coordinates gives

\[
 w(x)=(2\pi)^{-n/2}
 \int_{k-M}^{k+M} r^{(n-1)/2} (Eg_r)(rx)\,dr .
\]

Minkowski's inequality, (3), the change of variables \(y=rx\), and Cauchy–Schwarz in \(r\) give

\[
 \|1_F w\|_2
 \lesssim_{z,\varepsilon} k^{-1/2+(n-1)/(2n)+\varepsilon}
 \int_{k-M}^{k+M}\|g_r\|_2\,dr
 \lesssim_{M,z,\varepsilon} k^{-1/(2n)+\varepsilon}\|w\|_2.
\]

Choose \(0<\varepsilon<1/(2n)\). In every dimension we may now send \(h\to0\) at fixed \(M,z\), then \(M\to\infty\), obtaining \(\|1_{F_{h,z}}v_h\|_2\to0\).

## The commutator and the flux

The convolution formula for \(a(hD)\), followed by a translation of the integration variable in the \(L^2\) norm, gives

\[
 \|[a(hD),m_h]v_h\|_2
 \le C_n\int |\check a(z)|\,\|1_{F_{h,z}}v_h\|_2\,dz .
\]

The inner norm tends to zero for each \(z\) and is uniformly bounded by \(\|v_h\|_2\). Dominated convergence proves (1).

For a flux application, let \(\theta\) be a fixed real smooth cutoff and suppose that \(v_h=\theta S_h\) and \(w_h=\theta hD_eS_h\) are localized in momentum to a compact set \(\Gamma\subset\{\xi\cdot e>c\}\), \(c>0\). Here \(D_e=-i\partial_e\), and localization means preservation to \(o_{L^2}(1)\) by smooth cutoffs equal to one near \(\Gamma\). Choose \(b\in C^\infty_c\) real with \(b(\xi)=\xi\cdot e\) near \(\Gamma\), using a cutoff that still equals one on \(\Gamma\). In this application \(w_h=b(hD)v_h+o_{L^2}(1)\) by the momentum localization of both fields and the \(O(h)\) spatial commutator. Equation (1) now gives \(m_hw_h=b(hD)m_hv_h+o_{L^2}(1)\). Moreover \(m_hv_h\) is still localized near \(\Gamma\). Plancherel therefore gives

\[
 \operatorname{Re}\langle m_hv_h,m_hw_h\rangle
 \ge c\,\|m_hv_h\|_2^2-o(1).
\]

Fields with disjoint compact momentum supports after spatial localization are likewise asymptotically orthogonal after multiplication by \(m_h\). These conclusions control the current over \(D_h\) using ordinary bounded Fourier multipliers.
