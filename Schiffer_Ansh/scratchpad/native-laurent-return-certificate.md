# Returns of a given exterior conformal chart, and why changing its parameter cannot produce one

Fix a planar soft analytic Jordan wall, one physical plane wave \(k,d\), and its **native normalized exterior conformal map**
\[
 f(w)=\alpha w+c+\sum_{j\ge1}b_jw^{-j},\qquad \alpha>0 .
\]
Let \(U(s,\theta)\) be the native exterior total field pulled back by \(w=e^{s+i\theta}\), and let \(q(\theta)=\partial_sU(0,\theta)\). The exterior far column and \(f\) determine the exterior values used below.

## 1. An artificial high harmonic gives an exact failed test

Let \(\psi\) be a holomorphic local circle reparametrization. On every connected symmetric collar where it is defined and nonzero, \(\psi^*(1/w)=1/\psi(w)\) by reflection and the identity theorem. Consequently the two characteristic coordinates of the reparametrized wall are just \((f(\psi(w)),f^*(1/\psi(w)))\). The Schwarz curve, including its analytic germs, is identical to the original one. At artificial critical points of \(\psi\) *both* coordinate derivatives vanish. At a genuine fold of the first coordinate of a native chart at \(w\) with \(0<|w|<1\), the second coordinate has nonzero first derivative \((f^*(1/w))'\), because \(f'\) never vanishes on the physical exterior. In particular a fold inserted into a parametrization cannot supply a distinct Helmholtz sheet of the same unmodified wall. A conformal automorphism of the full disk exterior that fixes infinity is only a rotation, fixed by the positive derivative normalization.

For a quantitative countertest take \(\psi_m(w)=w\exp(\epsilon(w^{-m}-w^m)/2)\), \(0<m\epsilon<1\). Its angle on the true circle is \(\Theta(\theta)=\theta-\epsilon\sin(m\theta)\). Conformal scaling gives the actual reparametrized pullback conormal \(q^\psi(\theta)=\Theta'(\theta)q(\Theta(\theta))\). At any grid angle \(\theta_0=2\pi j/m\), the radius \(e^{-T}\) with \(\epsilon\sinh(mT)=T\) maps back to precisely that starting point. But
\[
 q^\psi(\theta_0+iT)=[1-mT\coth(mT)]\,q(\theta_0).
\]
This is an actual analytic continuation along the segment when the original \(q\) continues far enough, e.g. any fixed analytic wall for the algebraically small \(\epsilon=m^{-P}\), \(P>1\), and large \(m\). There is already a zero of this shifted conormal at \(m^{-1}\operatorname{arcosh}(1/(m\epsilon))<T\). At return, the displayed multiple has size of order \(\log m\) for that scaling, even at marks with a uniformly nonzero physical \(q\). The putative shifted-conormal approximation used for a genuine native high mode therefore fails.

There is also a failure on the *outer* sampling collar. Along the matching outward ray \(\log|\psi_m(e^{s+i\theta_0})|=s-\epsilon\sinh(ms)\); it returns to the wall at \(s=T\) and then enters its interior. In particular the samples at \(s=2T\) do not all lie in the known exterior. At \(2T\) the radial correction is \(2T\cosh(mT)\), much larger than \(2T\). On a local collar where the original physical solution does continue, the reparametrized one is exactly its composition with \(\psi_m\); at an artificial return its value is again zero. This falsifies the proposed parameter shortcut by two independently visible estimates.

## 2. A directly checkable native geometry and one-wave pressure test

Fix \(T>0,\ L=2T\), with \(\sum j|b_j|e^{jT}<\infty\), for instance inside the true continuation radius of the supplied chart. Write \(\|a\|_\sigma=\sum_n e^{\sigma|n|}|a_n|\) for angular Fourier coefficients. Set
\[
 \begin{split}
 h(\theta)&=U(L,\theta)/L,\qquad V(s,\theta)=k^2|e^{s+i\theta} f'(e^{s+i\theta})|^2,\\
 J&=\int_0^L s\,\|V(s,\cdot)\|_{(L-s)/2}\,ds,\qquad
 D_T=2\alpha\sinh T+2\sum_{j\ge1}|b_j|\sinh(jT),\\
 E&=\sum_n|h_n|\left(1-\frac{|n|L}{\sinh(|n|L)}\right)
       +4\|h\|_0\,\frac{J+I_0(kD_T)-1}{1-J}.
 \end{split}
\]
The degree-zero multiplier is one. \(D_T\) bounds the distance between images of any two points on the same radial interval \(e^{-T}\le |w|\le e^T\). If \(J<1\), then
\[
 \boxed{\displaystyle
 \left|\frac{U(-r,\theta)}{-r}-h(\theta)\right|\le E,\qquad 0<r\le T.}
 \tag{1}
\]
Here the left side means the analytically continued physical germ on the parameter cylinder. The right side uses one known **exterior** physical field contour and the actual given wall coefficients. Fourier tails for a numerical application must be bounded, e.g. by exterior elliptic or analyticity estimates; point samples alone do not certify them.

For the proof use angular weights \(\sigma(s)=(L-s)/2\). In the strip \(0<s<L\), \((-\partial_s^2-\partial_\theta^2)U=VU\) with boundary data \(0,Lh\). For \(n\ne0\) its Dirichlet Green kernel is bounded by the half-line kernel and hence
\[
 G_n(s,t)\le \min(s,t)e^{-|n||s-t|},\qquad
 |\partial_sG_n(0,t)|\le e^{-|n|t}.
\]
The zero-mode inequalities follow directly. The integral operator on \(\sup_s\|U(s)/s\|_{\sigma(s)}\) has norm at most \(J\). The harmonic lift of \(Lh\) in the same norm is bounded by \(4\|h\|_0\). Indeed for \(s\ge L/2\) compare \(\sinh(|n|s)/\sinh(|n|L)\) with \(e^{-|n|(L-s)}\). For \(s<L/2\), putting \(x=|n|L\), the multiplier is at most \(xe^{3x/4}/\sinh x<4\), splitting at \(x=1\). Weighted contraction therefore gives the physical boundary conormal in the form
\[
 q_n=\frac{|n|L}{\sinh(|n|L)}h_n+e_n,\qquad
 \|e\|_T\le \frac{4J}{1-J}\|h\|_0,\qquad
 \|q\|_T\le \frac{4}{1-J}\|h\|_0 .
\]
This is the actual exterior solution: uniqueness on the unweighted class with norm \(\sup_s\|U(s)/s\|_0\) follows by the same contraction, and the regular physical solution is in that class. This derivation retains the radial moment of the coefficient, improving on a supremum of \(|f'|^2\). [Earlier weighted strip construction](soft-high-laurent-return-audit.md)

The exact characteristic integral for \(U(-r,\theta)/(-r)\) averages \(q(e^{-rv+i\theta})\), \(-1\le v\le1\), multiplied by \(J_0\) of a complex argument of modulus at most \(kD_T\). Here radial values of \(q\) are its Laurent continuation. Thus replacing the Bessel factor by one costs at most \([I_0(kD_T)-1]\|q\|_T\). In the remaining average the harmonic part has multiplier \(\sinh(|n|r)/(|n|r)\) times \(|n|L/\sinh(|n|L)\), between the latter factor and one. This proves (1), including the limit to \(r=T\) by continuity. The characteristic kernel works on a finite annulus for any holomorphic \(f\), via the scalar Helmholtz Goursat formula or by Laurent truncation and convergence on smaller annuli. [Exact Goursat formula, §5](soft-laurent-cusp-return.md)

Two geometric checks use (1):

* At a mark \(u=e^{i\theta}\) with \(|h(\theta)|>E\), a radial return beyond the original solid excludes every strictly buried rival. A sufficient coefficient test is \(\Re(\bar\eta f(ue^{-T}))>\max_{|v|=1}\Re(\bar\eta f(v))\) in some unit direction \(\eta\). An endpoint in any exterior component joined to the unbounded exterior works for a Jordan solid.
* For a return to the **same** physical mark, define \(A(z)=f(ue^{-z})-f(u)\). Choose \(\zeta\) and \(s>0\) with its closed complex disk lying in \(0<\Re z<T\). A checkable sufficient condition is
\[
 |A(\zeta)|+\tfrac12s^2
      \left(\alpha+\sum_{j\ge1}j^2|b_j|e^{j(\Re\zeta+s)}\right)
          <s|A'(\zeta)|.
\]
 Rouché gives one zero in that disk. Check \(|h(\phi)|>E\) on \(|\phi-\arg u|\le|\Im\zeta|+s\). The straight log path to that zero stays in the tested band. This rules out leaving \(u\) freely exposed to the unbounded common exterior. If a dense set of wall marks admits this check, no rival may omit part of the true solid: first inward entry from infinity would expose an open wall patch. A separate exterior exclusion is needed to identify the true solid against strictly containing rivals.

For both checks a putative rival field agrees with \(U\) under the pullback near the start. Its physical field continues along any portion avoiding the rival, including critical points of \(f\), by the ordinary pullback equation. A first encounter with the rival wall would contradict strict nonvanishing in (1). A return to the true Dirichlet wall therefore contradicts its zero physical value. The argument uses original boundary marks, and making the physical wall more oscillatory is unnecessary if its native coefficients already pass.

## 3. A mode-by-mode diagnostic and exponential-size native coefficients

To test an existing prominent native term \(b_m\), set
\[
       B=\alpha e^{2T}+\sum_{j\ne m}j|b_j|e^{jT}.
\]
The previous integral has the explicit bound
\[
       J\le k^2\left(2T^2 B^2+
          \frac{8}{9m}B|b_m|e^{mT}+\tfrac14|b_m|^2\right).
 \tag{2}
\]
Indeed the background derivative is bounded in the moving Fourier norm by \(B\). Its cross terms with the single order have bound \(2B m|b_m|e^{mT-3ms/2}\). The product of that order with its own conjugate is **constant in angle** and has magnitude \(m^2|b_m|^2e^{-2ms}\). Integrating each with weight \(s\) gives (2). This cancellation is unavailable for a reparametrization that has substantial growing and decaying angular sides.

One can lump an entire supplied high-order tail, with no loss of its derivatives. Split \(f=g+\sum_{n\ge N}b_nw^{-n}\), use \(B\) bounding the base derivative as above, and let \(S_\pm=\sum_{n\ge N}|b_n|e^{\pm nT}\). Then
\[
 J\le k^2\left(2T^2B^2+\frac{8B S_+}{9N}+\tfrac12 S_+S_-\right),\qquad
 D_T\le2TB+S_+
\]
where the last bound can replace \(D_T\) by this upper bound for the actual same-ray diameter. Each pair \(n,\ell\) in the squared tail carries \(e^{|n-\ell|T}\), with integrated derivative factor at most \(n\ell/(n+\ell)^2\le1/4\). Sum over \(n\ge\ell\) and its transpose to get the factor \(S_+S_-/2\). The cross terms with \(g\) integrate separately by (2). Thus a block of small coefficients may jointly give the necessary physical displacement, even when its high derivative norms make a sup-norm potential bound ineffective.

The global pressure estimate has a quantitative failure on a previously studied unmodified wall. For the asymmetric cubic \(f(w)=w+0.015e^{i\sqrt2}w^{-1}+0.46w^{-2}\) with \(k=6\), the earlier computed return used \(T=0.14\). The constant Fourier mode of \(V\) alone implies \(J\ge k^2\alpha^2 L^2/2=1.4112\). Thus (1) cannot certify that path, although direct numerical characteristic integration found it nonzero. In fact the sufficient pressure margin requires \(4J/(1-J)<1\), hence \(T<1/(\sqrt{10}k\alpha)\). This is a real limitation of the uniform norm test. [Original cubic computation](soft-laurent-cusp-return.md)

For example these estimates establish a stronger positive-strip approximation statement. Fix any native analytic base \(g\) and a compact family of single physical \((k,d)\) with \(0<k\le K\) and positive lower bound on \(k\). Choose \(A>\sup_{|u|=1}|u g'(u)|\) with strict margin. For sufficiently small **fixed** \(T>0\), and all sufficiently large \(m\), the native charts
\[
           f_m(w)=g(w)+ A T e^{-mT} w^{-m}
\]
have genuine same-point returns at every geometric mark within depth \(T\). At every parameter there is a mark from which the return is nonzero up to its terminal wall value, in the sense required for the buried-rival contradiction. The proof of (2) applies by splitting off the displayed added monomial even if \(g\) already has an order-\(m\) coefficient. These charts converge to \(g\) uniformly in every strip of width \(b<T\), including every fixed finite derivative there, while excluding all strictly buried rivals. The original base may or may not itself pass the test.

For a fixed \(T\) small inside the native collar, \(B\) for the base part stays bounded, while \(|b_m|e^{mT}=AT\). Hence \(J=O_K(T^2+T/m)\) and \(D_T=O(T)\) uniformly in \(m\), using the split just specified. The exterior \(h_m\) converges in \(C^1(S^1)\) to \(h_g(T)=U_g(2T,\cdot)/(2T)\) as \(m\to\infty\). This uses ordinary physical boundary perturbations tending to zero in all finite smooth norms, invertibility of the fixed truncated radiation problem, and elliptic estimates at the compact real band. As \(T\downarrow0\), \(h_g(T)\to q_g\) in \(C^1\) uniformly in the parameter family, hence in Fourier \(\ell^1\). Each physical \(q_g\) is nonzero somewhere by Cauchy uniqueness, and the minimum over the compact family of its maximum modulus is positive. The first term in \(E\) tends to zero uniformly by compact Fourier tails; the other terms are \(O_K(T^2+T/m)\) times bounded \(\|h_m\|_0\). Choose \(T\) first and \(m\) next, so each parameter has a short mark interval with the required strict pressure comparison. Exterior univalence persists by the Jordan degree and near-wall \(C^1\) convergence.

For the same-point geometry set \(w=ue^{-z}\), \(z=T+y/m\). The equation \(f_m(w)=f_m(u)\) becomes
\[
 e^y = u^m\frac{g(u)-g(ue^{-T-y/m})}{AT}+e^{-mT}.
\]
The reference value \(\lambda=u^m[g(u)-g(ue^{-T})]/(AT)\) has absolute value uniformly bounded between a positive constant and a constant strictly below one, by regularity and the choice of \(A\). On a fixed small disk around a logarithm of \(\lambda\) with imaginary part in \([-\pi,\pi]\), the local logarithm of the right side differs from that logarithm by \(O(1/(mT))\) and has derivative \(O(1/(mT))\), uniformly in \(u\). Contraction gives \(0<\Re z<T\) and \(|\Im z|\le(\pi+1)/m\). This fits the nonzero comparison on the selected mark interval. In particular the argument can return across a native analytic strip of fixed positive width, rather than requiring perturbations of merely algebraic size in the mode index.

For a single fixed analytic \(f\), Cauchy's estimate on any univalent analytic collar of width \(\rho\) gives \(|b_m|\le C e^{-\rho m}\). A supposed intrinsically dominant mode with outward displacement of order \(T\) at depth \(T\) needs \(|b_m|e^{mT}\gtrsim T\). For fixed collars and candidate depths bounded substantially below \(\rho\), this is incompatible with arbitrarily large \(m\) at any subexponential length scale. Independently, every regular native analytic wall has a positive univalent inner collar, on which no same-wall return can occur at all. The circle \(f(w)=\alpha w+c\) is the simplest countertest: it has no inward return at any depth. Thus the successful coefficient check is conditional geometry of the supplied Schwarz curve, and density on a positive-width analytic strip does not identify an unmodified wall by passing to the limit.

## 4. Finite original conormal data suffice for a localized certificate even when \(J\ge1\)

Choose \(T'>T\) within the coefficient convergence strip and a physical exterior sampling height \(L>T'\). In this section \(L\) need not equal \(2T\). Put \(\sigma(s)=T'(1-s/L)\), \(\beta=T'/L\), \(V_*=\sup_{0\le s\le L}\|V(s)\|_{\sigma(s)}\), \(h=U(L,\cdot)/L\), and \(A_*=\sup_{0\le s\le L}(\sum_n|U_n(s)|^2)^{1/2}\). These last two norms are of the native physical field on a compact **exterior** strip. Pick \(p\) with \(\mu=V_*/[(1-\beta)(p+1)^2]<1\). Then a valid conormal bound is
\[
 \|q\|_{T'}\le B_q:=
 \left(\sup_{x\ge0}\frac{xe^{\beta x}}{\sinh x}\right)\|h\|_0+
 \frac{LV_*}{1-\mu}\,[\sqrt{2p+1}e^{pT'}A_*+L\|h\|_0].
\]
Indeed freeze the actual, finitely many angular modes of \(U\) with \(|n|\le p\). Their weighted sum costs at most the displayed \(\sqrt{2p+1}e^{pT'}A_*\), which can be replaced by their sharper measured weighted sum on the outer strip. The high projection of the Dirichlet Green equation is a contraction in \(\sup_s\|\cdot\|_{\sigma(s)}\), since \(G_n(s,t)\le (2|n|)^{-1}e^{-|n||s-t|}\) and integration after paying the weight loss costs at most \(1/[(1-\beta)(p+1)^2]\). Its harmonic boundary lift costs \(L\|h\|_0\). The solution constructed in that space agrees with the true high modes by applying the unweighted contraction with the same frozen low modes. This argument avoids any nonresonance assumption on the entire strip. Finally use the derivative Green bound as in §2. The zeroth harmonic takes its usual limiting value.

The localized Goursat integral after angular conormal truncation at order \(N\) then has uniform absolute error for \(U(-r,\theta)/(-r)\) of at most
\[
  I_0(kD_{\rm path})\,e^{-(N+1)(T'-T)}B_q,\qquad 0\le r\le T.
\]
Here \(D_{\rm path}\) can use the actual local same-ray displacement bound on the tested path. Add \(I_0(kD_{\rm path})\sum_{|n|\le N} e^{|n|T}\epsilon_n\) for errors \(\epsilon_n\) in the finitely many real-circle Fourier coefficients. The remaining finite integrand, the geometric root and compact radial intervals then admit direct interval checking. In particular the cubic's failure of the global comparison in §3 is not an analytic barrier to checking its local numerical diagnostic. This note has not independently enclosed the cubic's native physical conormal to the necessary precision.
