# A full logarithm in the planar one-wave list bound

Suppose the true sound-soft obstacle fits in a planar disk of radius \(R\). The walls are one-sided \(C^{1,\mathrm{Dini}}\) and the exterior is connected. Measure the exact complex far field of a single prescribed plane wave in all observation directions. Let \(L\) count all matching obstacles, \(O_F\) be the common unbounded component of nonzero total pressure, and \(H_F=\mathbb R^2\setminus O_F\). With \(A=\max(1,kR)\), an absolute constant gives
\[
             k^2|H_F|+\log_2 L\ \le\ C\,\frac{A^6}{\log(2+A)}.
\]
Only the true obstacle has a prescribed size. The previous estimate had the power \(1/8\) on the logarithm. The change is to test the **modulus of the scattered wave on each circle**. Wherever the total pressure is small, the scattered wave must have modulus close to one. The incident wave's angular oscillation then drops out of the estimate.

## Angular and current estimates used below

Scale \(k=1\), set \(d=(1,0)\), and write \(U=e^{ix_1}+w\). Let \(m=64\lceil(64A)^2\rceil\), \(t=r/m^2\), \(u=m\theta\) modulo \(2\pi m\), and \(W(t,u)=e^{-ir}w(r,u/m)\). All chambers are in \(r<Bm^2\) for an absolute \(B>1\). We use \(\eta=1/\log(2+m)\) and take \(m\) sufficiently large. The previously explicit sixth-power bound treats the bounded range of \(m\). Throughout, \(C,c\) denote absolute positive constants which can change between inequalities. [Coefficient and radius estimates](191-all-size-planar-list.md) · [Sixth-power area estimate](194-current-area.md)

For \(\eta/8\le t\le 2B\), the circle bounds are
\[
 |W|+|W_u|\le Ct^{-1/2},\qquad |W_t|\le C(1+t^{-7/2}),\qquad
 \int_{-\pi m}^{\pi m}|W|^2\,du\le C/t.                         \tag{1}
\]
In addition, for each fixed \(K_0\), for large enough \(m\), \(W(t,\cdot)\) is holomorphic on \(|\Im u|\le K_0/\eta\) with
\[
               |W(t,u)|\le C t^{-1/2}e^{|\Im u|}+1.              \tag{2}
\]
Here the orders \(|n|\le m\) have coefficient sum at most \(Cm\) and Hankel factors bounded by \(1/\sqrt r\). Their squared coefficient sum is at most \(Cm\), giving (1) by Parseval. The differentiated radial Hankel estimate gives the bound on \(W_t\). For the higher orders the factorial majorant at \(m+1\) is exponentially small in \(m\), and successive majorants decrease by a factor below \(1/2\) at \(r\ge2(m+1)\). Complexifying the angle costs \(e^{|\Im u||n|/m}\), so the first tail term is still exponentially small and the successive ratio stays below \(3/4\). The bounds hold on the stated range because \(\eta m^2/8>2(m+1)\) for large \(m\). [Radial Hankel estimate](192-angular-shadow.md) · [Differentiated tail](195-distant-walls.md) · [Derivation of (1)](192-logarithmic-area.md)

Let \(D_b\) be the union of the bounded nonzero chambers of the native field. Outside the native disk it agrees up to area zero with \(H_F\). There are two current estimates we need. Put \(s=r+x_1\). First, up to area zero,
\[
        D_b\cap\{r>\eta m^2\}\subset\{s>\eta m^2/2\}.             \tag{3}
\]
Indeed the quantitative phase-level argument gives \(|u|\le C\eta^{-7/2}\) in the signed forward coordinate at every nonisolated zero with \(\eta\le t\le B\). Its proof uses (1) on \(t_0/2\le t\le2t_0\): a zero at angular distance \(D=m\,\mathrm{dist}(\theta,2\pi\mathbb Z)\gg\max(1,t_0^{-7/2})\) would continue along its analytic phase level for \(K/t_0\) units of \(u\), with radial displacement in \(t\) of at most \(CK/D\). The modulus bound there persists on the original circle at level \(1/2\), contrary to the last bound in (1) for fixed large \(K\). This proof remains uniform at our \(\eta\) since \(1/\eta=o(m)\) and \(\eta^{-7/2}=o(m)\). Outside that forward sector paths to infinity can avoid the locally isolated zeros. In the sector \(s/r=1+\cos(u/m)\ge1\) for large \(m\). [Phase-level continuation with the constants](192-logarithmic-area.md)

Second, on the active region of (3),
\[
          \int_{D_b\cap\{s>\eta m^2/2\}} |U|^2\,dx
                        \le C m\eta^{-5}.                         \tag{4}
\]
For clarity, \(J=\Im(\bar U\nabla U)\), extended by zero off \(D_b\), has zero divergence by the weak Dirichlet equation on its chambers. Test it with \((s-\eta m^2/2)_+\) cut off beyond the guard. On its active part \(a=1+d\cdot e_r=s/r\ge\eta/(2B)\) and \(r\ge\eta m^2/4\). By (1), \(|\nabla w-ie_rw|\le C m^{-1}\eta^{-3/2}\), using \(\eta^{-2}\le m\) for the radial derivative. There
\[
 J\cdot\nabla s=a|U|^2+\Im\{\bar U(e_r+d)\cdot(\nabla w-ie_rw)\}.
\]
Integration, \(|e_r+d|\le2\), and Cauchy–Schwarz give an upper bound \(C m^{-2}\eta^{-5}|H_F|\) for the left side of (4). Use \(|H_F|\le Cm^3\). [Distributional test and original area bound](194-current-area.md)

## How much of one circle can have almost zero pressure?

We use the following one-variable estimate. If \(g\) is holomorphic on a neighborhood of the closed disk of radius 8 about zero, \(|g(0)|\ge3/4\) and \(\sup |g|\le e^K\) there, \(K\ge1\), then for \(0<\delta<1\)
\[
 \left|\{x\in[0,1]:|g(x)|\le\delta\}\right|
                      \le C\exp[-c\log(1/\delta)/K].              \tag{5}
\]
Jensen's formula bounds the number of zeros in the disk of radius 4, counted with multiplicity, by \(CK\). Choose \(3<b<4\) avoiding zero moduli, divide out the disk Blaschke factors for the \(n\) zeros in \(|z|<b\), and call the quotient \(q\). It is zero free there, \(|q(0)|\ge3/4\), and \(|q|\le e^K\) by the maximum principle. Harnack's inequality for \(1+K-\log|q|\) gives \(|q|\ge e^{-C_1K}\) on \([0,1]\). For zeros \(\alpha\) the individual factors have modulus \(b|x-\alpha|/|b^2-\bar\alpha x|\ge |x-\alpha|/5\).

Let \(E\) be the sublevel set in (5) and \(h=|E|>0\). The monic polynomial \(P(x)=\prod(x-\alpha)\) thus has \(\sup_E|P|\le5^n e^{C_1K}\delta\). When \(n\ge1\), choose the \(n+1\) successive mass quantiles \(x_j\in E\) from \(\min E\) to \(\max E\), so \(|x_i-x_j|\ge |i-j|h/n\). Lagrange interpolation of the leading coefficient gives \(1\le \sup_E|P|(n/h)^n2^n/n!\), and hence \(\sup_E|P|\ge(h/(2e))^n\). This bounds \(h\) by \(10e(e^{C_1K}\delta)^{1/n}\). If \(\log(1/\delta)>2C_1K\), use \(n\le CK\); the case \(n=0\) then has empty \(E\). For the remaining \(\delta\) the unit interval bound suffices. This proves (5) without a prefactor growing with the zero count.

Fix \(\eta\le t\le B\). Cut the angular circle at a point with \(|W|\le1/2\), which exists by (1), and consider the component intervals \(I=(a,a+\ell)\) of \(\{|W|>1/2\}\). Their total length is at most \(C/t\), and \(|W(t,a)|=1/2\), taking the cut at a strict sublevel point. On each interval take
\[
 g(z)=1-W(t,a+\ell z)\overline{W(t,a+\ell\bar z)} .
\]
This is holomorphic with \(g(0)=3/4\). From (2), on \(|z|\le8\),
\(\log^+|g|\le C(1+\ell+\log^+(1/t))\le C_B/t\), where \(B\) is fixed. Choosing \(K_0>8\sup_I(\ell\eta)\) with a fixed margin justifies (2) on these disks. For real \(u\), \(|U|\le m^{-1/4}\) implies \(\big|1-|W|^2\big|\le 3m^{-1/4}\), and such points lie in the component intervals. Apply (5) on each rescaled interval and sum the actual lengths. On the whole angular period,
\[
  \left|\{u:|U(m^2t,u/m)|\le m^{-1/4}\}\right|
                   \le (C/t)\exp[-c\,t\log m].                    \tag{6}
\]
Integrating with the physical area element \(m^3t\,dt\,du\) bounds the small-pressure area on \(\eta\le t\le B\) by \(Cm^3/\log m\). The remaining area of the bounded chambers there is at most \(Cm^{3/2}\eta^{-5}\) by (3) and (4).

## Returning to the inner circles

Take \(Q=4(m+1)\) and \(R_*=\eta m^2\). Test the restricted current with \(x_1\chi(r)\), where \(\chi\) rises linearly from zero to one on \([Q,2Q]\), remains one to \(R_*\), and falls to zero over \([R_*,2R_*]\). Its test gradient is uniformly bounded. The inner transition costs \(\int|J|\le Cm^2\): integrate \(\int|w|^2\,d\theta\le Cm/r\) and use a unit-width Helmholtz cutoff to bound the scattered gradient energy; the incident wave contributes the area of the transition. On the outer transition (3) and (4) bound the squared pressure integral by \(Cm\eta^{-5}\). Formula (1) bounds \(|\nabla U|\le C\eta^{-1/2}\) there, and the whole chamber area is at most \(Cm^3\). Cauchy–Schwarz bounds the cost of this transition by \(Cm^2\eta^{-3}\).

Write \(X=|D_b\cap\{2Q<r<R_*\}|\). On this middle annulus \(\nabla(x_1\chi)=d\). The scattered mass and gradient energy sum to at most \(E=Cm(R_*+1)\) by angular integration with the same Helmholtz cutoff. Expanding \(J\cdot d\) around the unit incident current thus gives
\[
          X\le C m^2(1+\eta^{-3})+C\sqrt{XE}+CE.
\]
Absorb the square root to obtain \(X=O(m^3/\log m)\). The inner disk \(r\le2Q\) has area \(O(m^2)\). Adding the outer estimate proves the area assertion. The finite-list comparison tree puts at least \(\lceil\log_2 L\rceil\) disjoint bounded chambers of a single candidate in \(H_F\), each of area at least \(2\pi j_{0,1}^2\) in scaled coordinates. Rescale area by \(k^{-2}\) and use \(m\asymp A^2\) to conclude. [Comparison tree](../one-candidate-carries-a-finite-list-path.md) · [Chamber volume](../../finite_list_short.tex)

## Why a single circle gives a logarithmic scale

One can have a long interval with outgoing modulus exponentially close to one using only the bandwidth and angular energy budgets. Here is an exact trigonometric-polynomial example on the same period. Take integers \(N\ge2\), \(m\ge 40N\), \(q=\lfloor m/N\rfloor\), and \(h=10\pi N\). Normalize the nonnegative periodic kernel
\[
       K(u)=c\left|\frac{1}{q+1}\sum_{j=0}^q e^{iju/m}\right|^{2N},
             \qquad \int_{-\pi m}^{\pi m} K=1 .
\]
Its degree is at most \(Nq\le m\). The unnormalized integral is bounded below uniformly: on \(|u|\le1\), after centering the phases the real part of the average is at least \(\cos(1/(2N))\), whose \(2N\)-th power is bounded below. On \(h/2\le |u|\le\pi m\) the modulus of the geometric average is at most \(\pi N/|u|\), by the sine formula. Integration gives \(\int_{|u|\ge h/2}K\le C5^{-2N}\) (equivalently \(2(h/2)5^{-2N}/(2N-1)\) before an absolute normalization factor). The periodic convolution \(V=\mathbf1_{[-h,h]}*K\) has \(0\le V\le1\), \(\int |V|^2\le2h\), and \(1-|V|^2\le C5^{-2N}\) on \([-h/2,h/2]\). At \(t=1/N\), the interval length and the energy both have order \(1/t\). This model satisfies the single-circle bandwidth and energy bounds. It supplies neither a scattering obstacle nor a matching pair. An improvement that rules out the last pair must use more of the physical wave or the geometry of a closed Dirichlet wall.
