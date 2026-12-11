# Every proper isolated puncture of a Laurent zero curve is meromorphic

Fix a finite Laurent exterior chart \(f\) of negative degree \(p\ge2\) and one prescribed traveling plane at \(k>0\). Write \(X=f(w),\ Y=f^\#(v)\) for the characteristic coordinates and \(U\) for the native total on the log cover.

Suppose on a whole punctured neighborhood \(0<|t|<\epsilon\) a pair of holomorphic nonzero functions \(w(t),v(t)\) satisfies the continued zero identities of both the measured wave and its reflected conjugate. The latter is the continuation of the complex conjugate on the real slice, with the opposite incident plane. Assume
\[
 |\log|w(t)||+|\log|v(t)||\longrightarrow\infty
                        \quad(t\to0).                                  \tag{1}
\]
In other words the end escapes every compact subset of \((\mathbb C^*)^2\). Then **both coordinates are meromorphic at zero**. This allows essential singularities of arbitrary order as inputs and arbitrary winding of the logarithmic lifts. An isolated puncture here means a conformal puncture of the parameter surface. It does not mean a punctured physical projection disk with no branching.

The proof needs the [characteristic estimates and finite-order end result](analytic-end-exclusion.md), [scale-by-scale lower bound and small-companion rectangles](small-companion-annuli.md), and [normalized Hankel multipliers](two-lift-compatibility.md).

## 1. A regular Bessel wave cannot stay small on unequal expanding disks

We use the following local test for the measured Bessel jump \(P\), valid for every nonzero regular compact-source Bessel potential. On a sequence of complex disks of radii tending to infinity, use coordinates \(q\) and
\[
  \xi=\sqrt{Y/X}=\xi_j e^q,\qquad R=k\sqrt{XY}=R_j e^{\beta q+o(1)},
                 \quad \beta\in\mathbb R\setminus\{0\}.
 \tag{2}
\]
Here the error tends to zero uniformly on every fixed compact set, \(r=|\xi_j|\to\infty\), and \(|R_j|/r\) grows at least as a fixed positive power of \(r\). Then \(|P(X,Y)|\le1\) cannot hold throughout every fixed compact subset for all sufficiently large \(j\). Roots and logarithms need only be chosen on the disks. No periodicity of \(R(q)\) is assumed.

Pass to a subsequence with convergent arguments of \(R_j\) modulo \(2\pi\). The model in (2) supplies a fixed open disk where \(-\pi/3<\arg R<-\pi/6\) modulo \(2\pi\). On it the outgoing Hankel term grows and the incoming term decays. Work in a fixed large rectangular box containing that disk and the rectangle
\[
           |\Re q|\le H+1,\quad |\Im q|\le T+2
\]
in its interior, with \(H,T\) fixed later. Let \(M=\min|R|\asymp|R_j|\) in the large box and \(N=\lceil A r\rceil\), \(A\) fixed sufficiently large. By Graf's formula write \(P=\sum b_n\xi^n J_n(R)\) with integer \(n\), \(|b_n|\le C B^{|n|}/|n|!\) and some \(b_n\ne0\). Divide by the growing factor \((2/(\pi R))^{1/2} e^{i(R-\pi/4)}\) in the fixed open disk, taking the indicated argument of \(R\). Using the multipliers of [the two-lift argument, §§2–4](two-lift-compatibility.md), the holomorphic sum
\[
      D(q)=\sum_{|n|\le N} b_n(-i)^n \xi^n E_{|n|}(R(q))
\]
is bounded by \(O(e^{-cN})\) there. Indeed the assumed bound on \(P\) after division and the decaying half cost \(e^{-c'M+O(r)}\) up to polynomial factors. For the tails use \((C r(1/n+1/M))^n\) for positive orders \(n>N\) and the same upper bound for negative orders of modulus \(n\). The approximation errors cost \(e^{-2N+O(r)}\). The positive \(c\) can be fixed independently of all sufficiently large \(A\).

The sum is bounded on the whole large box by \(e^{C r+o(N)}\) with \(C\) independent of \(A\). As in [the angular propagation argument](analytic-end-exclusion.md), a finite chain of three-circle inequalities makes it \(O(e^{-c_1N})\) on the indicated rectangle for some \(c_1>0\), choosing \(A\) sufficiently large after the boxes are fixed. We use only the analytic sum in this propagation.

Let \(m\) maximize \(|b_m|r^m\) over the included indices. Divide by \(b_m(-i)^m \xi^m E_{|m|}(R(q))\). Denote the terms with \(n>m\) by \(F_+\), those with \(n<m\) by \(F_-\), using these symbols for their respective sums. On the vertical line \(\Re q=0\) the result \(1+F_++F_-\) tends uniformly to zero. On a fixed sufficiently narrow vertical strip \(|\Re q|\le c_1/4\) it is exponentially small as well, since the maximum coefficient is bounded below by the contribution of one fixed nonzero \(b_n\), and \(|1/E_{|m|}|\le e^{o(N)}\).

### Controlling the ends of an angular integral without periodicity

The consecutive ratios of the multipliers and their reciprocals have modulus at most \(e^\eta\) with \(\eta=C N/M+e^{-N}\to0\), by the logarithmic derivative and derivative recurrence in the two-lift argument. In particular \(\eta\log N\to0\). For \(x=\Re q<-\eta\) we have
\[
                 |F_+(q)|\le (e^{-x-\eta}-1)^{-1}.
\]
For \(x>\eta\) the corresponding bound holds for \(F_-\) with \(x\) in place of \(-x\). Thus both sums are \(O(1/\eta)\) on \(x=\pm2\eta\), using the full sum for the opposite sign. The same holds on the intervening strip with \(|\Im q|\le T\). Indeed on the horizontal edges at \(\pm(T+1)\) the log moduli are at most \(C_2 N\) by the elementary term bounds. Use the harmonic majorant
\[
   \log(C_3/\eta)+
    2C_2 N\frac{\cos(x/(4\eta))\cosh(\Im q/(4\eta))}
                     {\cosh((T+1)/(4\eta))}.
\]
The second term tends to zero on the smaller strip.

Integrate \(1+F_++F_-\) along \(q=iy,\ |y|\le T\) against \((1+q^2/T^2)^2\,dy\). The constant contributes \(16T/15\). Move the \(F_+\) contour to \(x=-H\) and the \(F_-\) contour to \(x=H\). The two long sides together cost at most \(36 T/(e^{H-\eta}-1)\) for \(T\ge H\). On the short sides the weight is at most \(9x^2/T^2\). Between zero and \(2\eta\) in absolute real part the bound is \(O(1/\eta)\), and beyond that it is at most \(2/|x|\) for the chosen sign. Their combined cost is \(O((1+H^2)/T^2)\) as \(j\to\infty\). First take \(H\) large, then \(T\) large. The constant cannot be canceled, contradicting the uniform smallness on the vertical line. This proves the local test.

## 2. Rescaling the logarithms of a punctured end

Write \(z=1/t\). As in the finite-order argument remove integer winding, take holomorphic logarithms, and split their Laurent series:
\[
    g=\log w=a\log z+G(z)+A(1/z),\qquad
    h=\log v=b\log z+J(z)+B(1/z).
\]
Here \(G,J\) are entire, \(A,B\) holomorphic near zero, and the logs are the actual continued determinations. If the two entire functions are polynomials, [the finite-order end proof, §5](analytic-end-exclusion.md) leaves only the meromorphic case or a constant product. In the latter case a nonconstant essential exponential has sequences with \(|w|=1\) and \(|v|\) fixed, contradicting (1).

Suppose one entire function is transcendental. Let
\[
       u(x)=\log\max_{|z|=e^x}\max(|G(z)|,|J(z)|).
\]
This convex function has \(u(x)/x\to\infty\). Use the elementary increasing-slope rescaling in [the small-companion proof, §4](small-companion-annuli.md). There are \(x_j\to\infty\), slopes \(\lambda_j\to\infty\) and maximizing \(z_j\) on the corresponding circles such that \(u(x_j+y/\lambda_j)=u(x_j)+y+o(1)\) uniformly for bounded real \(y\). Set \(T_j=e^{u(x_j)}\). After subsequence and exchange of lifts if necessary, assume \(G\) attains the maximum. On \(z=z_j e^{\zeta/\lambda_j}\), uniformly on every fixed disk in \(\zeta\),
\[
      g/T_j\longrightarrow e^{i\theta+\zeta},\qquad
      h/T_j\longrightarrow c e^{i\theta+\zeta},\qquad |c|\le1.     \tag{3}
\]
Choose bounded starting arguments of \(z_j\), with a single fixed determination from the initial cover. This is possible since the analytic zero identity continues on the whole log cover of the punctured disk. To check (3), the entire parts have normal limits bounded by \(e^{\Re\zeta}\); multiply by \(e^{-\zeta}\) and use Liouville. The first constant has modulus one. The remaining terms are \(o(T_j)\). Derivatives also converge. On small disks about any fixed \(\zeta\) we can now use \(g\) as a coordinate, covering a disk of radius a fixed positive multiple of \(T_j\) around its central value. The derivative \(dh/dg\) tends uniformly to \(c\) after shrinking the disk. This follows by choosing the limiting exponential univalent on a larger disk and applying Rouché to a compact subdisk of its image.

We next force \(c=-1\).

* If \(c\) is nonreal, choose the phase in (3) so its first real part is positive and the second is zero. If \(c=0\) choose any positive first real part. If \(0<c<1\) choose both positive. In each case the first exterior coordinate grows exponentially in \(T_j\), dominating \(1+|v|+|v|^{-p}\). Moving \(g\) by a bounded imaginary amount supplies the incident growing direction, with sheet indices \(O(T_j)\). This contradicts [the exterior dominance estimate](analytic-end-exclusion.md).
* If \(c=1\), take the first real part positive. A diverging difference of log moduli at the chosen centers, even on a subsequence, gives the same contradiction in one of the two coordinates. If their difference stays bounded, the two coordinates are comparable and exponentially large. A bounded move in \(g\) makes \(XY\) positive real, since the derivative of its logarithm tends to 2. Both compact-source layer corrections and all their jumps are then \(O(|XY|^{-1/4})\) on bounded determinations. Even \(O(T_j)\) such jumps tend to zero, impossible since the product of the incident factors is one.
* If \(-1<c<0\), choose a strictly negative first real part. Then \(w\to0\) and \(1+|v|+|v|^{-p}=o(1/|w|)\). The available \(g\)-disks give graphs over every fixed log box around that small radius, with only \(O(T_j)\) turns. This contradicts [the small-companion test](small-companion-annuli.md) with the two characteristic names exchanged.

## 3. The opposite slopes and arbitrary logarithmic sheets

Use the phase \(e^{i\theta+\zeta}=i\) in (3). Move \(g\) by \(o(T_j)\) to its purely imaginary projection \(g_j^*\), and set \(D_j=\Re h(g_j^*)\). By (1),
\[
                |D_j|\to\infty,\qquad D_j=o(T_j).
\]
Pass to one sign, fix \(0<\epsilon<1/(2p)\), and recenter at
\[
             g_j=g_j^*-\epsilon D_j,\qquad v_j=e^{h(g_j)}.
\]
Since \(dh/dg\to-1\) uniformly, we have
\[
  \Re h(g_j)=(1+\epsilon)D_j+o(|D_j|),\qquad
  h(g_j+s)-h(g_j)=-s+o(1)
\]
uniformly on each fixed disk in \(s\). Both physical coordinates diverge. Their log moduli at \(s=0\), divided by \(|D_j|\), have limits
\[
 \begin{cases}
   (p\epsilon,1+\epsilon) & D_j>0,\\
   (\epsilon,p(1+\epsilon)) & D_j<0 .
 \end{cases}
\]
The corresponding complex log increments in \(X,Y\) are \((-ps,-s)+o(1)\) and \((s,ps)+o(1)\), respectively. Thus the increment \(q\) of \(\log\sqrt{Y/X}\) is \((p-1)s/2+o(1)\), invertible over every fixed disk for all sufficiently large \(j\), by Rouché on larger disks. Formula (2) holds with
\[
 \beta=
 \begin{cases}
   -(p+1)/(p-1)&D_j>0,\\
    (p+1)/(p-1)&D_j<0,
 \end{cases}
\]
and \(|R_j|/r=k|X(0)|\) has the required power growth.

Reduce the two logarithms at the center to bounded arguments by subtracting integral multiples of \(2\pi i\), and leave those subtractions fixed on each disk. Denote the resulting determination by \(U_0\). On every fixed disk the arguments for \(U_0\) are bounded, by constants depending on the disk. The actual zero identity is
\[
                           U_0=-m_j P,
\]
where \(m_j\) is the sum of removed turn counts, independent of \(s\). Define
\[
   \tau=(p+1)/2,\qquad
   M_j=\begin{cases}
         |v_j| & D_j>0,\\
         |v_j|^{-\tau} & D_j<0.
        \end{cases}
\]
We claim that \(\log(1+|m_j|)/M_j\to\infty\). Suppose to the contrary that \(\log(1+|m_j|)\le C M_j\) on a subsequence.

When \(D_j>0\) the \(Y\) variable is on the exterior end and \(|X|=o(|Y|)\). On every fixed disk the scattered term has log modulus at most \(o(M_j)\) by [the exterior estimate, §5.1](analytic-end-exclusion.md). The same holds for \(P\), directly from the regular Bessel bound \(O(1+\sqrt{(1+|X|)(1+|Y|)})\) in log modulus. At \(\Re s=-K\), by varying \(\Im s\) over a bounded interval, the incident plane has log modulus at least \(c e^K M_j\) somewhere, with \(c>0\) independent of fixed \(K\). Taking \(K\) large gives a contradiction.

When \(D_j<0\) the \(Y\) variable is on the inner end and \(|X|=o(1/|v|)\). Fix \(K,L>0\) and put \(\rho_j=e^{-K}|v_j|\). On each fixed log box
\[
       v=\rho_j e^\zeta,\qquad |\Re\zeta|\le L+1,\quad
                       -1\le\Im\zeta\le 2\pi+1
\]
we have a holomorphic graph over the logarithmic parameter, since \(h(g_j+s)-h(g_j)\to-s\) on compact sets. Choose the lift of \(\zeta\) relative to a bounded starting argument of \(v_j\). The graph obeys \(1+|w|+|w|^{-p}=o(1/\rho_j)\) uniformly there. The regular Bessel bound gives \(\log^+|P|=o_{K,L}(M_j)\). Consequently on the graph,
\[
                 \log^+|U_0|\le C M_j+o_{K,L}(M_j).
\]
Use [the graph propagation estimate, §§1–2](small-companion-annuli.md) for this bounded-argument determination. In each of the two ordered triangles, the integrand is unchanged and the prescribed graph value enters additively in the initial term of the integral equation. Thus its supremum incurs the same multiplicative bound as the initial data, with log cost \(o_{K,L}(\rho_j^{-\tau})\). Adjusting bounded logarithmic turns on returning to the fixed opposite coordinate costs the same on the log scale. For the fixed-edge supremum \(b\) of that note, this gives
\[
 c_0 \rho_j^{-\tau}\le b(\rho_j)\le
      C_1 e^{-\tau L}\rho_j^{-\tau}+ C M_j+o_{K,L}(\rho_j^{-\tau}),
\]
where \(c_0,C_1\) are independent of \(K,L\). Choose \(K,L\) so \(C_1e^{-\tau L}+C e^{-\tau K}<c_0\). This is impossible and proves the claim.

Finally \(\log^+|U_0|=O(M_j)\) on every fixed disk, with disk-dependent constant. For the exterior case this follows from the plane and correction bounds above. For the inner case use the characteristic rectangle from fixed coordinates. Its edges cost \(O(1+|X|)\) and \(O(|v|^{-\tau})\) in log modulus, with a further cost \(O(\sqrt{|XY|})=o(M_j)\) from the rectangle. Hence \(P=-U_0/m_j\) tends to zero on every fixed disk. This contradicts §1 and completes the proof.

## Consequence for a global continuation

If the lifted wall continues on a Riemann surface obtained from a compact connected Riemann surface by deleting finitely many points, and its map to \((\mathbb C^*)^2\) is proper, then the physical coordinates extend meromorphically across all those points. In particular the two physical functions are algebraically dependent. The [one-arc conclusion](no-algebraic-arc-on-any-distinct-principal-wall.md) excludes any such distinct wall. One can use the normalization of a closed irreducible projected curve carrying the wall germ, since its normalization map is proper and the zero identities lift by continuation to its universal cover.

This argument leaves open more general end structures, including annular ends of finite modulus and nonisolated ends of the normalizing surface.
