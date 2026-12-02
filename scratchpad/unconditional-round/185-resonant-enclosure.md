# A quantitative rival enclosure past the first disk resonance

Let a planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls lie in a disk of radius \(R\). Fix any one incident plane wave, let \(a=kR\), and write \(j=j_{1,1}\simeq3.8317\) for the first positive zero of \(J_1\). If \(a<j\), **every obstacle giving the same complex far field lies strictly inside the concentric disk of dimensionless radius \(42000/\epsilon^2\)**, where \(\epsilon=\min(1,j-a)\). The bound applies to unrestricted rivals. Here and below a dimensionless radius is a physical radius multiplied by \(k\).

The [rational verifier](185-resonant-enclosure.py) gives substantially smaller enclosures at selected electrical sizes. Each entry bounds the scattered pressure by a number strictly below one at and beyond the indicated radius. Only the outer radius is divided by \(k\) to return to physical units.

| Upper bound on \(kR\) | Certified outer radius in units of \(1/k\) |
|---:|---:|
| 2.5 | 400 |
| 3 | 900 |
| 3.5 | 4,200 |
| 3.75 | 53,000 |
| 3.8 | 320,000 |

The earlier second-eigenvalue argument gave a qualitative uniform enclosure for \(a<j\). Its earlier explicit estimate at \(a=2.5\) had 893 digits. The obstruction at the first resonance \(j_{0,1}\simeq2.4048\) is real: a native interior pressure moment can diverge while its exterior field converges. Here we isolate the possible low interior mode and use conservation of outgoing energy to estimate the few angular orders that matter far away. [Qualitative second-eigenvalue result](../../Schiffer_Ansh/scratchpad/one-wave-second-guard-threshold.md) · [Earlier numerical enclosure](166-first-mode.md) · [Divergent interior pressures](168-ground-moment.md)

## A comparison problem with a positive first mode

Scale to \(k=1\) and choose a reporting circle \(b>a\). Normalize angular measure by \(d\theta/(2\pi)\) and area by \(dx/(2\pi)\). On the circle introduce a real boundary operator \(P\), diagonal in the Fourier basis. For integer \(K\ge1\) write \(\beta=K/2\) and set
\[
 P_n=|n|+\tfrac12(K-|n|)_+,\qquad W_n=|n|+P_n .
\]
Use the quadratic form \(q(v)=\int|\nabla v|^2+\langle P\gamma v,\gamma v\rangle\) on the disk fluid with zero native wall trace. The boundary term preserves positivity of a minimizing ground state. Indeed its eigenvalues are
\[
 P_n=\beta+\int_{-\pi}^{\pi}
 (1-\cos nt)\,\frac{1+\cos Kt}{2(1-\cos t)}\,\frac{dt}{2\pi}.
\]
This follows from the finite trigonometric sum for \(\int(1-\cos nt)/(1-\cos t)=|n|\) with normalized measure. The associated difference-square energy decreases under taking absolute values. Trace compactness on the bounded domain and the ordinary Dirichlet energy give a ground state. We may choose it nonnegative, and it is positive in the connected fluid by the interior strong minimum principle. Its boundary trace has positive mean: zero trace on the whole circle would also give zero normal derivative by the eigenfunction boundary condition. The collar then gives a contradiction by continuation. Harmonic extension minimizes Dirichlet energy on the filled disk, so zero extension through the solid gives \(q(v)\ge\|\gamma v\|_W^2=\sum W_n|(\gamma v)_n|^2\).

For \(b<z<j\) suppose \(zJ_0(z)+(P_1-1)J_1(z)>0\). The filled disk's second eigenvalue for \(q\) exceeds \(\mu=(z/b)^2>1\). For order one the first radial Robin root satisfies \(tJ_1'(t)+P_1 J_1(t)=0\); its logarithmic derivative \(tJ_1'/J_1\) decreases up to \(j\), by the radial Green identity at fixed boundary trace. Higher angular orders have greater angular energy and at least the same boundary penalty. The second radial eigenvalue in order zero is at least the second Neumann radial eigenvalue \(j^2/b^2\). Zero extension gives the same lower bound \(\mu\) on the second eigenvalue with the obstacle present.

Write the physical field as a multiple of the first normalized real eigenfunction plus its volume-orthogonal complement \(v\) if the first eigenvalue is below \(\mu\); otherwise use \(v=U\). On the reporting circle denote the respective traces by \(H,V\), so \(f=\gamma U=H+V\). For incident \(p\) let \(g=(b\partial_r-T)p\), where \(T_n=b(H_{|n|}^{(1)})'(b)/H_{|n|}^{(1)}(b)\) is the outgoing derivative. Testing Green's identity by \(v\), using energy orthogonality and the second eigenvalue gap, gives
\[
       \|V\|_W\le A\|(T+P)f+g\|_{W^{-1}},
       \qquad A=(1-1/\mu)^{-1}.
\]
This comparison also holds when the first eigenvalue equals the forcing frequency.

## Estimate the Fourier tail before applying flux conservation

Take \(N\ge K-1\), \(2(N+1)-1>z^2\). Subscripts \(l,h\) denote orders \(|n|\le N,|n|>N\). Fix a free collar reaching from \(b\) down to \(b_0\ge a\), put \(\rho=b_0/b\), and write \(s=\log(b/r)\). The \(n\)-th coefficient of a first eigenfunction equals its rim coefficient times a real factor \(A_n(s)\) satisfying
\[
 A_n(0)=1,\quad A'_n(0)=P_n,\quad A''_n=(n^2-b^2\lambda e^{-2s})A_n .
\]
Positivity gives \(0<A_0(s)\le1+\beta s\) by concavity. For \(|n|>N\), the ODE coefficient is at least \((|n|-1)^2\) and \(P_n\ge|n|\), so \(A_n(s)\ge e^{(|n|-1)s}\). On every collar circle the mean bounds the modulus of every Fourier coefficient of the positive eigenfunction. Writing \(s_0=\log(b/b_0)\) and summing a geometric series therefore gives
\[
 \|H_h\|_W\le L |H_0|,\qquad
 L=(1+\beta s_0)
 \left[4\rho^{2N}\left(\frac{N+1}{1-\rho^2}+
                  \frac{\rho^2}{(1-\rho^2)^2}\right)\right]^{1/2}.
\]
The formula remains valid when the inner circle touches the obstacle by taking the collar limit. It is trivial when \(H=0\). The code replaces \(s_0\) by \((b-b_0)/b_0\).

Put \(M_n(t)=|H_n^{(1)}(t)|\). Nicholson's integral gives radial decrease and increase with order. The Hankel recurrence gives \(|H_{n-1}(b)/H_n(b)|\le1/(2(n-1)/b-1)\) when the denominator exceeds one. On high orders \(T_n+P_n=bH_{|n|-1}(b)/H_{|n|}(b)\), since the \(|n|\) terms cancel. Set
\[
 \delta=\frac{b}{(2N/b-1)W_{N+1}},\quad
 \kappa\ge\max_{|n|\le N}|T_n+P_n|/W_n,\quad \ell=1+L/\sqrt\beta .
\]
Thus \(\|V\|_W\le A(\|g\|_{W^{-1}}+\kappa\|f_l\|_W+\delta\|f_h\|_W)\).
From \(H_0=f_0-V_0\) and the preceding tail estimate,
\(\|f_h\|_W\le\ell\|V\|_W+L|f_0|\). If \(\ell A\delta<1\), substitution gives
\[
 \|f_h\|_W\le
 \frac{\ell A(\|g\|_{W^{-1}}+\kappa\|f_l\|_W)+L|f_0|}
 {1-\ell A\delta}.                                                    \tag{1}
\]

Let \(c_n\) be the scattered coefficients, \(w=U-p=\sum_n c_n H_{|n|}^{(1)}(r)e^{in\theta}\), and let \(S^2=\sum|c_n|^2\). For an incident unit plane \(\|p\|_W\le p_*=\sqrt{\beta+2b}\) by Parseval and the angular derivative. With \(\beta\ge b\), \(|T_0|\le\beta\), one has \(|T_n|\le W_n\) by recurrence and \(\|g\|_{W^{-1}}\le p_*+b/\sqrt\beta\). Also \(\|f_l\|_W\le p_*+\sqrt{W_N}M_N(b)S\) and \(|f_0|\le1+M_0(b)S\). Inserting these in (1) and adding \(p_*\) supplies explicit \(d_0,d_1\) with
\[
                      \|(\gamma w)_h\|_W\le d_0+d_1 S.                 \tag{2}
\]

For \(m\ge N\) use \(q_*=(1+2(m+1)/r)/(2(m+1)/b-1)<1\). The recurrence bounds the ratio of successive \(M_n(r)/M_n(b)\) for \(n\ge m+1\) by \(q_*\), since the corresponding rational function decreases in \(n\). The same bound applies to the ratios of \(1/M_n(b)\). Define
\[
       B=\frac{\sqrt2}{\sqrt{W_{m+1}}M_{m+1}(b)\sqrt{1-q_*^2}}.
\]
Cauchy–Schwarz and (2) bound the absolute high-order coefficient sum past \(m\) by \(B(d_0+d_1S)\). Their contribution at \(r\) is bounded by this quantity times \(M_{m+1}(r)\).

For incident angular coefficients \(a_n\) multiplying \(J_{|n|}\), \(|a_n|=1\), flux conservation on a free circle gives \(S^2=-\Re\sum\bar a_n c_n\). This also follows directly from the incoming/outgoing radial coefficients \(a_n/2,\ a_n/2+c_n\). The difference of fluxes is summed after the incident cancellation, and the cross series is absolutely convergent by the free collar. Thus, for \(D=\sqrt{2m+1}+Bd_1\), one has
\[
    S^2\le D S+Bd_0,\qquad S\le s_*=(D+\sqrt{D^2+4Bd_0})/2,
    \qquad |w(r,\theta)|\le M_{m+1}(r)s_*^2 .                         \tag{3}
\]
For \(r>m+1\), \(M_{m+1}(r)^2\le 2/(\pi\sqrt{r^2-(m+1)^2})\). Indeed set \(x=2r\sinh t\) in Nicholson's integral, use \(t\le x/(2r)\), and integrate \(K_0(x)\cosh((m+1)x/r)\). For \(0\le u<1\) this integral is \(\pi/(2\sqrt{1-u^2})\): insert \(K_0(x)=\int_0^\infty e^{-x\cosh v}dv\), integrate \(x\), and change to \(\sinh v\). The bounds in (3) then hold uniformly for all larger \(r\). If the scattered modulus is below one there, the native total is nonzero. A matching rival's radially farthest point would have zero native pressure by approach through its common exterior. This proves confinement. [Nicholson integral](https://dlmf.nist.gov/10.9.E30) · [Integral for \(K_0\)](https://dlmf.nist.gov/10.32.E9) · [Recurrences](https://dlmf.nist.gov/10.6)

## How the estimate depends on the second disk eigenvalue

For all \(a<j\) choose \(b=j-\epsilon/2,\ b_0=j-\epsilon,\ z=j-\epsilon/4,\ K=\lceil36/\epsilon\rceil,\ N=\lceil64/\epsilon\rceil,\ m=N+2\). The identity \((tJ_1)'=tJ_0\), with \(J_0\) negative and decreasing from \(z\) to \(j\), gives \(J_1(z)\ge (j-z)|J_0(z)|\). Therefore \(z|J_0(z)|/J_1(z)\le16/\epsilon<P_1-1\), and \(A\le16/\epsilon\). The verifier checks \(3<j<4\), \(J_0(11/4)<0\), \(|T_0|<6\) on \(5/2\le b\le4\) by endpoint radial monotonicity, and \(M_8(4)>1\).

Here \(s_0\le\epsilon/4\), \(1-\rho^2\ge\epsilon/8\), and \(\rho^N\le e^{-8}<1/256\). Hence \(L\le6/(5\epsilon)\), \(\ell\le1.3/\sqrt\epsilon\), and \(\delta\le8/N^2\) gives \(\ell A\delta<1/20\). We may use \(\kappa\le(\beta+6)/\beta<2\). Put \(Y=\sqrt{2N}M_N(b)\), which exceeds both \(p_*\) and \(p_*+b/\sqrt\beta\). Formula (1) now gives
\[
 \|(\gamma w)_h\|_W\le
 Y(1+S)\left[1+\frac{3\ell A+L/\sqrt{2N}}{1-\ell A\delta}\right]
 \le 100\,\epsilon^{-3/2}Y(1+S).
\]
For \(r\ge2(m+1)\), \(q_*\le6/N<1/2\). Across the three orders from \(N\) to \(m+1\), \(M_N(b)/M_{m+1}(b)\le(3/N)^3\). Therefore \(100\epsilon^{-3/2}YB<1/20\). By (3), \(S\le\sqrt{2m+1}+1\), and the sum of the absolute low and high contributions is at most \(3(m+1)M_{m+1}(r)\). Since \(M_{m+1}(r)^2<1/r\) here and \(9(m+1)^2\le9(68/\epsilon)^2<42000/\epsilon^2\), the claimed outer radius follows.

There is a uniform list-length consequence. All bounded nonzero chambers are inside the guard since outside it the common pressure never vanishes. For a list of length \(L_0\), the finite-list theorem and its chamber mode count require \(3\lceil\log_2 L_0\rceil\) modes through one. A square of side \(2G\) enclosing the disk of scaled radius \(G\) has at most \(\lfloor2G/\pi\rfloor^2\) such modes by separation of variables. In particular \(\log_2 L_0=O(\epsilon^{-4})\) independent of native shape, number of components and direction of incidence. The count remains much larger than the two modes sufficient for uniqueness at these radii. [Finite-list and chamber theorems](../../finite_list_short.tex)

Run the verifier with the Python standard library:

~~~sh
python3 -IB scratchpad/unconditional-round/185-resonant-enclosure.py
~~~

## A quantitative one-wave uniqueness test when the echo is weak

The same proof gives a singleton above the first resonance if the measured column is sufficiently weak. The strength used here is \(S=(\sum |c_n|^2)^{1/2}\), directly computable as \(\sqrt{\pi/2}\) times the angular root-mean-square of \(\lim_{t\to\infty}\sqrt t\,e^{-it}w(t/k,\theta)\), where the expression inside \(w\) denotes a physical radius. Translation does not change this norm. The program verifies:

| True \(kR\) at most | Sufficient upper bound on \(S\) for uniqueness against all rivals |
|---:|---:|
| 2.5 | \(5\cdot10^{-7}\) |
| 3 | \(10^{-18}\) |
| 3.5 | \(10^{-119}\) |

Fix the target guard radius \(r_*=3.83<j\) for these three rows. In (2) the actual \(S\) is now available. On the lower orders use \(\big(M_0(r_*)^2+2\sum_{n=1}^mM_n(r_*)^2\big)^{1/2}S\). For the rest bound the ratios \(M_n(r_*)/M_n(b)\) starting from their exact order \(m+1\) enclosures. The recurrence bounds these successive ratios by
\[
  q=\frac{2(m+1)/r_*+q_{r_*}}{2(m+1)/b-q_b},\qquad
  q_x=\min\{1,(2m/x-1)^{-1}\}.
\]
Use this at \(r_*\); radial monotonicity bounds all more distant evaluations. Together with (2), the resulting bound on \(|w|\) is an explicit constant plus an explicit multiple of \(S\), strictly below one at the tabulated values. Hence both the true obstacle and every rival lie in the guard. The third disk eigenvalue is \(j^2/r_*^2>1\), whereas a disagreement requires three modes through one. This proves the singleton assertions. The far-field thresholds are conservative. A qualitative weak-column theorem in the same second-eigenvalue regime preceded this calculation. [Earlier result, Experiment 4](../../Schiffer_Ansh/scratchpad/soft-planar-weak-column-topology.md)

There is a single explicit sufficient threshold for the full range \(a<j\). With \(\epsilon,b,z,N\) as above set
\[
 t=\left\lceil\frac{192+64\log(1/\epsilon)}{\epsilon}\right\rceil,\qquad
 S\le\frac{\epsilon^2}{1000(2t+1)t!}.
\]
Then a guard of radius \(z<j\) suffices. Indeed the estimates before (2) give
\(d_0\le450/\epsilon^2,\ d_1\le100\epsilon^{-3/2}\sqrt{2N}M_N(b)\):
use \(p_*\le6/\sqrt\epsilon,\ \|g\|_{W^{-1}}\le7/\sqrt\epsilon\) in (1).
For \(x\ge5/2\) the first two Hankel moduli are below one and the order recurrence gives \(M_n(x)\le n!\). Consequently \(d_1S<1\); the first \(2t+1\) scattered modes contribute at most \(\sqrt{2t+1}t! S<1/1000\). For \(n\ge8\), on \(b\le x\le z<4\),
\[
 x(\log M_n)'=-n+\Re(xH_{n-1}/H_n)\le -n+2.
\]
Thus \(M_n(z)/M_n(b)\le(b/z)^{n-2}\). Put \(u=b/z\le1-\epsilon/16\). The tail contributes at most
\[
       (d_0+d_1S)\frac{u^{t-1}}{\sqrt{(t+1)(1-u^2)}}.
\]
Here \((t+1)(1-u^2)>4\) and \(u^{t-1}<e^{-11}\epsilon^4<\epsilon^4/2048\), giving total modulus strictly below one. The same argument as for the table proves uniqueness.

For an arbitrary measured strength, the large enclosing disk above can still support many modes. Near and beyond \(j\), the comparison must also handle low interior modes that can change sign. These are the remaining barriers to applying this argument to the unconditional one-wave problem.
