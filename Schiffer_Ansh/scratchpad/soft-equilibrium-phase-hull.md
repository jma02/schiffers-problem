# The exact one-moment phase set for the three-dimensional equilibrium layer

Let \(k>0\), \(d\) be the prescribed incident direction, \(K\) a bounded admissible three-dimensional sound-soft solid, and \(\kappa=k\,\mathrm{cap}(K)/(4\pi)\), with \(\mathrm{cap}(B_r)=4\pi r\). Then
\[
             \boxed{\ \kappa\le0.360611\ }
\]
suffices to identify \(K\) from its single full complex far-field column against every admissible soft rival. The observation and the comparison use the same fixed frequency. The bound applies to arbitrarily long or disconnected true solids. Its improvement here concerns capacitary radius. The certificate uses only a scalar multiple of one explicit outgoing layer, the first moment of its wall phase, and the Yukawa bound of the [volume enclosure experiment](soft-capacity-volume-enclosure.md). Within these inequalities, optimizing both the complex scalar and the positive Yukawa parameter cannot certify \(\kappa=0.360612\).

## 1. The feasible set and its two-atom boundary

For \(M\ge0\) put
\[
 \mathcal W_M=\left\{\int e^{iX}\,d\eta:\ \eta\hbox{ a probability},\
                    X\ge0,\ \int X\,d\eta\le M\right\}.
\]
The distribution need not have bounded support. Replacing every phase by its representative in \([0,2\pi)\) preserves its exponential and decreases its first moment. Conversely all probability measures on \([0,2\pi]\) satisfying the moment bound are admissible. Thus \(\mathcal W_M\) is compact and convex. With \(p_M(0)=1\), define
\[
 p_M(x)=\min(1,M/x),\qquad W_M(x)=1+p_M(x)(e^{ix}-1),
                  \qquad 0\le x\le2\pi .
\]
Then \(\mathcal W_M=\operatorname{conv}\{W_M(x):0\le x\le2\pi\}\). Consequently the sharp centered radius for any given complex scalar \(\alpha\) is
\[
        \rho_M(\alpha)=\sup_{w\in\mathcal W_M}|1-\alpha w|
             =\max_{0\le x\le2\pi}|1-\alpha W_M(x)|.              \tag{1}
\]
For the residual in the question \(z=\int(1-e^{iX})\,d\eta\), the exact feasible set is \(1-\mathcal W_M\).

Each \(W_M(x)\) is realized either by a point mass or by atoms at \(0,x\) with weights \(1-M/x,M/x\). To prove these generate the whole set, maximize a supporting functional \(\mathbb E\cos(b-X)\), \(0\le b<2\pi\). Values \(x>b\) can be moved to \(b\), increasing the functional and saving moment. On \([0,b]\) write \(f(x)=\cos(b-x)\). If \(b\le\pi/2\), it is increasing and concave, so \(x=\min(M,b)\) attains the maximum. If \(b>\pi/2\), there is a unique \(r\in(b-\pi/2,b)\) with \(rf'(r)=f(r)-f(0)\). Indeed the left-minus-right derivative is \(x f''(x)<0\) on this interval, and the signs at the endpoints are opposite: \(b-\pi/2+\cos b>0\) and \(\cos b-1<0\).

The line from \((0,f(0))\) tangent at \(r\), followed by \(f\) on \([r,b]\), is the increasing concave majorant that gives the maximum. On \([b-\pi/2,r]\) the tangent dominates by concavity. On the preceding convex portion the line dominates at both ends. If \(b>3\pi/2\) there is also an initial concave portion up to \(b-3\pi/2\); there \(f\) decreases while the line increases. The majorant is attained at mean \(\min(M,b)\), either by a point mass on its curved portion or by a mixture of the two tangent-chord endpoints on its linear portion. This proves equality of all support functions. The \(M=0\) and \(M\ge2\pi\) cases give the singleton \(\{1\}\) and the closed unit disk respectively.

**What worked.** After accounting for the first moment, every worst complex modulus has a representative distribution using at most one nonzero phase. No spatial diameter bound enters. The physically attainable phase laws may satisfy more conditions than these two moment constraints.

## 2. A one-sided capacitary radius of \(0.360611\)

Write \(I(y)=e^{ikd\cdot y}\), \(N(x)=1/(4\pi|x|)\), \(G_k(x)=e^{ik|x|}N(x)\), and let \(\mu\) be the Newtonian equilibrium measure with \(p=N*\mu\). Use the outgoing trial field \(-\alpha\,G_k*(I\mu)\). At a regular wall point \(x\), the measure \(d\eta_x(y)=N(x-y)d\mu(y)\) has mass one, and the relative phase of its integrand is
\[
 X=k(|x-y|-d\cdot(x-y))\ge0,\qquad
 \int X\,d\eta_x=\frac{k}{4\pi}\int(1-d\cdot\widehat{x-y})\,d\mu(y)
 \le2\kappa.
\]
The boundary amplitude left for the outgoing correction is bounded by \(\rho_{2\kappa}(\alpha)\). The modulus of the trial is at most \(|\alpha|p\) in the exterior.

Take \(Q=2^{1/3}\pi\), \(t=\kappa/Q\), \(a=s^{-2}\) for \(s>0\), and put
\[
 D=1-(2+a)(1-e^{-s\kappa}),\qquad
 L_s(\kappa)=\frac{t[1+a(1-e^{-sQ})]}D .
\]
The existing Yukawa estimate for arbitrary Dirichlet trace bounds the correction throughout \(\{p<t\}\) by \(L_s(\kappa)\rho_{2\kappa}(\alpha)\) when \(D>0\). Thus it suffices that
\[
        |\alpha|t+L_s(\kappa)\rho_{2\kappa}(\alpha)<1.             \tag{2}
\]
The sublevel then contains no physical zeros, even after \(t\) is increased slightly by continuity. All rivals are confined to the complementary filled level whose volume is less than two ground-state ball volumes, giving equality by the one-wave two-eigenfunction discrepancy test. [Fixed-frequency volume and Yukawa comparison](soft-capacity-volume-enclosure.md)

At \(\kappa=0.360611\), choose \(s=0.933799\) and \(\alpha=1.0427993-0.2938224i\). The [integer interval calculation](equilibrium-phase-hull-check.js) proves \(|\alpha|<1.083403,\ \rho_{2\kappa}(\alpha)<0.468462\), and the left side of (2) is less than \(0.999992\). The same \(s,\alpha\) work for all smaller positive \(\kappa\) since \(t,L_s,\mathcal W_{2\kappa}\) increase with \(\kappa\) as long as \(D>0\).

The arithmetic calculation samples the two pieces of \(F(x)=|1-\alpha W_M(x)|^2\) separately at \(M=2\kappa\). For \(0\le x\le M\), \(|F''|\le2|\alpha|\). For \(x\ge M\) the identity \(W_M(x)=1+iM\int_0^1e^{ivx}\,dv\) gives \(|W'_M|\le M/2,\ |W''_M|\le M/3\); also \(|W_M|\le1\). Consequently
\[
 |F''|\le2|\alpha|^2(M/2)^2+2(1+|\alpha|)|\alpha|M/3<3.
\]
The maximum between consecutive nodes at distance \(h\) is at most the larger node upper bound plus \(3h^2/8\), by linear interpolation. The finite endpoint \(6.284>2\pi\) is harmless. All bounds use fixed-point integers with outward rounding, Taylor polynomials with absolute derivative remainder for real sine, cosine, and the decreasing exponential, and Machin's arctangent formula for \(\pi\).

**What worked.** The optimum exploits the asymmetric complex phase error. The numerical search predicts a threshold near \(0.36061147\). The rounded lower endpoint above follows from fully covering both phase intervals. It improves the unrecentered \(0.3268\) certificate by about \(10.3\%\).

## 3. Two extremal laws obstruct every scalar at \(0.360612\)

This is an upper limit for test (2), not an indistinguishable obstacle pair. At \(\kappa=0.360612\) the same interval certificate proves \(L_s(\kappa)>L_0=1.92397\) for every admissible \(s\). Indeed \(D\le0\) for \(s\le1/4\), using \(1-e^{-s\kappa}\ge s\kappa/(1+s\kappa)\), and for \(s\ge2\), using \(2e^{-2\kappa}<1\). On the intervening interval it suffices to show
\[
 G(s)=t[s^2+1-e^{-sQ}]
        -L_0[(2s^2+1)e^{-s\kappa}-s^2-1]>0.
\]
Here \(|G''|<32\). For instance the first term's second derivative has magnitude at most \(t(2+Q^2)\), and that of the bracket is bounded by \(4+8\kappa s+\kappa^2(2s^2+1)+2\). The script applies the \(32h^2/8\) interpolation bound, refining the mesh near the minimum.

Set \(w_1=e^{2i\kappa}\), \(w_2=W_{2\kappa}(3.62501)\). These are admissible phase laws. Let \(p_1=0.37441332,\ p_2=1-p_1\) and define
\[
 h_1=0.04876848246284-0.9988081023798i,\qquad
 h_2=0.80165313669052+0.59778611442538i .
\]
The script verifies
\[
 |h_j|<1,\quad L_0\left|\sum p_j\bar h_jw_j\right|<t,\quad
          L_0\sum p_j\Re h_j>1.000008 .
\]
For every complex \(\alpha\), the maximum of \(|1-\alpha w_j|\) dominates \(\sum p_j\Re[\bar h_j(1-\alpha w_j)]\). Therefore
\[
 |\alpha|t+L_s\rho_{2\kappa}(\alpha)
 \ge L_0\sum p_j\Re h_j
      +|\alpha|\left(t-L_0\left|\sum p_j\bar h_jw_j\right|\right)>1.000008 .
\]
This upper-limit certificate depends only on two concrete distributions and holds even if a different scalar is chosen for every trial value of \(s\). Monotonicity extends failure of (2) to larger \(\kappa\).

**What worked.** The lower and upper experiments put the optimum of the stated scalar and first-moment test in an interval of width \(10^{-6}\). **Where it stops.** The extremizing moment laws need not arise from the same physical conductor. Further improvements could use coupling of the wall distributions, a better correction operator, or different trial fields.
