# A microscopic returning sector suffices, even when the global analytic collar is much thinner

Fix \(k\) in any positive compact interval, for example \(9\le k\le11\), and any incident direction. For all sufficiently large \(N\) the physical wall defined by the normalized exterior map
\[
 f_N(w)=w+\frac{1}{2N}w^{-N}
        +\eta_N\left[\exp\!\left(\frac1{w-p_N}\right)-1\right],\qquad
 h_N=e^{-N},\quad p_N=1-h_N,\quad
 \eta_N=\frac{h_N^2}{10}e^{-1/h_N}e^{i\pi/\sqrt2},
                                                                  \tag{1}
\]
is identified against all admissible planar sound-soft rivals by that single traveling plane. The integer threshold is common for the band and all incidences and is not evaluated numerically. The map has an essential singularity at inward depth \(O(e^{-N})\), while the proof uses a returning path of depth \(4/N\) on a different sector. The size of the return and the required control both shrink with \(N\). No ellipse or global Fourier continuation of the rough wall is used.

## Local sufficient conditions

Suppose normalized exterior conformal maps \(f_N\) of smooth filled Jordan hosts tending in Hausdorff distance to the unit disk satisfy the following at a sequence of marks \(\theta_N\to\theta_*\).

1. The conformal derivatives \(|w f_N'(w)|\) are bounded on a fixed exterior-side sector \(0\le\log|w|\le b,\ |\arg w-\theta_*|\le b\) for some \(b>0\). The reference disk's physical pulled-back conormal satisfies \(q(\theta_*)\ne0\). Wave parameters may converge along the sequence.
2. The rescaled charts
\[
        G_N(z)=N e^{-i\theta_N}
             [f_N(e^{i\theta_N+z/N})-f_N(e^{i\theta_N})]
\]
continue holomorphically to \(|\Re z|<10,\ |\Im z|<60\), and converge there locally uniformly to
\(G(z)=z+a(e^{-z}-1)\), where \(a=c e^{-i\pi/3}\), \(1/4\le c\le1/2\).

Then for all sufficiently large \(N\) in the sequence, every strictly buried rival is excluded.

To prove the field estimate, put \(V_N(x,\theta)=U_N(f_N(e^{x+i\theta}))\), \(x\ge0\). Its potential is \(k_N^2|e^{x+i\theta} f'_N(e^{x+i\theta})|^2\), uniformly bounded on the fixed local sector. Filled planar domain convergence provides the uniform physical \(H^1\) energy on a fixed reporting disk and smooth exterior convergence to the disk field. The images of the fixed sector are bounded by the derivative bound and exterior convergence of the normalized maps on a fixed outer arc. Conformal invariance gives a local gradient-energy bound on the parameter sector, and its zero lower trace gives an ordinary \(L^2\) bound there by the radial Poincaré inequality. The flat-boundary Laplacian \(W^{2,p}\) estimates on smaller sectors give \(C^{1,\alpha}\) compactness by two-dimensional Sobolev embedding and bootstrap. The native disk identifies every limit on \(x>0\). It follows that on every fixed compact scaled exterior rectangle
\[
       v_N(X,Y)=N V_N(X/N,\theta_N+Y/N)
                   \longrightarrow X q(\theta_*)\quad\text{in }C^1.
\]
Only the derivative upper bound is needed on this sector; no lower bound is needed for the estimate.

The scaled potential on real variables is \(P_N(X,Y)=k_N^2 |G_N'(X+iY)|^2/N^2\). Its analytic complex-angular extension is uniformly \(O(N^{-2})\) when \(X+iY\) and its reflected argument stay in compact subsets of the chart rectangle. To obtain wall Cauchy data for inward depth \(4\), fix real \(Y\) in a small interval about zero and use \(\eta=\Im Y\). On \(X\ge0,\ X+|\eta|<6\) the holomorphic angular translation satisfies
\[
   W_{\eta\eta}-W_{XX}=P_N(X,Y+i\eta) W,\qquad
   W(0,\eta)=0,\quad (W,W_\eta)|_{\eta=0}=(v_N,i\partial_Y v_N).
\]
The odd half-line wave formula, or the d'Alembert formula with its reflected source, bounds the solution and its \(X\)-derivative on strictly smaller triangles by the exterior \(C^1\) data and the bounded potential. In particular the derivative of the source integral uses only the two endpoint values on its characteristic interval. Thus \(\partial_X W(0,\eta)\to q(\theta_*)\) uniformly for \(|\eta|\le5\). These are genuine angular translates: the Cauchy–Riemann defect \(W_\eta-iW_Y\) solves the homogeneous wave equation with zero data since \(\partial_\eta P_N=i\partial_Y P_N\) and the exterior elliptic equation gives its second initial compatibility. Continuation for \(X=-r\), \(0\le r\le4\), now uses \(r\) as wave time in the same complex-angular plane, with zero initial field and derivative given by this continued wall pressure. The inward source integral divided by \(r\) is \(O(N^{-2})\) on these fixed triangles by the d'Alembert formula and iteration; the principal term is the average of the initial derivative on \([-r,r]\). Thus uniformly for \(0<r\le4\)
\[
             v_N(-r,0)/(-r)\longrightarrow q(\theta_*)\ne0.
\]
The analytic Cauchy germ at the original wall agrees on both sides by uniqueness. This rescaling uses the same local continuation identity as the ellipse sector proof, with constant harmonic limit and shrinking singularity-free neighborhood. [Local hyperbolic continuation](one-moving-arc-near-any-ellipse.md)

The interval \(z=-X,\ 0\le X\le4\), is regular for \(G\) since \(G'(z)=1-ae^{-z}\) does not vanish there. It is thus regular for \(G_N\), and starts transversely inward. Its endpoint has a physical *exterior* preimage in this very same rescaled chart, without comparing to a global bounding radius. Indeed put \(z_0=-4+ae^4\). Then \(\Re z_0\ge-4+e^4/8>2.8\), \(\Re z_0\le-4+e^4/4<9.65\), and \(|\Im z_0|<24\). On \(|z-z_0|=1/4\),
\[
       G(z)-G(-4)=(z-z_0)+ae^{-z},\qquad |ae^{-z}|<1/4.
\]
The entire disk used here lies inside the stated rectangle. Rouché's theorem first gives an exterior root of the limiting equation and then, by local uniform convergence with the same boundary margin, of \(G_N(z)=G_N(-4)\). The positive real part of that preimage places the physical endpoint in the actual unbounded exterior. A strictly buried matching sound-soft rival would therefore have a first zero at its own wall or the first return to the true wall along this nonzero path. This contradiction proves the criterion.

## Verification of the asymmetric family

For the map in (1), the \(w^{-N}\) perturbation has exterior difference Lipschitz constant at most \(1/2\). For two exterior points the exponential difference is bounded by \(e^{1/h_N}\) times the difference of their reciprocal shifts, by integration along the segment joining the reciprocal values. The latter difference is at most \(h_N^{-2}|w-v|\), so the added term costs at most \(1/10\). This proves exterior injectivity and nonvanishing of the derivative up to the wall. Its absolute size on the exterior is \(O(h_N^2)\). The Jordan solids converge to the disk, indeed between the concentric radii \(1\pm(1/(2N)+O(h_N^2))\). There is a unique nonzero finite essential singularity \(p_N\) and the conformal center is zero. A symmetry must fix the singularity under normalized rotation or reflection of the parameter, so a rotation must be trivial and the only possible reflection is in the real axis. That reflection would require real Laurent coefficients. Here the coefficient at \(w^{-1}\) is the nonreal number \(\eta_N\) for \(N>1\).

For any sequence of waves in the compact band pass to its limit. Pick \(\theta_*\) in a fixed short interval about \(\pi\) where the limit disk conormal is nonzero. The disk conormal cannot vanish throughout this interval by boundary Cauchy uniqueness. Choose \((N+1)\theta_N=\pi/3\bmod 2\pi\) with \(\theta_N\to\theta_*\). The exponential perturbation is uniformly bounded with all derivatives before multiplication by \(\eta_N\) on a fixed complex neighborhood of this remote arc. Its contribution to \(G_N\) therefore tends to zero on the whole rescaled rectangle. The other two terms explicitly give
\[
 N(e^{z/N}-1)+\tfrac12 e^{-i\pi/3}(e^{-z}-1)
                 \longrightarrow z+\tfrac12 e^{-i\pi/3}(e^{-z}-1).
\]
The exterior fixed-sector derivatives are uniformly bounded there. Both hypotheses hold. The connected disk nonzero exterior and planar chamber stability exclude protruding rivals along the same sequence and same-side contact identifies the connected wall. Compactness now gives the common \(N_0\). [Disk exterior and chamber stability](near-disk-rival-limits.md)

**What worked.** The exterior preimage was found inside the blown-up local chart. A singularity on another arc can lie exponentially closer to the physical wall than the required inward path, without interfering with the pressure estimate. The theorem applies to actual globally asymmetric physical walls beyond finite Laurent polynomials as well as to finite comparison lists.

**What failed.** Knowing only the Hausdorff size of the remote wall perturbation does not supply the local continuation or its approximately harmonic field. The independent local hypotheses on the marked sector supply those facts. Numerical values of the threshold degree are not established. [Global intermediate-amplitude Laurent estimate](intermediate-laurent-amplitudes.md)
