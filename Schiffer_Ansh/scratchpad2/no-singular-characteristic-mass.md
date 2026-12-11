# Both characteristic Green heights have absolutely continuous boundary measures

Fix any bounded planar \(C^2\) sound-soft obstacle \(K\) with connected exterior, allowing several components, \(k>0\), and one traveling incident wave. On any normalized complex joint-zero curve reached from a physical common zero arc, let \(z,w\) be the two characteristic projections on the universal covering disk, as in the [Green height construction](green-heights-and-arbitrary-planar-walls.md). If \(g\) is the exterior Green function with pole at infinity, then
\[
            g(z)=\mathcal P[g(z)_b],\qquad
            g(\bar w)=\mathcal P[g(\bar w)_b],
\]
where the subscript denotes radial limits almost everywhere and \(\mathcal P\) is Poisson extension on the disk. **Each singular part vanishes**, including for obstacles with analytic walls. There is no bounded-sheet, finite-degree or angular-ratio hypothesis.

The proof has two steps. For comparable large coordinates a nonreal radial phase is impossible on a common curve by continuation to a transition region of the Hankel product. For very unequal coordinates the incident exponential bounds the phase of the larger one. A positive superharmonic function joins the three estimates without requiring one coordinate to stay larger along an escape.

## 1. A pointwise exclusion on any common analytic branch

By a rotation and translation take the incidence along the positive horizontal axis and the origin in the interior of a material component. Write the two zero identities as
\[
             e^{ik(z+w)/2}=-W,\qquad e^{-ik(z+w)/2}=-\widetilde W .
\]
Here \(W,\widetilde W\) are the continuations of the outgoing layer and its conjugate. For a fixed \(M>0\) and \(0<\gamma<\pi/2\), consider
\[
 z=r\eta,\qquad w=r/\eta,\qquad
 e^{-M}\le|\eta|\le e^M,\qquad \gamma\le\arg r\le\pi-\gamma .
\]
At large \(|r|\) the source logarithm on component \(j\) is
\[
    \log(z-y)+\log(w-\bar y)=
       2\log r+2\pi i m_j+\log(1-y/z)+\log(1-\bar y/w),              \tag{1}
\]
where the two small logarithms have their branches at 1 and \(m_j\) is an integer constant on that source component. Let \(N=1+\max_j|m_j|\). We claim that **no points on one-dimensional joint-zero germs** in these ranges can have \(|r|\to\infty\) with \(N\le |r|^{1/4}\). The integers may vary arbitrarily between points.

If the isolated outgoing layer on a component is identically zero off that solid, discard it and its conjugate. Such a zero germ continues as zero. At least one active component remains by Rellich and the nonzero incident trace. Use just the active indices in \(N\) from now on. Their individual outgoing far amplitudes are linearly independent. Indeed if a combination is zero, Rellich and continuation make that combination vanish in the connected exterior. A layer with nonzero coefficient in the relation then extends across and throughout its own solid by the other layers. It becomes an entire outgoing solution, hence zero. This contradicts activity. The same independence holds for the conjugate layers with incoming radiation.

Use the large \(r\) variable with \(0\le\arg r\le\pi-\gamma/2\). The logarithmic increment in (1) changes the order-zero Hankel functions by
\[
 H^{(1)}_0(e^{im\pi}x)=(1-m)H^{(1)}_0(x)-mH^{(2)}_0(x),\qquad
 H^{(2)}_0(e^{im\pi}x)=mH^{(1)}_0(x)+(1+m)H^{(2)}_0(x).
\]
This is the logarithm term in \(Y_0\), or [DLMF §10.11](https://dlmf.nist.gov/10.11). With the component multipliers so obtained, the two scattered waves have the form
\[
 \begin{split}
 W&=N r^{-1/2}(e^{-ikr} A(r,\eta)+e^{ikr} B(r,\eta)),\\
 \widetilde W&=N r^{-1/2}(e^{-ikr} C(r,\eta)+e^{ikr} D(r,\eta)).
 \end{split}                                                        \tag{2}
\]
The four coefficients are holomorphic and uniformly bounded on each fixed compact angular annulus in this sector for \(|r|\) large. In fact uniformly in those variables
\[
 A(r,\eta)=\sum_j (-m_j/N) A_j(\eta)+O(1/|r|),\qquad
 C(r,\eta)=\sum_j ((1+m_j)/N) C_j(\eta)+O(1/|r|).
\]
For each of the families \((A_j)\), \((C_j)\), the leading angular functions are linearly independent. To see the estimates, on the small-log branch the distance to \(y\) equals
\[
 r-\tfrac12(y/\eta+\bar y\eta)+O(1/|r|).
\]
Apply the two Hankel expansions [DLMF (10.17.5)–(10.17.6)](https://dlmf.nist.gov/10.17) on their common sector strictly inside \(-\pi<\arg r<\pi\), factoring the displayed exponentials out of the exact layers. The incoming term for a given density has the opposite angular sign in its Fourier integral compared with the outgoing term, which replaces \(\eta\) by \(-\eta\) up to a common nonzero constant. Independence follows from the preceding argument. This also verifies holomorphy on \(\mathbb C^*\) of the leading angular functions.

If all active \(m_j\) vanish, \(A=0\) exactly. If all are \(-1\), \(C=0\) exactly. In either case \(N\) is bounded and \(W\widetilde W=O(1/|r|)\) in the upper sector, contradicting the product identity \(W\widetilde W=1\).

Suppose now that the claimed sequence of points does exist. Index it by \(l\), denote the initial radial magnitude by \(R_l\), and pass to a subsequence with angular parameter tending to some \(\eta_*\ne0\) and both normalized integer vectors converging. Both vector limits are nonzero. Indeed this is immediate if \(N_l\to\infty\), and for bounded integers it follows from the two cases just excluded by taking a constant subsequence. Thus \(A,C\) tend as \(l\to\infty,\ |r|\to\infty\) to holomorphic functions \(A_*,C_*\), neither identically zero. Set \(G=A_* C_*\). Multiply the product equation by \(r e^{2ikr}/N_l^2\). It becomes
\[
                (A+e^{2ikr}B)(C+e^{2ikr}D)
                          -r e^{2ikr}/N_l^2=0 .                    \tag{3}
\]
At the initial points this forces \(G(\eta_*)=0\). Take a small closed \(\eta\)-disk about \(\eta_*\) inside \(\mathbb C^*\), isolating this zero, with \(|G|\ge b>0\) on the circumference.

## 2. Moving to the product transition

Let
\[
              y_l=\frac1{2k}\log(R_l/N_l^2)+C_0
\]
with \(C_0\) a large fixed positive constant. Then \(y_l\to\infty\) and \(y_l=O(\log R_l)\). Use the connected open radial region
\[
 R_l/2<|r|<2R_l,\qquad 0<\arg r<\pi-\gamma/2,\qquad \Im r>y_l-2 .
\]
For large \(l\) it contains the initial point and the disk \(|r-(R_l+i y_l)|<1\). It is connected by circular arcs to the positive imaginary axis. On the whole region \(|r e^{2ikr}/N_l^2|\le 2e^{4k-2kC_0}<b/4\), and \(e^{2ikr}=o(1)\). Rouché's theorem makes (3) a proper finite covering with possible branching over this radial region, of positive degree in the chosen angular disk. This use of continuation takes place entirely in the large-coordinate region with the integers held fixed.

At every radial value there is a root in this disk satisfying the first incident identity as well. Indeed take the product over the angular roots counted with multiplicity of \(e^{ikr(\eta+\eta^{-1})/2}+W\). This product is holomorphic in \(r\) by the elementary symmetric functions of the roots, or by contour power sums and holomorphic matrix calculus. It vanishes on an open subset because the starting point is on a joint analytic germ and the projection cannot be constant by finiteness of the fibers of (3). Hence it vanishes identically. The second incident identity then follows from (3).

On the translated unit disk \(r=R_l+i y_l+\xi\), pass to a subsequence with \(e^{2ikR_l}\) converging. The limiting equation is
\[
                        G(\eta)=c\, e^{2ik\xi},\qquad
                   |c|=e^{-2k C_0}>0 .                            \tag{4}
\]
At some interior \(\xi\) all roots in the chosen disk are simple by avoiding the finitely many critical values there. On a smaller open disk they and the corresponding roots of (3) are separate holomorphic functions of \(\xi\), with local uniform convergence by contour integration. For each sufficiently large \(l\), at least one branch satisfies the incident identities throughout the smaller disk by the zero product. Retain the same branch index along a subsequence. Formula (2) bounds both incident exponentials by \(C N_l |r|^{-1/2}e^{k y_l+k}=O(1)\) there. Since \(r/R_l\to1\), the limiting angular branch must satisfy
\[
                            \Im(\eta+\eta^{-1})=0 .
\]
Holomorphy forces it to be constant, contradicting (4). This proves the pointwise claim of Section 1. In particular no information on the multiplicity, location or possible coincidence of the zeros of the two leading amplitudes was needed.

## 3. Pasting three harmonic barriers

Use the material centers \(a_j\), positive radii \(\rho_j\) and analytic logarithms \(u_j,v_j\) from the [Green height argument](green-heights-and-arbitrary-planar-walls.md), with \(a_1=0\). Write
\[
 u=u_1,\quad v=v_1,\quad t=(u+v)/2,\quad s=(u-v)/2,\quad
 T=\Re t,\quad S=\Re s,\qquad
 P=\sum_j\big(\log|1+u_j|+\log|1+v_j|\big).
\]
Then \(T>|S|\), \(z=\rho_1 e^u,\ w=\rho_1 e^v\), and \(P\) is positive harmonic with absolutely continuous boundary measure. As in the layer bound there,
\[
                  |\Im(z+w)|\le C(e^T+1+P).                      \tag{5}
\]
In the comparable large-coordinate region (1) gives \(\log N\le C+P\), by comparison of the source logarithms with the centered ones. Work on the open set
\[
                        O=\{h=T-8P-A_0>0\}
\]
for \(A_0\) sufficiently large. Fix a large \(M>3\), increasing \(A_0\) after fixing \(M\). The following three estimates hold, with distance to the real lattice \(\pi\mathbb Z\).

* On \(|S|<M+1\), \({\rm dist}(\Im t,\pi\mathbb Z)<1/20\). Otherwise choose the sign of \(r=\pm \rho_1 e^t\) to have argument in \([1/20,\pi-1/20]\), with \(\eta=\pm e^s\). The estimate on \(N\) gives \(N\le |r|^{1/4}\), contradicting Section 1 for sufficiently large \(A_0\).
* On \(S>M\), \({\rm dist}(\Im u,\pi\mathbb Z)<1/20\) by dividing (5) by \(\rho_1 e^{T+S}\) and taking \(M\) large.
* On \(-S>M\), \({\rm dist}(\Im v,\pi\mathbb Z)<1/20\) by the same estimate.

On each of the three open regions let the corresponding nearest lattice points be \(c,d,e\), respectively, locally constant. Use there the harmonic functions
\[
 \begin{split}
 L_0&=\Re\big[(t-ic)^2+2(t-ic)B\cosh(2s)\big],\qquad
                     B=M/(2\cosh(2M)),\\
 L_+&=\Re (u-id)^2,\qquad L_-=\Re (v-ie)^2 .
 \end{split}
\]
All are at least \(T^2/2\) on their respective regions when \(A_0\) is large. On either overlap \(\Im s\) is within \(1/10\) of the lattice, so \(\cos(2\Im s)\ge\cos(1/5)\). Uniformly on the overlap,
\[
       L_0-L_\pm
          =2T\{B\cosh(2S)\cos(2\Im s)-|S|\}+O_M(1).
\]
At \(|S|=M\) the expression in braces is at most \(-M/2\). At \(|S|=M+1\) it is strictly positive with a fixed margin for large \(M\), since \(\cosh(2M+2)/\cosh(2M)\to e^2\). Thus in neighborhoods on the overlap side of each interface the smaller function agrees with the function on the adjacent single region. Taking the minimum in the overlaps pastes a positive superharmonic function \(L\ge T^2/2\) on all of \(O\). Neither the lattice points nor a dominant coordinate need be fixed globally.

## 4. Removing the singular mass

On \(O\) form \([h-\epsilon L]_+\) and extend by zero outside \(O\). This bounded subharmonic function is at most \(T\) everywhere and at most \(1/(2\epsilon)\) since \(L\ge T^2/2\). Its radial upper limits are bounded by the integrable radial boundary values \(T_b\) almost everywhere. The Poisson inequality on concentric disks followed by reverse Fatou gives \([h-\epsilon L]_+\le\mathcal P T_b\) on \(O\). Send \(\epsilon\) to zero, obtaining throughout the disk
\[
                       T\le 8P+A_0+\mathcal P T_b .
\]
The right side has absolutely continuous representing measure. Positivity of the harmonic difference proves the same for \(T\), hence for the two positive functions \(\Re u,\Re v\) separately. Their differences from \(g(z),g(\bar w)\) are bounded harmonic, yielding the theorem.

**Scope.** This rules out boundary mass from arbitrarily large characteristic excursions. It does not require that the coordinate projections be bounded, nor does it eliminate the absolutely continuous contribution from finite falls on analytic pieces of the wall. Excluding that remaining contribution for arbitrary unchanged obstacles is open here.
