# Full uniqueness through arbitrarily many host eigenvalues for analytic planar obstacles

Let \(B\) be the filled unit disk in the plane and \(j=j_{0,1}\) the first positive zero of \(J_0\). For every fixed \(0<C<j^2\), every sufficiently large \(K\) has a number \(\delta(K,C)>0\) with this property:
\[
 d_H(W,B)<\delta(K,C),\qquad |W|\le C/K
 \quad\Longrightarrow\quad
 \text{full one-wave uniqueness for every }0<k\le K.
\]
Here \(W\) is any filled \(C^2\) Jordan sound-soft host. At each individual \(k\), any one prescribed incident direction and its full complex far field suffice against all admissible sound-soft rivals, including disconnected material. The angle, shape and size of the rival are unrestricted. The host-area bound is in ordinary area units for the unit reference disk. Neither the threshold on \(K\) nor the radius \(\delta(K,C)\) is numerical.

This class contains fully analytic, asymmetric examples for which the energy \(K^2\) lies above arbitrarily many **actual host eigenvalues**. The hosts may depend on the selected upper frequency. The numerical near-unit-area example at a modest frequency has a separate [explicit certificate](disk-area-frequency-band.md).

## Experiment 1. Obtain pressure sign samples without summing high angular orders

For the unit disk let \(q_k\) denote the outward normal derivative of the total field for the incident plane \(e^{ikd\cdot x}\). On a closed subarc of the illuminated half, write \(s=d\cdot\omega<0\), where \(\omega\) is the unit normal. The high-frequency estimate for smooth strictly convex planar sound-soft scatterers gives
\[
        q_k(\omega)=k e^{iks}\big(2is+O(k^{-1})\big)
\]
uniformly on that subarc. This is the leading illuminated-region expansion with its uniform remainder, used only for the smooth reference disk. [Domínguez, Graham and Smyshlyaev, equations (5.13)–(5.14) and the stated leading coefficient](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=18)

Choose \(-1<a<b<0\) with \(L=b-a>C/j^2\). On one incident half-circle, \(s\) varies monotonically from \(a\) to \(b\), up to reversal of order. Evaluate at
\[
          s_l=a+l\pi/k,\qquad 0\le l\le\lfloor kL/\pi\rfloor .
\]
The real projection \(z\mapsto\Re(-i e^{-ika}z)\) takes value \(2ks_l(-1)^l+O(1)\) there. Its leading magnitude is at least \(2k|b|\). Thus for all \(k\ge k_0(a,b)\) the samples alternate strictly. Reflection of the disk's interior samples gives at least \(2m\) cyclic signs, where \(m=\lfloor kL/\pi\rfloor\). Rotation of the whole configuration treats every single incident direction.

A distinct proper contained rival requires \(m+1\) nodal domains in the physical shell. Their total area, by Faber–Krahn, is at least
\[
              (m+1)\frac{\pi j^2}{k^2}
              >\frac{L j^2}{k}.
\]
For \(k_0\le k\le K\) this exceeds \(C/K\). The reference disk has connected exterior nonzero set at every frequency. By the [folded-wall theorem](hausdorff-one-wave-near-disk.md), exterior containment and the needed finite signs persist for Jordan hosts close in filled-set Hausdorff distance. At each possible limiting \(k,d\), use its own strict signs and its strict area margin. Compactness then gives a common host neighborhood on this entire fixed upper band. This argument does not apply geometrical optics directly to a rapidly corrugated host.

On any compact lower band away from zero, exterior containment again persists. The presence of even one nonzero shell Dirichlet mode gives \(|W|>\pi j^2/k^2\) by Faber–Krahn and positivity of the removed material's area. Once \(K\) is sufficiently large this exceeds \(C/K\) throughout \(k\le k_0\). To handle \(k\downarrow0\) with the same neighborhood, first impose \(W\subset B_2\). Then \(k\,\mathrm{cap}_{\log}(W)\le1/128\) whenever \(k\le1/256\), which gives full uniqueness directly. Compactness suffices between \(1/256\) and \(k_0\). [Small-capacity theorem](../scratchpad/soft-planar-capacity-projection.md)

**What worked.** The phase on a fixed illuminated arc produces linearly many alternating pressure signs at a single frequency. Their total nodal area scales as \(1/k\), enough for a family whose true spectral index grows without bound. **What failed.** A fixed small host area and this sign count cannot cover arbitrarily large \(k\) on that same fixed host, since the lower bound \(Lj^2/k\) tends to zero.

## Experiment 2. Exhibit analytic hosts at unbounded spectral index

Take \(C=\pi/2\). For every sufficiently large \(K\), set
\[
 r=\frac1{2\sqrt K},\qquad p=\lceil16K^2\rceil,\qquad
 P_N(\theta)=\left(\frac{1+\cos N\theta}{2}\right)^p,\qquad
 \rho_N=r+(1-r)P_N(\theta).
\]
Then \(B_r\subset W_N\subset B\) for the filled analytic radial domain \(W_N\). Its peaks at angles \(2\pi l/N\) reach radius one, giving \(d_H(W_N,B)\le\pi/N\) by comparison at identical radius and the nearest peak angle. The normalized host area is the circular average of \(\rho_N^2\). Since \(\rho_N^2\le r^2+(1-r^2)P_N\), it is at most
\[
 r^2+\frac{\binom{2p}{p}}{4^p}\le r^2+\frac1{\sqrt{p+1}}<\frac1{2K}.
\]
The binomial ratio is \(\prod_{l=1}^p(2l-1)/(2l)\). Squaring each factor and comparing it with \(l/(l+1)\) gives the claimed bound by telescoping. Thus every sufficiently large \(N=N(K)\) satisfies the full-band theorem. A common positive radius of a shape neighborhood at fixed \(K\) follows from the strict area margin if perturbations also preserve the area cutoff.

For an asymmetric version set, for \(N\ge7\),
\[
 \widetilde\rho_N^3=\rho_N^3+\frac{r^3}{100N}
                 \left(\cos2\theta+\cos3\theta+\sin3\theta\right).
\]
The radius stays positive and is at least \(r/2\). For fixed \(K\), it differs uniformly from \(\rho_N\) by \(O_K(1/N)\), so both the strict area and Hausdorff conditions hold eventually. Its centroid is at the origin because the first Fourier mode of \(\widetilde\rho_N^3\) vanishes. An isometry preserving a bounded obstacle fixes that centroid. Degrees 2 and 3 of \(\widetilde\rho_N^3\) exclude any nonidentity rotation. A reflection axis of angle \(\alpha\) would require both \(2\alpha\in\pi\mathbb Z\) and \(3\alpha-\pi/4\in\pi\mathbb Z\), which is impossible. The analytic hosts therefore have no nonidentity Euclidean symmetry.

Both versions contain \(B_{r/2}\). That disk contains a square of side \(r/\sqrt2\), on which the Dirichlet modes with positive indices \(i,l\le\lfloor\sqrt K/(8\pi)\rfloor\) all have energy at most \(K^2/4\), by the square's explicit spectrum and \(r=1/(2\sqrt K)\). The corresponding lower bound
\[
            N_<^{\,W_N}(K^2)\ \ge\
                        \left\lfloor\frac{\sqrt K}{8\pi}\right\rfloor^2
\]
tends to infinity. For the symmetric unperturbed host, the larger core \(B_r\) replaces \(8\pi\) by \(4\pi\). In particular, given any requested number of eigenvalues and any prescribed positive operating frequency, choose \(K\) large, take one of these analytic hosts and uniformly rescale space so that the upper band edge becomes the requested frequency. Dirichlet spectra scale by the inverse square of length, so the count below that frequency is preserved.

**What worked.** The numerous narrow radial peaks control filled-set Hausdorff distance, while an inscribed disk controls the actual spectrum and the area bound controls all rivals. A low-harmonic perturbation removes the symmetries and leaves those inequalities strict. **Scope.** The number of peaks needed at each \(K\) depends on the qualitative Hausdorff neighborhood. No lower bound on rival area or cap on rival components is used.
