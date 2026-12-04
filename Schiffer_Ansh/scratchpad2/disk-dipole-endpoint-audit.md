# Every pressure projection changes sign six times near the second disk dipole

For every \(7.01558\le k\le7.01559\), including \(j_{1,2}\), and every nonzero real scalar projection of the sound-soft unit-disk pressure, there are at least six strict sign reversals on the incident half-circle. Reflection gives twelve cyclically alternating signs on the full boundary. The physical chamber test then forces at least seven nodal domains for every nonzero member of the physical real two-plane. The [second-dipole endpoint proof](disk-dipole-endpoint.md) needs five for this all-projections step and separately needs one phase with eight nodal domains; the latter comes from the [frequency atlas](disk-frequency-atlas.md).

## Experiment 1. Cover all projected phases and all frequencies

Write \(S=\sum_{n\ge0}c_n(k)\cos n\theta\) with \(c_n=e_ni^n/H_n^{(1)}(k)\). The factors \(e_0=1,\ e_n=2\) are as in the atlas. The measured pressure is a fixed nonzero complex multiple of \(S\), immaterial when testing every projection. Use \(a=7.01558,\ b=7.01559,\ c=(a+b)/2\) and evaluate the finite sum \(S_{36}\) over \(n<36\) at \(c\). For all \(k\in[a,b]\),
\[
 |S(k,\theta)-S_{36}(c,\theta)|\le T+\tfrac12(b-a)\left[
 \frac{|H_1(a)|}{|H_0(b)|^2}+\sum_{n=1}^{35}\frac{2(1+n/a)}{|H_n(b)|}\right]
 <0.000408 .
\]
Here \(T\) is the uniform inverse-Hankel geometric tail with index 36, as proved in the atlas. The slope bound follows from \(H_0'=-H_1,\ H_n'=H_{n-1}-nH_n/k\), with Nicholson monotonicity in order and argument.

Split \([0,\pi]\) of projective phase angles into 16 closed equal bins. At a bin center \(\gamma\), the additional projection error on \(S_{36}\) is at most \(|S_{36}|\pi/32\) by the unit-circle chord bound. At the 361 ordered points \(\theta=j\pi/360\), the [Arb checker](disk_dipole_phase_check.py) retains each strict sign of \(\Re(e^{i\gamma}S_{36})\) exceeding the sum of both error allowances. Scanning the retained signs gives 7 half-circle reversals on 12 bins and 6 on the other 4, uniformly including each bin's endpoints. The code uses 128-bit ball arithmetic and imports the disk Fourier coefficients from the atlas checker.

**What worked.** The same 16 phase bins certify more changes than the endpoint compactness argument requires. The fixed samples can be thickened to open sign arcs for each limiting frequency and physical phase. **What failed.** Selecting the best scalar projection in each frequency box proves existence of one phase, which alone is insufficient for intersections with an unknown limiting eigenspace.

## Experiment 2. Audit the separated resonant Dirichlet-to-Neumann calculation

Let \(t=j_{1,2}\), \(x=j_{1,1}\) and \(a=x/t\) in this section. After merging the two parallel straight outer arms, the cell graph of \(J_1(tr)\sin\theta\) is the cycle with vertices inner top, inner bottom, outer bottom, outer top. Losing only one outer arm leaves that link present. Every minimal disconnection of the merged cycle removes two edges. Adjacent removed edges isolate one cell, opposite removed edges separate either the two half-disks or the entire disk and annulus at \(r=a\). Missing-edge endpoints are polar in dimension two. All cut comparisons therefore use the actual Dirichlet form domains, including the junction points.

On a half-disk the relevant list is \(j_{1,1},j_{2,1},j_{3,1},j_{1,2}\), each once. On the inner full disk and the outer full annulus, the count up to \(t^2\) is one strict lower mode and two dipoles at equality. On the annulus, the order-one radial mode has no interior zeros. Order \(n\ge2\) has strictly larger first eigenvalue by angular energy; the second radial order-zero eigenvalue exceeds \(t^2\) by \((2\pi/(1-a))^2-1/(4a^2)>t^2\). On every isolated half-cell the corresponding fixed-sign dipole is its simple ground state.

For the three-cell remainder, splitting the interface produces one strict negative direction and three null directions for energy shifted by \(t^2\). Two of the latter are the degree-one modes of the full piece and one the degree-one sine on the half piece. Their nonzero radial derivatives make the interface pairing rank exactly two, with moments against \(\cos\theta,\sin\theta\). The full-piece trace \(g\) belongs to \(H^{1/2}\) of the full interface circle and vanishes on the complementary semicircle. Its even and odd parts have equal \(L^2\) norm. The odd reflection of the half-piece solution has trace \(2g_o\), so the quadratic shifted energy of that piece is twice the full-piece energy on \(g_o\). Compatible Helmholtz lifts can be chosen linearly by taking the \(L^2\)-orthogonal complement of the split Dirichlet nullspace. Other choices differ by a null vector, leaving all energy values unchanged.

Write \(I_n,A_n\) for radius times the inner and annular outgoing normal multipliers in the spatial sense, using each piece's own outward normal. The independent checker uses \(h=H_n^{(1)}(x)\), \(z=H_n^{(1)}(t)\), and the centered derivative \(h'=(H_{n-1}^{(1)}(x)-H_{n+1}^{(1)}(x))/2\), with \(H'_0=-H_1\). Then
\[
 I_n=x\,\frac{\Re h'}{\Re h},\qquad
 A_n=-x\,\frac{\Im(\overline{h'}z)}{\Im(\bar h z)} .
\]
The negative sign is the normal on the annulus's inner rim. This alternative evaluation reproduces the two positive lower bounds
\[
    A_3+A_4+2I_4>0.36873,\qquad
    I_2+I_4+2A_4>0.54703 .
\]
Together with angular monotonicity for \(n\ge2\), \(A_0>60\) and \(I_0=0\), the inequalities give the two required trace-energy comparisons. For a full annulus the extra moment constraints remove \(\cos2\theta,\sin2\theta,\sin3\theta\), leaving even orders 0 or at least 3 and odd orders at least 4. For a full inner disk the two odd constraints suffice, leaving even orders 0 or at least 2 and odd orders at least 4.

Finally write \(Z\) for the three split null vectors and \(H_0=Z^{\perp_Q}\) for interface-compatible fillings. Imposing three extra linear constraints in \(H_0\) leaves at most four nonpositive dimensions because the trace form is strictly positive and the separated nonpositive space has dimension four. Thus \(H_0\) has at most seven. For any finite-dimensional nonpositive subspace \(L\), let \(p\) be the rank of its pairing with \(Z\). Since every \(L\cap Z\) vector is isotropic in \(L\), that intersection annihilates \(L\); hence \(\dim(L\cap Z)\le 3-p\). The space \((L\cap H_0)+Z\) is nonpositive inside \(H_0\) and has dimension at least \((\dim L-p)+3-(3-p)=\dim L\). The same seven bound holds on the full remainder; with the isolated half-cell this gives at most eight.

**What worked.** The gluing constraints and all signs survive the independent Hankel evaluation and the resonant index count. **What failed.** Charging both the two compatibility constraints and three extra Fourier constraints directly would give a count too large for the contradiction. The shifted-form radical \(Z\) accounts for the compatibility cost.
