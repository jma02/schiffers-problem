# Distinguishing nested analytic planar walls at a fixed wavelength

## Experiment 1. Use the highest cyclic character present in the one incident wave

Suppose two planar sound-soft obstacles have a common rotation \(R\) of order \(q\ge2\) about the origin. They need not be nested or connected. Assume their closures are in a centered disk of radius \(b_+\). If both contain the centered disk of radius \(b_->0\), put \(h=b_+-b_-\). Set \(m=\lfloor q/2\rfloor\). Each of the following conditions suffices for a prescribed single plane wave to distinguish the pair:
\[
 kb_+<j_{m,1},\qquad\text{or}\qquad
 k^2<\frac{\pi^2}{h^2}+\frac{m^2-1/4}{b_+^2}\quad(b_->0).
\tag{1}
\]
For odd \(q\) one may improve the disk condition to \(kb_+<j_{m+1,1}\).

Indeed, let \(G\) be the unbounded common exterior. For distinct matching obstacles, one of their exterior fields \(u\) has a nonempty bounded discrepancy \(F=E\setminus\overline G\). All these sets are invariant under \(R\). Project the restriction of \(u\) to the cyclic character \(m\) by
\[
 v(x)=q^{-1}\sum_{j=0}^{q-1}e^{-2\pi i mj/q}u(R^jx).
\]
It has zero trace on the discrepancy, hence is a sector Dirichlet eigenfunction in \(H^1_0(F)\). The boundary trace follows from the same componentwise continuity and truncation used for the original field. The projection extends throughout \(E\), and its incident term consists of \(q\) distinct traveling plane waves with nonzero coefficients. Their mean square over expanding disks has positive limit because the off-diagonal integrals divided by disk area tend to zero. The scattered part tends uniformly to zero at infinity. Thus \(v\) is nonzero by continuation, also on \(F\).

Extend \(v\) by zero into the enclosing disk or annulus. Its angular Fourier modes belong to the residue class \(m\bmod q\), so their orders have absolute value at least \(m\). The first disk eigenvalue in this sector is \(j_{m,1}^2/b_+^2\). In the annulus, conjugating mode \(n\) by \(\sqrt r\) gives the Dirichlet form of \(-\partial_r^2+(n^2-1/4)/r^2\). The interval Poincaré inequality gives the second expression in (1) as a lower bound for its Rayleigh quotient. These estimates contradict the eigenvalue \(k^2\) when (1) holds.

For odd \(q=2m+1\), applying the **same** character projection to \(\bar u\) produces a second complex-linearly independent sector eigenfunction: its plane-wave directions are the negatives of the first orbit and the two orbits are disjoint. The first two eigenvalues in the disk sector are \(j_{m,1}^2/b_+^2\) and \(j_{m+1,1}^2/b_+^2\); the two least absolute orders are \(m,m+1\), and interlacing puts \(j_{m+1,1}<j_{m,2}\). Sector min–max proves the improved threshold. [Bessel zero interlacing](https://dlmf.nist.gov/10.21)

For an explicit noncircular analytic nested pair at \(q=12\), take the polar graphs
\[
 k r_-(\theta)=3\exp\{(1+\cos 12\theta)/1000\},\qquad
 k r_+(\theta)=7\exp\{-(1-\sin 12\theta)/1000\}.
\]
The signed curvature numerator of \(r=\exp(g)\) is \(r^2(1+g'^2-g'')>0\) for both graphs. Their dimensionless radial gaps exceed \(7e^{-0.002}-3e^{0.002}>3.97\) in every direction. Taking \(kb_-=3,kb_+=7\) in (1) gives \(\pi^2/16+(36-1/4)/49>1.34\). Exactly one prescribed wave distinguishes them. More generally arbitrary \(q\)-fold symmetric shapes in the indicated annulus satisfy the same test.

**What worked.** Equal data for one wave supply a nonzero state even in the least favorable, highest-angular-order character. The disk threshold grows linearly with \(q\); a count of the \(q\) degrees of freedom using all disk eigenvalues alone gives only order \(\sqrt q\). The annulus bound retains both radial and angular energy. **Where it stops.** Both candidates need the same rotational symmetry and the geometric enclosures in (1).

## Experiment 2. Test smoothing of an incident field inferred from the outer Robin data

Take a circle \(r=B\) containing a proposed pair, outside both closures, and suppose a complex shell eigenfunction has an extension \(U\) to the exterior of the inner obstacle. Write
\[
 f=(\partial_r-T^+)U,\qquad T_n^+=k H_n^{(1)\prime}(kB)/H_n^{(1)}(kB).
\]
For a physical field whose incident wave has on concentric circles the expansion \(\sum a_n J_n(kr)e^{in\theta}\), the outgoing part cancels from \(f\). The cylindrical Wronskian gives
\[
             a_n=\frac{\pi i B}{2}H_n^{(1)}(kB)\widehat f(n).
\]
Hence square summability of these weighted traces is exactly the \(L^2\)-density Herglotz condition *when an incoming decomposition exists*. A single plane wave has \(a_n=i^ne^{-in\arg d}\), which has modulus one in every order. Analyticity of \(f\) only gives strip-exponential upper bounds; \(H_n^{(1)}(kB)\) grows factorially for increasing \(n\) at fixed argument. [Wronskian](https://dlmf.nist.gov/10.5) · [Large-order Hankel asymptotics](https://dlmf.nist.gov/10.19)

Even imposing **exactly double resonance and positive-curvature nonsymmetric analytic walls** fails to force square summability of all extendible shell states. In the [pinned shell construction](shell-plane-wave.md), replace the pinned real state \(R_s+\epsilon Z_s\) by
\[
 v_{s,\epsilon}=R_s+\epsilon Z_s+\epsilon^2\cos(\kappa_s e\cdot x)
\]
for any fixed unit vector \(e\). Define both zero walls by this new state. All existence, symmetry-breaking and first-order spectral-splitting arguments in that construction persist: the added term has order \(\epsilon^2\) with uniformly bounded smooth derivatives on every fixed annular collar for \(s\) in its compact interval, hence both first-order graph heights and the pinned-eigenvalue crossing persist with the same coefficients. The resulting strictly nested analytic shell again has exact eigenvalue multiplicity two at the selected \(s_\epsilon\), and rescales to any prescribed \(k\). The pinned state now has incoming measure consisting of a trigonometric polynomial density plus two nonzero opposite atoms of equal weight \(\epsilon^2/2\), by the Hankel splitting of the finite cylindrical terms. The weighted trace therefore fails to be square summable. Its extension still has polynomially bounded energy in expanding balls; the real standing plane term has bounded value, and the fixed finitely many cylindrical terms decay away from the inner obstacle.

Every **individual** traveling plane wave nevertheless distinguishes this modified pair for sufficiently small \(\epsilon\). Otherwise the real and imaginary parts of the matching physical field \(u_d\) span its two-dimensional real shell eigenspace. Write \(v_{s,\epsilon}=\Re(cu_d)\) and continue to the smaller obstacle's exterior. The mean-square plane-wave asymptotics force \(d=\pm e\) and \(|c|=\epsilon^2\): the incident terms on the two sides must agree as real functions, since the remaining fields decay. The smaller obstacles converge smoothly to circular inner boundaries, and \(s\) ranges in a compact interval away from degeneracy. Hence the physical scattering fields for \(d=\pm e\) are bounded in \(L^2\) on a fixed open annular subregion common to all shells. This follows also by the ordinary pullback of the exterior problem on a fixed enclosing circle with its exact outgoing DtN map. Shrink the interval in \(s\) around the crossing and choose the subregion around any point where \(R_{s_0}\ne0\); there the pinned state retains a uniform positive \(L^2\) lower bound. The equality \(v=\Re(cu_d)\) would bound that norm by \(O(\epsilon^2)\), a contradiction.

**What worked.** A double shell may have an extendible real mode with only two atoms on top of a smooth angular density. The amplitudes of the two atoms can be arbitrarily small compared with its interior field. This produces a quantitative obstruction to a prescribed plane wave even when the pinned state fails to decay. **Where it stops.** Square summability must come from an additional geometric estimate. Analyticity of the Robin trace, finite multiplicity and bounded spatial amplitudes alone do not give it.

## Experiment 3. What direct Schwarz reflection actually preserves

For a real-analytic planar wall germ let \(\sigma\) be its local anticonformal Schwarz reflection. If \(u\) solves Helmholtz, conformal covariance of the planar Laplacian gives
\[
       (\Delta+k^2)(-u\circ\sigma)
          = k^2(|\sigma'|^2-1)(u\circ\sigma)
\]
where \(|\sigma'|\) denotes the conformal scale. Thus an exact *pointwise odd reflection* maps a nonzero Helmholtz field to a second solution on an open set only when \(|\sigma'|=1\) there. An antiholomorphic local map of constant scale one is a rigid Euclidean reflection when it fixes its wall. Its fixed wall then lies on a straight line. Consequently composing two bare Schwarz reflections into a deck transformation on a curved shell discards a nonlocal correction. The physical high-frequency argument through the actual scattered field appears in [the illuminated-ray experiment](illuminated-rays.md). [Nonlocal reflection for elliptic equations](https://arxiv.org/abs/1009.1262)
