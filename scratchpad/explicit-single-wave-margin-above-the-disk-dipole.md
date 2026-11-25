# An explicit single-wave interval above the first disk dipole

Let two distinct planar \(C^2\) sound-soft solids have connected individual exteriors and lie in the same known disk of radius \(R\). Suppose their filled union is connected, or that they have no entire connected component in common. Then for every prescribed traveling plane wave their full complex far fields differ whenever
\[
                         0<kR\le j_{1,1}+10^{-22}.
\]
In particular this identifies a member of any list of connected candidates with one measurement and zero exceptional incidences. The number \(10^{-22}\) is a conservative certified margin. The optimal width of the single-wave uniqueness interval remains open.

Scale to \(R=1\) and set \(a=j_{1,1}\). The usual strict eigenvalue comparison rules out a collision at \(k\le a\). Suppose \(a<k\le a+10^{-22}\) and that the far fields coincide. The discrepancy argument yields a single filled Jordan hull \(H\) with a piecewise \(C^2\) Lipschitz boundary and \(\lambda_3(H^\circ)\le k^2\). For nonnested pairs, every real projection of the physical conormal has at most two cyclic sign changes per exposed obstacle label. The two-label bound gives total cyclic variation at most \(4\pi\) for its real line in the complex plane. For nested pairs the differing outer hull has just one label and the bound is \(2\pi\). Under the stated hypotheses there are no separately exposed shared components. For two connected candidates whose solids are disjoint the two discrepancies would already give six disjoint trial functions in the disk, so this case is covered as well. [Proof of the geometric and variation bounds](strict-disk-enclosure-gap-without-shared-components.md) · [The one-label nested case](complete-harmonic-screening-on-disk-arcs.md)

Write \(h=\sup_{x\in B\setminus H^\circ}(1-|x|)\), with \(h=0\) for the entire disk. Since \(k^2-a^2<8\cdot10^{-22}\), the explicit depth estimate gives \(h\le4000\sqrt{k^2-a^2}<1.14\cdot10^{-7}\). In particular \(\overline B_{1-h}\subset H\). Let \(g\) be the normalized exterior conformal map onto the exterior unit disk. Denote the physical flux measure transported by \(g\) by \(\mu=g_*(q_H\,ds)\), and the actual disk conormal at the same frequency and incidence by \(q\). The linear estimate in the narrow frequency bracket below gives, for \(h\le10^{-3}\),
\[
                    \|\mu-q(t)\,dt\|_{\rm TV}\le5000h < 0.0006 .
\]
The moving harmonic test assigns disk Fourier mode \(n\) an angular density involving only frequencies of magnitude at most \(|n|\), with error at most \(n^2h\) in the density. Summing the weighted absolute Fourier coefficients of the disk conormal gives a uniform bound. The remaining error is controlled by the energy of the physical total in the collar. At \(h=0\) the measure is the exact disk measure. [Linear flux comparison](linear-conormal-transfer-in-a-disk-collar.md) · [Collar energy estimate](explicit-disk-flux-error-for-a-thin-collar.md) · [Explicit depth estimate](explicit-depth-cost-at-the-disk-dipole.md)

The disk certificate runs on the full closed interval \([16457051829,16457051830]/2^{32}\). Its sign check brackets the first zero by the lower endpoint and the upper endpoint minus \(2^{-40}\). Thus our entire frequency interval above \(a\) is inside the certified range. The normalized Fourier–Bessel series \(Q\) has \(\|Q\|_\infty<28\), \(\operatorname{Lip}_{\rm chord}(Q)<76\), \(|Q|>0.113\) everywhere, and projective angular speed below \(9.848\). For the physical convention \(|q|=(2/\pi)|Q|\), with a constant phase and rigid rotation of the argument. Hence \(\|q\|_2<45\), \(\operatorname{Lip}_{\rm chord}(q)<49\), and \(|q|>0.07\). The same certificate gives a cyclic sample sum of projective distances greater than \(22.341\) at the 33 half-circle points whose cosines are \(-1+j/16\), together with their reflections. There are 64 distinct points in cyclic order. [Reproducible interval certificate](../Schiffer_Ansh/scratchpad/disk_projective_flux_variation.py)

Around each of the 64 samples take an angular interval of radius \(w=31/8000\). The intervals are disjoint, because successive half-circle angles differ by at least \(1/16\). On each interval, let \(E_i\) be the total variation of the difference of the two measures. The physical measure has an angular density on every smooth open conformal arc, with positive arclength multiplier there. The exceptional points have zero flux mass. For any \(\eta>0\) there exists a regular point in each interval where the physical density \(A_i\) is nonzero and differs from the disk density there by at most \(E_i/(2w)+\eta\). This follows by integrating the absolute difference; the physical conormal has only finitely many zeros and switches.

At this point the projective distance \(d_i\) between the two lines obeys
\[
 d_i\le (\pi/2)\sin d_i\le \frac{\pi}{2\cdot0.07}\left(E_i/(2w)+\eta\right).
\]
In fact the distance of the disk vector to the physical *line* is at most its distance to the physical vector. The disk line moves by at most \(9.848w\) between the sampling point and the interval center. Each error enters two edges of the cyclic sum. Using \(\sum_iE_i<0.0006\) and letting \(\eta\to0\) therefore bounds the variation on the physical hull from below by
\[
       22.341-128\cdot9.848w-\frac{\pi\cdot0.0006}{2w\cdot0.07}>4\pi .
\]
This contradicts the variation bound for every possible collision, proving the stated interval. An arbitrarily large family of pairs can use the same numbers because each estimate is uniform in both shapes and in the incident direction.
