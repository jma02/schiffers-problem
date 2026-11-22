# Weak one-column soft scattering with a finite rotational symmetry of only the true obstacle

Let \(K\subset B_R\subset\mathbb R^N,\ N\ge2\), be an admissible sound-soft obstacle invariant under rotation by \(2\pi/q\) in a two-dimensional coordinate plane, the orthogonal coordinates being fixed. The center of \(B_R\) is on the affine rotation axis. No assumption on connectivity of the solid itself, convexity, pores, hidden rooms or limiting shape is made. Take \(0<k_-\le k\le k_+\) and a plane-wave direction with length of its projection onto the rotation plane at least \(a_0>0\). A sufficient explicit symmetry order is
\[
             p=\left\lceil\max\{4,4k_+R,(k_+R)^2\}\right\rceil+1,
             \qquad q\ge2p+2.                                           \tag{1}
\]
For sufficiently small measured single-column \(L^2\) norm, \(K\) is identified among **all** admissible sound-soft competitors, whose orientation, symmetry, size and topology are unrestricted. In particular the statement applies with arbitrary \(kR\) to every body of revolution illuminated off its axis. The smallness threshold depends on the stated size, band and obliquity. It does not depend on the particular finite order \(q\) above (1). Only symmetry of the true obstacle is used to derive small capacity, after which the [capacity uniqueness theorem](capacity.md) supplies the unrestricted comparison.

## Experiment 1. Coercivity of one selected incident character

Move the center to zero and the rotation plane to the first two coordinates. Compact rotations of direction and coordinate frame do not alter \(L^2\) norms. Write \(G\) for the one-step orthogonal rotation. From one column for direction \(d\) the true symmetry gives every column at \(G^m d\) by rotation of its observation argument. The linear combination with weights \(e^{2\pi i p m/q}/q\) gives the scattered column for the actual incident field
\[
 I_p(x)=q^{-1}\sum_{m=0}^{q-1}e^{2\pi i p m/q}
                                  e^{ikx\cdot G^m d}.
\]
Its full far norm is bounded by the measured single-column norm. Its total field and its scattered field transform under \(x\mapsto Gx\) by \(e^{2\pi i p/q}\). Zero extension of the total field into the rotation-invariant obstacle, followed by subtraction of \(I_p\), preserves this exact character. For any function with this character, its azimuthal Fourier indices obey \(m'\equiv p\bmod q\) and hence \(|m'|\ge p\).

Suppose measured norms tend to zero. Take any subsequence on which \(k_j,d_j\) converge and either the integers \(q_j\) are fixed or tend to infinity. The incident functions \(I_{p,j}\) and all local derivatives converge, in the latter case to the continuous angular integral. Equivalently this follows by their Bessel series below. Let \(w_j\) denote the scattered correction extended by \(-I_{p,j}\) inside \(K_j\). On a fixed ball \(B_T\) with a free collar about its boundary, an unbounded \(H^1(B_T)\) sequence would have unit-norm normalizations converging weakly in \(H^1\) and strongly in \(L^2\). The limit is zero outside \(\bar B_R\), by the outgoing continuation, vanishing normalized far field, Rellich and unique continuation. Fixed-collar elliptic estimates using the outgoing extension give smooth convergence on the measuring sphere. In the bounded case the weak limit of \(w_j\) also vanishes outside \(\bar B_R\), since the unscaled incident combination has vanishing measured scattered norm. Neither argument asserts any convergence of the supports in \(B_R\).

Write \(Q_j(w)=\int_{B_T}(|\nabla w|^2-k_j^2|w|^2)\). In both cases the (possibly normalized) corrections have \(Q_j(w_j)\to0\). Indeed the energy of the (similarly scaled) zero-extended total field is its outer sphere energy flux, and its cross terms with the entire incident field reduce to free outer boundary integrals by Green's formula. Their combination converges to zero since the scattered Cauchy data tend to zero on the measuring sphere. This is the same identity as in [the enclosure energy proof](soft-small-column-capacity.md). Lower semicontinuity gives \(Q_k(w)\le0\) for the weak limit \(w\in H^1_0(B_R)\). No angular low modes can occur in \(w\): their orthogonal projections vanished for every \(j\), even if the symmetry orders varied. Cylindrical coordinates give
\[
           \int_{B_R}|\nabla w|^2
              \ge\int_{B_R}r_\perp^{-2}|\partial_\theta w|^2
              \ge (p/R)^2\int_{B_R}|w|^2 .
\]
Since \(p>k_+R\), the weak limit is zero. Strong \(L^2\) and the energy identity then force strong \(H^1\) convergence to zero. This contradicts the normalized unbounded alternative and proves strong convergence of the unscaled corrections.

**What worked.** A high azimuthal character supplies the required coercivity on the whole measuring ball. No spectral bound at all on its low angular modes, or on the potentially highly perforated obstacle geometry, is necessary.

## Experiment 2. One azimuthal input detects all capacity except a polar axis

After rotating the in-plane angle of \(d\) to zero, write \(a=|d_\perp|\) and \(t=ka r_\perp\in[0,k_+R]\). The Jacobi–Anger expansion gives
\[
 I_p(x)=e^{ikd_\parallel\cdot x_\parallel}
       \sum_{m'\equiv p\ {\rm mod}\ q} i^{m'}J_{m'}(t)e^{im'\theta}.
\]
An alternative way to obtain it is to expand \(e^{it\cos\theta}\) in its elementary angular Fourier series and take the finite character sum. [Plane-wave Bessel expansion](https://dlmf.nist.gov/10.12).

On this range the alternating Bessel power series gives
\[
 J_p(t)\ge\frac{(t/2)^p}{p!}\left(1-\frac{t^2}{4(p+1)}\right)
              \ge \frac34\frac{(t/2)^p}{p!},\qquad
 |J_l(t)|\le\frac{(t/2)^l}{l!}\quad(l\ge p).
\]
For \(t\ge0\) the alternating terms decrease under (1); use \(J_{-l}=(-1)^lJ_l\). The sum of the moduli of all terms with \(|m'|>p\) is at most
\[
        2\frac{(t/2)^p}{p!}
             \frac{t/(2(p+1))}{1-t/(2(p+1))}
                 \le\frac27\frac{(t/2)^p}{p!}.
\]
The term with \(m'=-p\) cannot occur. Thus \(|I_p|\ge c(t/2)^p/p!\), with an absolute \(c>0\), uniformly in every permitted order \(q\). This is positive on \(B_R\) outside the rotation axis and quantitatively lower bounded away from its fixed-radius neighborhood since \(k\ge k_-,a\ge a_0\). Strictly inside the compact moment estimates one may take the enclosing radius a little larger or just use this pointwise lower bound on the solid itself.

On the solids \(w_j=-I_{p,j}\). Strong \(H^1\) convergence of \(w_j\) to zero supplies small-energy capacitary cutoffs for each portion of the solids a fixed positive distance from the axis, for example by clipping a fixed cutoff times \(|w_j|\) at half that positive lower bound. Continuity of each field up to its own smooth wall gives the required neighborhood test. The intersection of the closed rotation axis with the bounded enclosure has zero relative \(H^1\) capacity in every \(N\ge2\), by logarithmic cutoffs in the transverse two-plane times a fixed cutoff in the remaining variables. Its shrinking tubular neighborhoods have capacity tending to zero. Subadditivity proves \(\operatorname{cap}(\bar K_j)\to0\). The band-uniform capacity uniqueness criterion now gives the stated one-column result.

**What worked.** The independently scattered character input is an exact consequence of the one true column. Its leading regular Bessel harmonic has no radial zeros in the enclosure, and its only possible geometric blind set is the polar rotation axis.

**Where it stops.** An axially incident wave does not produce the required nonzero character. If the finite rotation order is low, a character can contain a propagating angular mode and the global coercivity step need not hold. The sufficient order (1) is not optimized.
