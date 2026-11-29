# A traveling plane on one sheet with branch points outside a proposed silent component

The model below has the prescribed single plane and an outgoing correction on a physical end. Its branch points are remote from a central near-zero curve and can all be enclosed in a smooth C-shaped native obstacle whose exterior contains that curve. The traces both on the central curve and on the native wall must vanish to give a counterexample. The independent numerical tests separate these requirements.

## How many branches an exact symmetric silent doublet needs

Suppose that a planar silent domain \(P\) containing the origin has cyclic symmetry of order \(M\ge2\) and real Dirichlet eigenspace of dimension exactly two at \(k^2\). Let \(K\) be the disjoint native obstacle, and \(U\) its one-plane total field, vanishing on \(\partial P\). The real and imaginary parts form a basis on \(P\), since real dependence would continue to infinity, where neither quadrature of a nonzero traveling plane decays. Every rotation of this basis by the symmetry group is another basis and hence an invertible constant real recombination. No symmetry of \(K\) is assumed.

Suppose the two real germs can be continued along every real path avoiding a finite set \(S\) strictly inside \(K\); monodromy may be arbitrary. They have this same property off \(gS\) for every cyclic rotation \(g\), by using the rotated basis. One may therefore replace \(S\) by the invariant set \(S_*=\bigcap_g gS\). To see this carefully, first use paths off the finite union of all \(gS\). If a puncture \(p\) is absent from some \(gS\), every branch reached on such a path extends across \(p\), using that rotated representation on a disk about \(p\). Continuation around every conjugated meridian about \(p\) acts trivially because it is null-homotopic in the plane minus that \(gS\). Filling these punctures kills just their normally generated meridians, and the local extensions provide continuation for all paths on the larger space. If \(S_*\) is empty, the field continues single-valuedly on the entire plane and its outgoing scattered remainder is zero. The plane wave alone cannot vanish on the central wall. Thus the native obstacle must contain a **complete orbit of at least \(M\) marked points**. The origin cannot be marked since it is in \(P\).

There must also be at least \(M\) distinguishable continuations of the basis to the full far exterior. For each \(g\) continue the basis using the native exterior of the rotated physical problem, perturbing the access path off the finite marks. At the far end the original basis is an invertible real recombination of the real and imaginary parts of the total field from direction \(gd\). Two different directions cannot give the same real two-dimensional span of germs there. Nonantipodal directions supply four distinct Fourier atoms; a vanishing combination continued to infinity would make a nonzero finite sum of distinct plane waves decay. For antipodal directions, a common span would force \(U_{-d}=\overline{U_d}\) by comparing the two incident atoms, up to the incident translation phases if the center is shifted. The corresponding nonzero scattered wave would be both incoming and outgoing. Each of these continuations is single-valued on the entire far exterior, since its physical rotated field is. For a finite-sheet model this requires at least \(M\) ordinary end branches, even if continuation through the native material can exchange sheets. In particular a two-sheet extension will not carry a threefold silent doublet.

## An explicit cover with enough ends and the correct incident atom

Use complex coordinates for *points in the real plane*, and equip
\[
                  X=\{(z,w): w^M=z^M-R^M\}
\]
with the pullback of the Euclidean metric \(|dz|^2\). There are \(M\) regular central sheets, \(M\) Euclidean ends, and full branch points at \(z=R\exp(2\pi ij/M)\). Each end is a single-valued graph over a far exterior, since \(w/z\) tends to one of the \(M\)-th roots of unity. The central disk \(r<R\) on any sheet contains no branch point. At a branch point the cone angle is \(2\pi M\).

Write \(\Delta=2\pi/M\) and label ends \(e=0,\ldots,M-1\) so that \((z,w)\mapsto(e^{i\Delta}z,w)\) decreases their labels by one. On end \(e\) prescribe exactly the incident plane \(e^{-ie\Delta}\exp(ik z\cdot d_e)\), where \(d_e\) has angle \(\alpha-e\Delta\). On each end require its own remainder to be outgoing. There is a unique finite-energy solution on the cover, with local energy finite at the cone points. For existence truncate all ends along a large circle and impose their exact outgoing Dirichlet-to-Neumann maps. The truncated variational operator is Fredholm by the ordinary elliptic energy estimate plus compact interior \(L^2\) embedding. In a local coordinate at a cone point the energy integral is ordinary planar Dirichlet energy and the \(L^2\) weight is comparable to \(|w|^{2M-2}\). The gradient together with the weighted mass controls ordinary \(H^1\) on a bounded coordinate disk by Poincaré, so compactness still holds. For homogeneous data the imaginary Green identity and Rellich's lemma kill the outgoing field on every end, then continuation kills it throughout. The solution is smooth in the uniformizing coordinate: locally the weak equation is an ordinary planar Laplacian plus a smooth vanishing zeroth-order coefficient; a point has zero \(H^1\) capacity. Uniqueness and the prescribed end phases give \(U(e^{i\Delta}z,w)=e^{i\Delta}U(z,w)\). In particular the central angular modes satisfy \(m=1\bmod M\).

A thin smooth neighborhood of an embedded open arc connecting all \(M\) branch points, but avoiding a central disk, is an ordinary planar Jordan solid. Its exterior lifts as \(M\) separate single-valued copies since the product of all the local deck permutations is the identity. This constructs a physical continuation chart that includes the central curve and one Euclidean end. The smoothness and connected exterior requirements for the *geometry* are compatible with this realization.

## Moving a cut and tuning the marker values

Moving a branch cut changes coordinate descriptions. It leaves \(U\) and its zeros on \(X\) fixed. There is an exact test independent of cut placement. The deck average of \(U\), as a function of \(z\), extends through each marked point as a regular Helmholtz wave. Indeed the finite sum is deck-invariant and finite-energy, and the planar punctures are removable. Its scattered remainder, averaged over all ends, is entire and outgoing and hence zero. All sheets meet at the marker over \(z=R\); consequently its exact value is
\[
                C_M(R,\alpha)=\frac1M\sum_{e=0}^{M-1}
                e^{-ie\Delta}\exp\big(ikR\cos(e\Delta-\alpha)\big).
\]
Every other marker value has the same magnitude. If \(C_M\ne0\), any sequence of contours whose distance to some marker tends to zero has supremum trace at least \(|C_M|-o(1)\) on any lifts. This follows by continuity at the unique preimage. It excludes hiding the points with a vanishing-width tubular neighborhood of any connecting cut for fixed \(M,R,\alpha\).

This obstruction can be evaded exactly. At \(\alpha=\pi/2\) the sum is real and equals \(\sum_{\ell\in\mathbb Z}J_{1+\ell M}(kR)\). At fixed bounded \(kR\) its noncentral terms and their derivatives tend uniformly to zero as \(M\to\infty\), by the factorial decay of integer-order Bessel functions. Therefore a real root lies near every fixed simple \(J_1\) zero for sufficiently large \(M\). Choose such a root: all markers become genuine zeros, although a curve of zeros through one is a separate condition. In a local cone coordinate the linear part is proportional to \(C_+\zeta+C_-\bar\zeta\); when the moduli differ it is an isolated zero. The coefficients can be tested by taking the first two angular terms on a small full cone circle and dividing by \(J_{1/M}(k r)\), as in the accompanying calculation. [NIST, Bessel power series](https://dlmf.nist.gov/10.2.E2)

For an arbitrary candidate enclosing all markers strictly, the physical end must also have a zero on each open ray \(r e^{ij\Delta}\), \(r>R\): the last point of the native solid on this ray is on its boundary and can be approached directly from infinity. This exact test concerns the end branch only. A sampled finite-mode minimum without a whole-ray and PDE error estimate does not certify the absence of a zero. Near a cone in particular a truncated angular Fourier series can overestimate the field substantially, even when the nodal value in the Galerkin trace agrees well with the exact marker value.

## Tests of the central wall and a genuine native wall

Set \(k=1\). At \(r=R\) the arc between \(\theta=j\Delta\) and \((j+1)\Delta\) couples outer chart \(e\) to inner chart \(i=e+j\bmod M\). If \(f\) is the vector of inner traces, \(P\) this piecewise permutation and \(I\) the vector of prescribed incident fields, the exact transmission equation away from interior disk resonances is
\[
    (T_{\rm in}-P^*T_{\rm out}P)f=P^*(\partial_r I-T_{\rm out}I).
\]
Here the trace and its permuted trace have finite Dirichlet energy. Both radial derivative maps are diagonal in angular Fourier coefficients, with multipliers \(J_{|m|}'(R)/J_{|m|}(R)\) and \(H_{|m|}^{(1)\prime}(R)/H_{|m|}^{(1)}(R)\). The computation uses continuous piecewise-linear angular elements with one common vertex value at each cone and exact cyclic character reduction. The Fourier symbols in the Galerkin matrix are summed over 48 aliases on either side. The center test retains the allowed regular modes through \(|m|=70\). For 80 angles in one cyclic sector, one real radius per angle minimizes \(|U|\) in \(3\le r\le4.7\). Its RMS is divided by the RMS on \(r=1.84\). The tests are numerical and have no certified discretization bounds.

| \(M\) | \(R\) | Relative incident angle | Central RMS, 24 elements/sector | Central RMS, 48 elements/sector |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 8 | 0.19 | 0.524 | 0.529 |
| 7 | 8 | 0.19 | 0.0698 | 0.0749 |
| 11 | 8 | 0.19 | 0.000553 | 0.000573 |
| 15 | 8 | 0.19 | \(8.61\,10^{-6}\) | \(8.40\,10^{-6}\) |
| 19 | 8 | 0.19 | \(2.77\,10^{-7}\) | \(2.72\,10^{-7}\) |
| 15 | 7.0148450572 | \(\pi/2\), marker zero | \(2.67\,10^{-5}\) | \(2.68\,10^{-5}\) |

To test a smooth **closed physical contour**, use
\[
        r=R+w\sin\tau,\qquad
        \theta=\pi+\frac{\Delta}{2}
                    +\left(\pi-\frac{\Delta}{4}\right)\cos\tau .
\]
This is a simple smooth ellipse in the polar chart of angular span strictly less than \(2\pi\). Its filled solid contains every marker strictly and leaves an open corridor in sector zero. For \(0<w<R-4.7\) the full central search band belongs to the same exterior as infinity. The inner face is evaluated on inner chart zero and the outer face on physical end zero. At the tips these charts match through sector zero. The following are arclength RMS values with incident amplitude one.

| \(M,R,\alpha\) | \(w\) | Inner face | Outer face | Full closed contour |
| --- | ---: | ---: | ---: | ---: |
| \(19,8,0.19\) | 0.25 | 0.0693 | 0.8755 | 0.6285 |
| \(19,8,0.19\) | 0.60 | 0.0491 | 1.0535 | 0.7673 |
| \(19,8,0.19\) | 1.20 | 0.0269 | 1.1672 | 0.8725 |
| \(19,8,0.19\) | 2.20 | 0.0764 | 0.9659 | 0.7535 |
| \(19,8,0.19\) | 3.00 | 0.0950 | 0.8974 | 0.7218 |
| \(15,7.0148450572,\pi/2\) | 0.05 | 0.0756 | 0.1576 | 0.1238 |
| \(15,7.0148450572,\pi/2\) | 0.25 | 0.0800 | 0.3025 | 0.2239 |
| \(19,7.0155848680,\pi/2\) | 0.05 | 0.0479 | 0.0999 | 0.0785 |
| \(19,7.0155848680,\pi/2\) | 0.25 | 0.0761 | 0.2597 | 0.1936 |

These values use 48 elements per sector, 800 arclength quadrature nodes and 135 or 145 angular orders on either side. For the thinnest tuned \(M=19\) contour the combined value at 24 elements was \(0.0780\). In the formal zero-width limit the two traces on the underlying arc chain still had RMS \(0.0511,0.0786\) (integrating the piecewise-linear traces directly). The exact central-sheet trace cannot vanish on any full circular sector at \(r=R\): character covariance would give zero on its whole boundary circle, leaving zero or a finite combination of regular disk eigenmodes inside. In either case it would agree there with an entire function decaying at real infinity; continuation through the corridor then contradicts the incident plane.

The cut may also be moved to a different radial curve on the **same** intrinsic cover. Add \(A(1-\cos M\theta)/2+B\sin M\theta\) to \(r\) above. This retains all markers strictly inside and can put both faces inside \(r=R\) on a sector. When the outer face is inside, continue end zero onto inner chart \(j\); when the inner face is outside, continue inner chart zero onto end \(-j\). Thus each evaluation follows the connected exterior of the specified smooth physical wall. At the tuned \(M=19,\ w=0.05\), fitting on the 24-element mesh gives \(A=-0.0669641,\ B=-0.00578695\). The closed-contour RMS is \(0.07084\) on that mesh and \(0.07144\) on the 48-element mesh (inner and outer faces \(0.04991,\ 0.08767\)). A separate search allowed two independent \(C^2\) parameters in every sector, using basis functions \((1-\cos M\theta)^2/4\) and \((1-\cos M\theta)\sin M\theta/2\). A grid of 70 choices per sector on the coarser mesh produced a refined combined RMS of \(0.07245\). The extra parameters did not improve the preceding contour in these searches.

At the untuned \(M=19,\ R=8,\ \alpha=0.19\), the exact marker value is \(0.04431736+0.23041526i\). The piecewise-linear cone vertex at 48 elements per sector differs by less than \(9.4\,10^{-7}\). In contrast truncating its exterior Fourier evaluation at 135 modes right at that same cone point can produce a magnitude above \(0.37\). For that reason the radial scan in the program starts at \(R+0.3\) and reports the absolute-sum far-tail bound for its finite outgoing expansion separately. Such a calculation leaves the near-tip segment and the true variational discretization error unresolved. In the tuned \(M=15\) example the estimates of \((|C_-|,|C_+|)\) from local cone circles of radii \(0.55,0.85\) are approximately \((0.00034,0.00191)\), \((0.00036,0.00205)\) at 48 elements per sector. These suggest isolated marker zeros; the radius dependence prevents treating them as a rigorous derivative test.

Increasing \(M\) can suppress the central residual while the tested native walls have a distinctly nonzero trace. Increasing \(M\) also closes the angular corridor, and shrinking the wall width gives a closed screen in a joint limit, with the central region cut off from infinity. Such a limiting geometry does not have the required connected exterior. The calculation has not produced an admissible counterexample.

For reproduction use the [mode-matching program](branched_plane_wave_native_contour.py). For example, from the repository root run the following. The first command tests the untuned central curves; the second includes the physical closed contour and the marker calibration.

~~~sh
OPENBLAS_NUM_THREADS=1 python scratchpad/branched_plane_wave_native_contour.py
OPENBLAS_NUM_THREADS=1 python scratchpad/branched_plane_wave_native_contour.py --sheets 15 19 --elements 24 48 --tune-markers --native
~~~
