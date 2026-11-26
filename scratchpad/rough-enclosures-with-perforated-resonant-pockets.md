# Rough enclosing walls and perforated pockets with an exact double eigenvalue

Write \(B_s=\{|x|<s\}\). Take \(b=2\), or fix any sufficiently large radial index \(b\) and let \(k_*=j_{1,b}\), the \(b\)-th positive zero of \(J_1\). The construction below gives smooth planar Jordan solids \(D_j\) and smooth strictly buried sound-soft solids \(K_j\) with connected exteriors. For all sufficiently large \(j\) they have the following properties.

- The chamber \(L_j=D_j^\circ\setminus K_j\) has an **exact double Dirichlet eigenvalue at the prescribed value** \(k_*^2\). The pair has trivial common Euclidean symmetry.
- Every fixed concentric circle of radius \(0<s<1\) meets material infinitely often. Every open ball compactly inside \(B_1\) meets material for all sufficiently large \(j\). The chamber fluid in \(B_2\setminus B_1\) has area bounded below independently of \(j\).
- Every traveling plane wave distinguishes \(D_j\) from \(K_j\) at \(k_*\). Every real phase of the enclosing conormal has at least four strictly alternating samples on the actual wall. The chamber doublet permits at most two for the conormal of any real chamber eigenfunction.

Given **any prescribed physical frequency \(k_0>0\)**, dilate both solids by the same constant \(k_*/k_0\). The new chamber has its exact double eigenvalue at \(k_0^2\). Pullback of the incident plane and the outgoing solution gives the same exclusion for every direction. This fixed dilation carries each concentric circle to a fixed concentric circle, scales areas by \((k_*/k_0)^2\) and preserves the trivial common symmetry.

The frequency index \(b\) is fixed before \(j\) tends to infinity. The sample count also gives separation along any sequence of frequencies tending to this same \(k_*\). It requires only the chamber Mosco limit and the exterior sign test below, so it covers nonsymmetric geometries well beyond the exact-doublet construction. [Wall phases for a perforated disk limit](all-wall-phases-for-a-perforated-disk-limit.md)

## A geometry with no prescribed clear inner circle

For \(j\ge4\) take the analytic radial wall
\[
              r_j(\theta)=2-\frac{2+\cos(3j^2\theta)}{j}.
\]
It encloses \(B_1\), approaches the radius-two circle uniformly in position and has unbounded slopes. Place one fixed filled ellipse \(E\) centered at \(z=(3/2,0)\), with semiaxes \(1/12,1/18\) inclined at \(\pi/4\) to \(z\). It lies strictly inside all sufficiently late walls. Tile the plane by regular hexagons of circumradius \(h_j=1/j\). In every closed cell contained in \(D_j^\circ\setminus(\overline B_1\cup E)\) put a closed disk of radius \(h_j/4\) at its center. On the fixed subannulus \(1.7<|x|<1.8\), the fluid area fraction converges to the positive fluid fraction of one cell, by counting cells that meet its boundary.

For \(2^m\le j<2^{m+1}\) put \(p=j-2^m\) and \(\delta=2^{-m}\). Insert one disk of radius \(\delta/2\) centered at \(((p+1/2)\delta,0)\). Its radial projection covers \([p\delta,(p+1)\delta]\). Each fixed radius in \((0,1)\) therefore meets a particle in every dyadic block. In each closed hexagon contained in \(B_1\) and disjoint from this moving disk, insert another disk of radius \(\exp(-j^4)\) at its center. These tiny disks make the material dense on the mesh scale, including away from the moving larger particle. All components are smooth separated solids, and their joint exterior is connected. Write \(\widehat L_j\) for the chamber before the small deformations below.

In a fixed container, for example \(B_3\), one has zero-extended space convergence
\[
                         H^1_0(\widehat L_j)\ \xrightarrow{\rm Mosco}\ H^1_0(B_1).
\]
Indeed a function vanishing on the cell particle satisfies \(\|v\|_{L^2(Q)}^2\le C h_j^2\|\nabla v\|_{L^2(Q)}^2\) in each occupied outer cell \(Q\), by scaling the Poincaré inequality on a hexagon with its center disk grounded. Compact exhaustion of \((B_2\setminus\overline B_1)\setminus E\) forces any bounded-energy weak limit to vanish there. Each extended function also vanishes throughout \(E\) and outside \(B_2\). Since the ellipse boundary has area zero, the weak limit is supported in \(\overline B_1\) and belongs to \(H^1_0(B_1)\). For strong recovery the relative \(H^1\) capacity in \(B_3\) of each radius-\(a\) particle in \(\overline B_1\) is \(O(1/|\log a|)\) as \(a\downarrow0\), by a logarithmic radial cutoff with fixed outer radius. Subadditivity bounds the total interior capacity by \(O(m^{-1}+j^2/j^4)\). Multiplying any smooth compactly supported disk test by one minus a cutoff equal to one near these particles gives strong recovery. Smooth density finishes the proof. [Daners, Dirichlet problems on varying domains](https://www.math.cmu.edu/~rcristof/pdf/WGSpring17/Daners%20-%20Dirichlet%20problems%20on%20varying%20domains.pdf)

## Tuning the nonsymmetric chamber to a prescribed double eigenvalue

Fix three small disjoint neighborhoods meeting the unit rim at angles \(\pi/6,\pi/2,5\pi/6\), inside \(0.9<|x|<1.1\) and away from the positive horizontal ray. Choose smooth compactly supported vector fields \(V_i\) in these neighborhoods with nonnegative, nonzero normal components on the rim. For small \(t\in\mathbb R^3\) let \(T_t(x)=x+\sum_i t_i V_i(x)\). These maps are diffeomorphisms, are the identity near \(E\), the outer wall and all sufficiently late moving radius-\(\delta/2\) particles, and deform the shell inside the fixed container. We seek \(t_j\to0\) so that \(L_j=T_{t_j}(\widehat L_j)\) has its double eigenvalue **exactly at** \(\lambda_*=k_*^2\).

If \(s_j\to s\) in a sufficiently small closed parameter ball, the spaces for \(T_{s_j}(\widehat L_j)\) converge in Mosco sense to the space for \(T_s(B_1)\). To see this pull back uniformly bounded weak sequences by \(T_{s_j}\). The pullbacks are bounded in \(H^1\), and strong \(L^2\) convergence identifies their weak limit with the pullback by \(T_s\). For recovery, push the strong undeformed recovery sequences forward. The composition operators are uniformly bounded in \(H^1\) and converge strongly on each fixed test, first on smooth functions by \(C^1\) convergence of the maps and then by density.

Let \(S_{j,t}\) be the compact zero-extended resolvent \((1-\Delta^D_{T_t(\widehat L_j)})^{-1}\) on \(L^2(B_3)\), and let \(S_t\) be its counterpart on \(T_t(B_1)\). The joint Mosco convergence just proved implies \(\|S_{j,s_j}-S_s\|\to0\). For bounded loads with a weak \(L^2\) limit, the shifted solutions converge strongly in \(L^2\) by bounded energies, compact embedding and Mosco testing. The limiting resolvent is compact. Applying this to a hypothetical violating sequence of unit loads proves the operator-norm assertion. The same argument gives norm continuity in \(t\) at each fixed \(j\) and for the limit. Compactness of the parameter ball now gives uniform norm convergence there.

Put \(\mu_*=(1+\lambda_*)^{-1}\). Since the disk doublet is isolated, one contour around \(\mu_*\) selects rank two for every small \(t\) and all sufficiently large \(j\). Denote its real orthogonal spectral projections by \(P_t,P_{j,t}\). They converge uniformly by the contour integral. Project a fixed real orthonormal disk dipole basis \(e_1,e_2\) with \(P_{j,t}\) and multiply this pair on the right by the inverse square root of its Gram matrix. Shrink the ball so the Gram matrix is uniformly close to the identity. This prescribes a continuous orthonormal frame and gives a real symmetric matrix \(M_j(t)\) for \(S_{j,t}\) on the selected window. The identical prescription with \(P_t\) gives \(M(t)\), with \(M(0)=\mu_*I\) and \(M_j\to M\) uniformly.

At zero, the polarized Hadamard formula for the double Dirichlet level gives
\[
    \partial_{t_i} M(0)=\mu_*^2\int_{\partial B_1}
      (V_i\cdot\nu)\,H H^T\,ds,\qquad
    H=(\partial_\nu e_1,\partial_\nu e_2)^T
          =C(\cos\theta,\sin\theta)^T,\quad C\ne0 .
\]
One may compute the derivative in a smooth frame on the pulled-back disk. A continuous orthogonal change to the chosen frame, equal to the identity at zero, leaves the linear term at a scalar matrix unchanged. For the three prescribed angles the three pointwise matrices \(HH^T\) span \({\rm Sym}(2)\). Their trace and traceless coordinates are proportional to \((1,\cos 2\theta,\sin 2\theta)\), and the three doubled angles give distinct noncollinear points of the unit circle. Take the three velocity supports sufficiently localized to preserve this rank under integration. Thus \(t\mapsto M(t)-\mu_*I\) has invertible derivative at zero. [Polarized shape derivative and three controls](three-local-wall-controls-retune-a-single-opening.md) · [Lamberti and Lanza de Cristoforis, persistence of eigenvalues and multiplicity](https://www.research.unipd.it/handle/11577/2468876)

Identify \({\rm Sym}(2)\) with \(\mathbb R^3\). On every sufficiently small parameter sphere the limiting map differs from its invertible linearization by less than the minimum norm of that linearization there. Its Brouwer degree at zero is consequently \(+1\) or \(-1\). Uniform matrix convergence preserves the degree on each such ball for all sufficiently large \(j\). Thus each late \(M_j(t)\) equals \(\mu_*I\) at some \(t\), and the solutions can be chosen with \(t_j\to0\) by using successively smaller balls. This enforces the target eigenvalue with multiplicity exactly two, since the spectral window has rank two. Arbitrarily shaped perforations in the original chambers are allowed in this argument whenever they have the same disk Mosco limit. This uses the classical stability principle for transverse multiple eigenvalues. [Colin de Verdière, Sur une hypothèse de transversalité d’Arnold](https://doi.org/10.1007/BF02566761) · [Jammes, Definition 6.1 and uniform perturbations of the finite-dimensional form](https://math.univ-cotedazur.fr/u/pjammes/publications/witten12.pdf)

The near-identity maps retain that Mosco limit, the dense interior material, the fixed-circle intersections and the positive exterior fluid area. The ellipse remains the unique component with diameter bounded below as \(j\to\infty\). Every isometry of \(D_j\) fixes its centroid \(0\), by its rotational symmetry. A common isometry must also fix the center \(z\) of \(E\). The sole nonidentity possibility is reflection in the line \(0z\), which does not preserve the tilted ellipse. In a construction having a common rotation of order three, matching one incidence would rotate to three independent chamber fields and already exclude a match at an exact doublet. Here the fixed macroscopic ellipse destroys all common rotations before the three deformations are applied. [Rotated illuminations at a protected doublet](radiation-at-a-protected-multi-opening-doublet.md)

## Four alternating measurements on the moving wall

On a compact strictly illuminated arc of the radius-two disk where \(d\cdot x\) varies monotonically and \(-d\cdot\nu\) is bounded below, the physical conormal has expansion
\[
             q_{B_2}(x;k,d)/k
               =e^{ikd\cdot x}\big(2i\,d\cdot\nu(x)+o(1)\big).
\]
Take one arc and rotate it with \(d\). Its projected width is positive and fixed. At sufficiently large \(k\), for every real phase \(\alpha\) four consecutive half periods can be sampled at the extrema of \(\Re(i e^{ikd\cdot x-i\alpha})\) in the arc. The leading term has a uniform sign margin at the samples. Rotation invariance gives the same threshold for every direction. Since \(j_{1,b}\to\infty\), this applies to every sufficiently large fixed radial index \(b\). [Melrose and Taylor, corrected Kirchhoff approximation](https://www.sciencedirect.com/science/article/pii/0001870885900933) · [Illuminated boundary-current expansion](https://arxiv.org/abs/1609.02216)

Two finite parameter choices can be checked without a high-frequency threshold. In the second row replace the limiting radius \(2\) in the outer radial graph and the exterior solve by \(R=13/8\), start at sufficiently large \(j\), and use \(1.2<|x|<1.3\) for the positive fluid area. The same ellipse fits strictly inside this reference circle, and all three rim controls stay inside \(1.1\).

| Outer radius \(R\) | Radial index \(b\) | \(m\) bracketing \(k_*\) in \([m,m+1]/2^{26}\) | Fourier degree | Minimum strict changes on the outer semicircle, over all phases |
|---|---|---|---|---|
| \(2\) | \(2\) | \(470808051\) | \(27\) | \(12\) |
| \(13/8\) | \(3\) | \(682729889\) | \(30\) | \(14\) |

Here the exterior disk parameter is \(Rk_*\), while the pocket disk has radius one. At the indicated endpoints the validated signs of \(J_1\) are respectively \((-,+)\) and \((+,-)\). The existing zero count identifies the second root near \(7.0156\). The root in the bracket near \(10.1735\) is the third, since successive positive zeros of \(J_1\) are more than \(\pi\) apart. This follows by applying the interval Dirichlet Poincaré inequality to \(\sqrt{x}J_1(x)\), whose one-dimensional Schrödinger potential is \(3/(4x^2)>0\). [Zero count and outward-rounded modal enclosures](../Schiffer_Ansh/scratchpad/disk_flux_signs.py)

The first row also lies within reach of a Courant index test for this particular chamber limit. Only eight disk eigenvalues are strictly below \(j_{1,2}^2\), whereas the measured \(24\) cyclic alternations force at least thirteen incident chamber nodal domains. The two-alternation bound proved here applies for arbitrary fixed radial index \(b\), even as that lower spectral count grows. [Nodal index from wall alternations](../Schiffer_Ansh/scratchpad/planar-sign-changes-and-angular-leakage.md)

The table uses 513 ordered samples at dyadic cosines and both projective phase charts \((1,t),(t,1)\), \(-1\le t\le1\), each cut into four intervals of length \(1/2\). At each sample an interval receives a sign only when its two endpoint projections have that same strict sign after subtracting the error allowance. Affine dependence secures that sign throughout the interval. The total projection error bounds were below \(0.000333\) and \(0.000429\), respectively. Reflection in the incident axis doubles the semicircle count on the full circle, and rotation gives the result for all directions. The following reproduces the check with the existing outward-rounded routines, from the scratchpad directory. [Projection sign calculation](disk_endpoint_all_phase_signs.py)

~~~python
import numpy as np
from disk_endpoint_all_phase_signs import (
    changes_for_both_endpoints, chebyshev_samples, coefficients, orders,
)

cases = [(2, 470808051, 27, 12), (13/8, 682729889, 30, 14)]
for radius, m, degree, minimum in cases:
    lo, hi = np.array([[m], [m+1]]) / 2**26
    left_j, right_j = orders(lo, lo, 1)[1][0], orders(hi, hi, 1)[1][0]
    assert (left_j[1][0] < 0 < right_j[0][0]
            or right_j[1][0] < 0 < left_j[0][0])
    real, imag, radii = coefficients(radius*lo, radius*hi, degree)
    samples = chebyshev_samples(degree)
    re, im = (real @ samples)[0], (imag @ samples)[0]
    error = float(radii[0]) + 1e-8
    counts = [
        changes_for_both_endpoints(base + (i/2)*slope,
                                   base + ((i+1)/2)*slope, error)
        for base, slope in ((re, im), (im, re))
        for i in range(-2, 2)
    ]
    assert min(counts) == minimum
~~~

For the rough graphs ordinary smooth tests in fixed angular sectors suffice. If \(d_j\to d\), \(k_j\to k_*\), the true \(D_j\) totals extended by zero converge weakly in \(H^1(B_3)\) and strongly in \(L^2(B_3)\) to the extended \(B_2\) total. Indeed the exterior Dirichlet spaces in \(B_3\) converge by squeezing between concentric disks of radii \(2-3/j\) and \(2\). Use the exact outgoing Dirichlet-to-Neumann condition on \(\partial B_3\). A normalized unbounded sequence would have a homogeneous outgoing limiting solution by Mosco test recovery. Exterior uniqueness, compact \(L^2\) embedding and the fixed-circle Gårding bound contradict its unit norm. Bounded solutions pass to the physical limit by the same variational test. [Exterior compactness on a fixed reporting ball](mosco-stability-of-nonzero-chambers.md)

For each of the four limiting samples choose a nonnegative smooth function \(\phi\) supported in a disjoint angular sector near that point, positive at the point and with support small enough that the limiting projected conormal has one strict sign there. If \(U_j\) denotes the extended true total and \(q_j\) uses the normal from its solid into the exterior, Green's identity gives
\[
     \int_{\partial D_j}\phi\,q_j\,ds
       =\int_{B_3}\!\big(k_j^2 U_j\phi-\nabla U_j\cdot\nabla\phi\big)\,dx.
\]
The right side converges to the disk pairing. For phases \(\alpha_j\to\alpha\), the four projected pairings consequently have their strict alternating signs for all large \(j\). Each actual wall has a point of the corresponding sign in each sector. The radial graph meets the sectors in their prescribed cyclic order, regardless of its slopes or arclength. Compactness of directions and phases gives the assertion simultaneously for every real phase and incident direction.

The chamber sign bound applies in the fixed container \(B_3\). Extend its eigenfunctions and their conserved current by zero across both the material and \(\partial D_j\). The stream function and the selecting annulus in \(B_1\) then lie in the same fixed container at every stage. The spectral lower bound outside the selected curve uses the weak Mosco condition there. Sign propagation from that curve uses only the smoothness and Jordan property of the individual enclosing wall. Consequently each real member of the chamber doublet has at most two wall alternations for all sufficiently large \(j\). At a far-field match its real physical quadratures would carry the actual enclosing conormals, contradicting the four wall samples. The same argument on a hypothetical sequence of matches at arbitrary frequencies tending to \(k_*\) gives the asserted exclusion there. [Stream-function proof and sign propagation](all-wall-phases-for-a-perforated-disk-limit.md)

The Mosco sign argument works for any sequence of inner geometries with the stated limit, including ones with independently shaped outer-cell particles of fixed minimum occupied fraction and interior particles of vanishing total capacity. The usual fixed enclosing-wall continuation argument needs a common physical wall patch and a uniform inward analytic collar. The oscillating graphs here supply neither hypothesis. Exterior convergence at the limiting radius-two wall gives the four signed tests, while the hard annulus limit for the inner obstacles retains a separate resonant unit disk in the interior. Exterior uniqueness alone leaves its two chamber modes available. [Fixed-wall continuation comparison](measured-wall-signs-at-a-hidden-disk-resonance.md) · [Weak exterior tests and sealed resonances](../Schiffer_Ansh/scratchpad/filled-wall-limit-resonant-band.md)
