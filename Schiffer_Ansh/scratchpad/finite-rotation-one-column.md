# Finite rotation and thirty observable angular coefficients

Let \(D\) be any bounded admissible three-dimensional sound-soft obstacle with connected exterior, illuminated by one traveling plane wave at \(k>0\). Choose an enclosing ball \(B_a(c)\) for the true obstacle. Center the measured field at \(c\), scale \(k\) to one, and use orthonormal spherical harmonics relative to the polar direction \(d\). The outgoing coefficients are defined by \(w=\sum_{\ell,m}g_{\ell m}h_\ell(r)Y_{\ell m}(\omega)\) in these coordinates. They are determined individually by the measured full complex far field, including the standard order-dependent outgoing phase. The unknown rival is any admissible sound-soft obstacle.

* If \(D\) has a rotational symmetry of any finite order \(q\ge2\) about \(c+\mathbb Rd\), then \(ka\le19/8=2.375\) implies uniqueness.
* Even without any symmetry of either obstacle, \(ka\le59/25=2.36\) implies uniqueness under the measured inequality
\[
 \sum_{\ell=1}^{15}|h_\ell(63/16)|
      \sqrt{\frac{2\ell+1}{4\pi}}
      \left(|g_{\ell,1}|^2+|g_{\ell,-1}|^2\right)^{1/2}
                  \le 2^{-16}.                                           \tag{1}
\]

Both tests allow arbitrary topology and an initially unbounded competitor size. The only geometric bound refers to the true body. The thirty coefficients in (1) need not vanish. In a finite rotation class they all vanish and the first result gives the larger radius. For a shape with just one half-turn the transverse profile and its dependence on axial height can be otherwise arbitrary. The two shape families are specified at the original shape without a genericity assumption.

## Experiment 1. Exclude protruding rivals using only symmetry of the true field

Suppose the true field \(u\) is invariant under a finite isometry group \(G\) fixing the incidence, and all its zeros in the exterior belong to an invariant bounded container \(\Omega\) with connected outside, containing the true solid. If \(\lambda_3^G(\Omega)>k^2\), every matching obstacle is contained in the true one. If additionally \(\lambda_3(D)>k^2\) or the true wall has no open analytic patch, there is unrestricted uniqueness. For the geometric container statements take an open regular container with a zero-free boundary and the true solid strictly inside.

Indeed the union \(A\) of the bounded components of the true complex nonzero field lies in \(\Omega\), as its whole outside has no zero. This union is invariant. If nonempty, \(\Re u,\Im u\) restricted to \(A\) are independent invariant real Dirichlet eigenfunctions at \(k^2\). Truncating their signs above a positive level gives the zero-trace statement even for irregular \(A\). Independence holds on every component by continuation to the traveling wave at infinity. Every such bounded component has a simple ground state below \(k^2\). The global first eigenspace of \(A\) consequently has eigenvalue below \(k^2\), and averaging a nonnegative first eigenfunction over \(G\) gives a nonzero invariant first eigenfunction. Extension by zero and min–max contradict \(\lambda_3^G(\Omega)>k^2\). The connected nonzero field rules out all protruding rivals. For a strictly smaller rival, a Dirichlet discrepancy contained in \(D\) costs three eigenvalues as above, or continuation forces an analytic true patch in the alternative stated. [Components and unrestricted rival comparison](connected-field.md) · [Invariant spectra](invariant-enclosure.md)

**What worked.** The set averaged is built exclusively from the true field. The rival can break every symmetry, and is first forced inside the true obstacle. **What failed.** Covariance of the true direct problem by itself does not equate columns of a nonsymmetric rival at different directions.

## Experiment 2. Remove the azimuthal orders \(m=\pm1\) from the physical modal estimate

Use the completed-square modal ellipsoid in the earlier general-radius proof. Set \(a_*=19/8\) or \(59/25\) even for smaller true obstacles, \(W_\ell=(2\ell+1)/(-n_\ell(a_*)/j_\ell(a_*)+\eta)\) and \(\mu=x\cdot d/r\). Its evaluation center \(Z_\eta(r,\mu)\) is unchanged since the incoming wave contains only \(m=0\) partial waves. In the weighted radius squared the second sum can be reduced to
\[
  \sum_{\ell\ge0} W_\ell |h_\ell(r)|^2 A_\ell(\mu),\qquad
  A_0=1,\qquad A_\ell=1-\frac{2(1-\mu^2)}{\ell(\ell+1)}P_\ell'(\mu)^2.
\]
In fact the spherical harmonics for \(m=\pm1\) have these two combined normalized squared magnitudes when divided by \((2\ell+1)/(4\pi)\). The remaining degrees give a nonnegative projector diagonal. True cyclic invariance kills both modes for every \(\ell\), since \(d\) is invariant and \(m=\pm1\) belongs to a nontrivial character for all \(q\ge2\). For a half-turn the exact remaining factor \((1+P_\ell(2\mu^2-1))/2\) is an optional sharper test, by the two-term addition formula. [Base ellipsoid and evaluation center](recentered-enclosure.md)

For (1), remove from the evaluation functional only the two modes in degrees \(1,\ldots,15\). The harmonic data have ellipsoid center zero on them. Compute the remaining functional by the above projector; bound the tail \(\ell\ge16\) with \(A_\ell=1\). On the deleted finite part, Cauchy–Schwarz at each \(\ell\) and the ordinary addition formula bound the absolute missing field by (1) whenever \(r\ge63/16\), using radial monotonicity of \(|h_\ell|\). The absolute perturbation of the output disk center is thus bounded by \(2^{-16}\). No upper bound on any other observed harmonic coefficient enters this condition.

**What worked.** Two low azimuthal orders account for a quantifiable share of the allowance for field zeros in transverse directions. A small measured contribution in these orders alone suffices; a large monopole or other angular orders need not be small. **Where it stops.** The geometric finite-rotation argument requires a rotation fixing the incidence. No Fourier coefficient is forced to vanish by that symmetry at an arbitrary oblique incidence.

## Experiment 3. Certify and compare two cylinders

The [interval check](halfturn_modal_certificate.py) uses the same rational Bessel Taylor bounds, IEEE outward-rounded interval operations and Legendre recurrence as the base certificate. For \(P'_{\ell+1}\) it uses \((\ell+1)P_\ell+\mu P'_\ell\). Only the first 16 degrees are used. With \(R_0=4\) for the cyclic proof and \(R_0=63/16\) for (1), the omitted modal weight sum is bounded by twice its first majorant, and the omitted squared Hankel sum by 128 times its first majorant at \(R_0\). Indeed the respective ratio bounds from the base proof are less than \(1/2\) and \(127/128\) by exact rational checks. The uniform remainder bound on the modal center is \(2^{-24}\). The check adds \(2^{-16}\) to that error for (1). The unprojected uncentered bound at \(r=14\) is less than one in both cases and remains so for every larger radius.

The cylinders have axial interval \(-19/4<z<111/16\); their common length is \(187/16\). The cyclic proof has transverse radius \(4\); (1) uses \(127/32\). For each rectangle possibly meeting the outside, the code requires at least one admissible multiplier with squared center norm strictly larger than the squared disk radius after accounting for both absolute errors. Radii below \(R_0\) lie in the cylinder. The numbers of unresolved rectangles by refinement level are

| Test | Initial rectangles tested | Unresolved counts |
|---|---:|---|
| Every cyclic order, \(a_*=19/8\) | 37,165 | 356, 292, 321, 343, 479, 533, 191, 0 |
| Criterion (1), \(a_*=59/25\) | 37,301 | 274, 180, 140, 73, 0 |

The cylinder Dirichlet eigenvalues are \((j_{|m|,s}/R)^2+(n\pi/H)^2\). In the cyclic invariant sector every nonzero \(m\) has \(|m|\ge2\), and \(j_{2,1}>4\). For \(m=0\), the second radial root exceeds \(3\pi/2>4\) by Bessel order interlacing. The rational check gives \((2.4/4)^2+(3\pi/H)^2>1\). Thus at most the first two axial levels with \(m=0,s=1\) occur at or below one. The third invariant eigenvalue is larger. Experiment 1 finishes, since even the first Dirichlet eigenvalue of the true ball is \(\pi^2/a_*^2>1\).

Under (1) the ordinary third eigenvalue of the slightly thinner cylinder already exceeds one. Indeed \(j_{1,1}>3.83\) and \((3.83/(127/32))^2+(\pi/H)^2>1\); higher azimuthal orders lie above it. The checks \(J_0(2.4)>0,\ J_1(3.83)>0,\ J_2(4)>0\) follow from alternating rational series and these arguments are below each respective second root. An arbitrary matching obstacle is contained in this cylinder by the exposed ray argument, so a nonempty equal-data discrepancy would have third eigenvalue at most one inside a container with third eigenvalue above one. [Ordinary third-eigenvalue and exposed-ray proof](recentered-enclosure.md)

**What worked.** The [floating survey](halfturn_modal_search.py) selected a direction-dependent cylinder; the complete boxes and rational spectral bounds provide the proofs. The default command checks all cyclic orders, and the argument \(\texttt{--moment-test}\) checks (1). **Where it stops.** This enclosure calculation uses the first-eigenvalue gap of the true ball in constructing the ellipsoid. The numerical constants are sufficient values, without a claim of optimality.
