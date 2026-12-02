# A seven-row quartic SOS at the 2.24 contact

At native electrical radius \(56/25=2.24\), seven real-phase energy inequalities rule out a supporting-wall contact on the whole closed polar box with \(n_r=2^{14}\), \(n_\theta=2^{15}\) and indices \((864,21582)\), for every curvature coordinate
\[
                   127/1024\le \rho\le129/1024.
\]
The box contains the graph point at \(x=141/64\) on panel 69. The center \(\rho=1/8\) is the curvature at which the rank-two mixed-column model satisfies all unrestricted phase tests. The quartic certificate uses the common physical monopole throughout. The existing projective chart certificate covers a wider curvature range. [Physical quadratic forms and mixed-column test](230-projective-monopole.py) · [Mixed-column verifier](230-mixed-column.py)

Let \(v=(t,x,y)\) denote homogeneous coordinates in the centered frame. At \(t=1\), \(x+iy=b_0-(-9/8-3i/8)\). For the seven physical symmetric matrices \(H_j\) of the wall test, there are fixed rational positive semidefinite multipliers \(G_j\) such that
\[
 \sum_{j=1}^7 (v^{\mathsf T}H_jv)(v^{\mathsf T}G_jv)
              -\frac{1}{512}(v^{\mathsf T}v)^2
 \quad\text{is a sum of squares.}
\]
Thus some \(v^{\mathsf T}H_jv>0\) for every nonzero homogeneous monopole vector. A physical supporting contact would require all seven values to be nonpositive. The spatial verifier uses the same phase parameters, \(G_j\) and Gram correction on all 256 subboxes. Its affine jet coefficients are selected separately on each spatial subbox at \(\rho=1/8\) and held fixed at both endpoints. [Quartic verifier](232-quartic.py) · [Exact multipliers](232-quartic.json)

## Rational positivity check

The phase rows in the data use the quantization \((\lambda,\eta,k)=(L/32,E/256,K/16)\) of the existing real-phase verifier. The twelve integer vectors \(w\) in the multiplier table are divided by \(2^{16}\). For each row \(j\), sum their outer products to obtain \(G_j\).

The order-24 wall test bounds the six independent entries of each physical \(H_j\) outward, including the infinite angular tail. Convert each finite binary64 interval endpoint exactly to a fraction. Set each diagonal element of a lower matrix \(B_j\) to the corresponding lower endpoint and each off-diagonal element to its midpoint. For an off-diagonal half-width \(e_{ik}\), subtract \(e_{ik}s_k/s_i\) and \(e_{ik}s_i/s_k\) from the two associated diagonal elements, with \(s=(1,2/5,2/5)\). Each such pair bounds the off-diagonal uncertainty by a positive semidefinite two-by-two form. Consequently \(H_j-B_j\succeq0\).

In the monomial column \(m=(t^2,x^2,y^2,tx,ty,xy)\), form the symmetric Gram matrix of \(\sum_j(v^{\mathsf T}B_jv)(v^{\mathsf T}G_jv)\). Its six rational adjustments transfer equal quartic monomials between different Gram entries. The program subtracts \(\operatorname{diag}(1,1,1,2,2,2)/512\) and checks all six pivots by exact rational elimination. Replacing \(B_j\) by \(H_j\) adds products of positive semidefinite quadratic forms, each an SOS of quadratic polynomials. The endpoint certificates extend to every intermediate curvature because each fixed-dual wall lower form is matrix-concave in \(\rho\), and every multiplier is positive semidefinite. [Endpoint concavity](208-conditional-monopole.md)

In the uncentered coordinates \(w=(t,\Re b_0,\Im b_0)\) the same conclusion holds with margin \(1/8192\). Writing \(v=Tw\), the translation acts by adding \((9t/8,3t/8)\) to the last two coordinates. The lower two diagonal pivots of \(4I-(T^{-1})^{\mathsf T}T^{-1}\) are both 3, and their Schur complement is \(9/8\). Thus \(\lVert Tw\rVert^2\ge\lVert w\rVert^2/4\), and the difference of the corresponding quartic norms factors as a product of positive semidefinite quadratics.

## Replay and scope

The default verifies all \(16\times16\) equal spatial subdivisions at radial grid level 18 and both curvature endpoints, giving 512 positive Gram matrices. Adding `--anchor` instead checks the level-17 box \((6917,172656)\) containing the graph point. The code checks the anchor radii and angles outward, as well as containment of the entire tested box in panel 69's abscissa range. No projective chart subdivision is needed for either replay.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/232-quartic.py
```

The quartic test covers this local contact and curvature interval. Extending it across a full comparison graph requires further spatial and curvature certificates.
