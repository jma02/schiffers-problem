# A common monopole keeps the original forward cap on its inner aperture through 2.24

Let \(k=1\) and take the incident wave \(e^{ix}\). For a native contained in the closed disk of radius \(2.24\), a matching rival cannot have a rightmost supporting contact with
\[
       x\ge x_R=46735/8192,\qquad |y|\le3/32.
\]
This covers the three inner strips used in the 2.23 forward proof at both proposed reporting radii, 2.235 and 2.24. No horizontal enlargement is needed there. The existing coarse bound at native size 2.30 gives \(x\le57/8\), so the numerical proof covers the entire remaining range in \(x\). Reflection of the whole experiment across the incident axis covers negative ordinates. A complete 2.24 enclosure or singleton theorem would require the remaining supporting directions and the comparison graph. [2.23 forward strips](246-forward-cap.md) · [Coarse native-size bounds](204-face-cones.py)

At the flat contact \((x_R,0)\), optimizing a *single* native energy multiplier over a finite angular cutoff gave approximate smallest eigenvalues of \(+0.1126\), \(+0.0009\) and \(-0.118\) at 2.23, 2.235 and 2.24. The negative score persisted in that search up to a horizontal shift of \(5/128\). These diagnostic values do not bound all one-row choices. The certificate at 2.24 keeps the same physical monopole in fifteen energy inequalities. Its rigorous margin is \(2^{-12}\) in the common coordinates defined below. [Projective monopole test](230-projective-monopole.py)

## Proof

At a rightmost wall contact beyond the native disk, use the four jet rows \((U,U_y,U_{yy},U_x)\). The first two vanish and a third vanishing row is \((1-\rho)U_{yy}-\rho U_x\) for some \(0\le\rho\le1\), including the singular endpoint. Each of the fifteen phase and optical rows is a necessary native-disk inequality. At a fixed contact and curvature, add an affine linear combination of the vanishing contact rows to each inequality and minimize over every positive angular order. Write \(b_0\) for the same outgoing monopole in all rows, \(c=-1.125-0.375i\), and \(m=(1,\Re(b_0-c),\Im(b_0-c))\). A physical contact requires all fifteen lower quadratic forms \(m^t H_j m\le0\) for that common \(m\). The verifier proves that on the entire declared region at least one exceeds \(2^{-12}\|m\|^2\). The energy rows use the rotation \(\pi j/256\) and weights \(l/32,e/256\) specified by each stored integer triple \((l,e,j)\). [Wall equations and full angular tail](172-walls.md) · [Square completion](208-conditional-monopole.py)

For clarity, put \(F_n=H_n^{(1)}(r)e^{in\theta}\) for signed orders. The Cartesian derivatives satisfy \(\partial_x F_n=(F_{n-1}-F_{n+1})/2\) and \(\partial_y F_n=i(F_{n-1}+F_{n+1})/2\). Taking half the sum and \(1/(2i)\) times the difference with \((-1)^nF_{-n}\) gives the cosine and sine symbols. Each unit Cartesian derivative of order \(d\) is a sum of signed-order shifts with sum of absolute coefficients at most one. Thus either pure second spatial derivative of a jet of order \(d\) has modulus at most \(|H_{n+d+2}^{(1)}(r_*)|\), where \(r_*\) is a dyadic lower radius of the whole tile. This uses monotonicity of the Hankel modulus in its integer order and its radial decrease. On a rectangle with side lengths \(h_x,h_y\), bilinear interpolation encloses each finite symbol by the same convex combination of its four vertex values inflated by
\[
      (h_x^2+h_y^2)|H_{n+d+2}^{(1)}(r_*)|/8.
\]
For the incident wave, use the bound one for its nonzero jets. Orders through 24 use these enclosures. All higher orders use the native energy tail with derivative growth factors \((1,2,4,2)\). [Cartesian interpolation and interval products](244-paired-graph.md)

The affine contact dual is fixed over each curvature and spatial cell; floating-point solves only select its binary coefficients. With the homogeneous monopole held fixed, the completed form is concave in the finite jet symbols for fixed curvature, and concave in curvature for fixed symbols. The four inflated spatial vertices and both curvature endpoints therefore suffice. Each matrix is transformed from its row-specific rotated monopole to the common physical coordinates above. In each of the three projective charts, divide by the signed coordinate of largest modulus and enclose the remaining two coordinates in \([-1,1]^2\). A Bernstein subbox closes only if the same multiplier has every lower Bernstein ordinate, at all eight vertices, above \(3\cdot2^{-12}\). The chart normalization gives \(\|m\|^2\le3\) after division, proving the claimed margin. [Exact projective subdivision](230-projective-monopole.py) · [Forward aperture verifier](250-forward-projective.py)

The replay tested 503 spatial tiles and accepted 254, with 6,998 terminal curvature intervals and 210,904 projective chart nodes on the accepted tiles. The maximum spatial bisection depth was seven. The full rectangle can be replayed from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/250-forward-projective.py --jobs 2
~~~

A second aperture at the same reporting radius covers \(x_R\le x\le x_R+1/16\) and \(3/4\le |y|\le7/8\), again for the full curvature interval. This region includes the second low point of the single-row screen, now at the singular endpoint \(\rho=1\). The same certificate closed 32 spatial tiles, 1,037 curvature leaves and 78,734 projective chart nodes, at spatial depth five. This second result covers the local horizontal interval specified here.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/250-forward-projective.py --box 46735/8192 47247/8192 3/4 7/8 --jobs 2
~~~
