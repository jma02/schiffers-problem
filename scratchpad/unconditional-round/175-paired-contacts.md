# A common trace with two opposing wall contacts

At native radius \(a=43/20\) and wavenumber one, the optical identity and the native trace-energy inequality allow simultaneous horizontal supporting jets at
\[
               (x,y)=(5/2,\ \pm10/3).
\]
Both contacts have pressure zero, tangent derivative zero and curvature \(1/39\). In particular, requiring a rival to extend above and below heights \(3.1\) still leaves a common trace that passes these conditions. This construction concerns the relaxation to finitely many wall readings. A native scattering obstacle realizing the trace, or a closed rival wall realizing the jets, would require further conditions.

Take the incident field \(p=e^{ix}\) and even outgoing field
\[
   U-p=\sum_{n=0}^4 w_n b_n H_n^{(1)}(r)\cos(n\theta),\qquad
   w_0=1,\quad w_n=2\quad(n\ge1).
\]
Write \(z_n=b_n i^{-n}\), \(t_n=Y_n(a)/J_n(a)\). The optical identity is \(L=0\), and the native trace inequality is \(E\le0\), where
\[
 L=\sum_{n=0}^4w_n(|b_n|^2+\Re z_n),\qquad
 E=\sum_{n=0}^4w_n(-t_n|b_n|^2+\Im z_n).
\]
These give the simultaneous multiplier inequalities \(E+\lambda L\le0\). Expanding the centered ball with inverse weight \(\lambda-t_n\) and center \(-i^n (\lambda+i)/(2(\lambda-t_n))\) gives the same formulas. The coefficients above order four are set to zero. [Trace-energy derivation](../quantitative-trace.md) · [Centered scattered coefficients](161-shifted-enclosure.md)

At the upper point impose \(U=U_x=U_{xx}-U_y/39=0\). The angle there has cosine \(3/5\), sine \(4/5\) and radius \(25/6\). At the lower point reflection gives the three equations with the outward normal reversed. Set
\[
 b_3=-0.0695+0.4034i,\qquad b_4=s-0.1081i,\quad
 -0.17165\le s\le-0.17162.
\]
Solving the three complex linear equations determines \(b_0,b_1,b_2\) affinely in \(s\). The interval verifier bounds the determinant away from zero and checks \(t_n<4\) for all five orders. Thus \(E+4L\) is convex on the segment. At both endpoints it is below \(-0.10\), while the corresponding values of \(L\) are respectively above \(0.0012\) and below \(-0.0013\). The intermediate value theorem supplies the trace with \(L=0\) and \(E<-0.10\). [Interval verifier](175-paired-contacts.py)

Run from the repository root with NumPy available.

```sh
uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/175-paired-contacts.py
```

A floating-point pilot instead used the two normals \((5/8,\pm1)\). A tentative enclosure clipped by \(5x/8+y\le4.4268\) had third grid eigenvalue near one at spacing \(1/16\). For two independent contact positions in that enclosure and two nonnegative curvatures, two searches minimizing the projected trace deficit with orders through 16 gave a minimum near \(+0.473\), at reflected contacts \((3.2334,\pm2.4059)\) and zero curvature. Positive values indicate exclusion. These searches leave the continuous two-point minimum, the angular-order tail, and the clipped spectral enclosure unverified. The established radius \(17/8\) uses a separate certificate. [Verified radius](179-radius.md)
