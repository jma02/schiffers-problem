# An extra radial root in the continued physical field of a disk

Take the radius-two sound-soft disk in the plane, \(k=1\), and the incident plane \(e^{ix_1}\). Its outgoing total field continues from its physical exterior to \(r>0\). In polar coordinates it has a transverse zero in the closed square with center
\[
 (r_0,\theta_0)=2^{-45}(5844085834622,\ 10580563781511)
               \simeq (0.16609890948,\ 0.30071770941)
\]
and radius \(h=2^{-30}\) in each coordinate. On the same angular interval the physical root \(r=2\) is simple in \(r\).

At the angle of the transverse zero the radial slice therefore has two real common roots of \(U,U^\#\) in the two respective local windows, where \(U^\#(r,\theta)=\overline{U(\bar r,\bar\theta)}\). In the wall window the common factor \(r-2\) persists. In the interior window the real Jacobian in \((r,\theta)\) is invertible, so the holomorphic gradients of \(U,U^\#\) are independent. Their zero hypersurfaces meet only at that point in a sufficiently small complex neighborhood. The generic radial gcd in this second window is one, even though the angular slice through the point has an additional simple common root. Reflection gives another such window below the incidence axis.

The certificate concerns the analytic continuation inside the measured disk. A material-exclusion test that requires a region already known to be fluid has no such input in this interior square. The example tests the distinction between a root of one radial slice and a persistent common factor.

## Series and uniform remainder

Write \(H_m=H_m^{(1)}\), \(\epsilon_0=1,\ \epsilon_m=2\) for \(m>0\). Separation of variables with the Dirichlet trace gives
\[
 U(r,\theta)=e^{ir\cos\theta}-
       \sum_{m\ge0} A_m H_m(r)\cos(m\theta),\qquad
 A_m=\epsilon_m i^m J_m(2)/H_m(2).
\]
The regular plane expansion supplies the coefficients and each Hankel term is outgoing. The estimates below prove local convergence with two derivatives on the entire path \(r\ge5/32\) from the exterior to the stated box. The same recurrence with a radius-dependent constant works on every compact subinterval of \(r>0\), and the resulting Helmholtz field is real analytic. [Plane-wave expansion](https://dlmf.nist.gov/10.12) · [Outgoing Hankel asymptotic](https://dlmf.nist.gov/10.17)

Poisson's integral gives \(|J_m(2)|\le1/m!\). Put \(b_m=-Y_m(2)\). Directed evaluations check \(b_3>1\) and \(b_3>b_2>0\). The recurrence \(b_{m+1}=m b_m-b_{m-1}\) then gives \(b_m\ge(m-2)!\) for \(m\ge3\). Therefore \(|A_m|\le 2/[m!(m-2)!]\). Nicholson's integral shows \(|H_j(r)|\) decreases on \(r>0\), since \(K_0\) is positive and decreasing there. At \(r=5/32\) both \(|H_0|,|H_1|<8\). On \(r\ge5/32\) the order recurrence and \(2/r\le12.8\) give \(|H_m(r)|\le8\,14^m(m-1)!\) for \(m\ge1\). [Poisson integral](https://dlmf.nist.gov/10.9.E4) · [Nicholson integral](https://dlmf.nist.gov/10.9.E30) · [Bessel recurrences and derivatives](https://dlmf.nist.gov/10.6)

Use \(H'_m=(H_{m-1}-H_{m+1})/2\) twice. For each partial derivative of total order at most two in \((r,\theta)\), the omitted summand for \(m\ge100\) has magnitude at most
\[
 T_m=\frac{3136 (m+1)^3m(m-1)14^m}{m!}.
\]
Indeed a differentiated Hankel factor is bounded by the largest of the above upper bounds through order \(m+2\), and angular differentiation costs at most \((m+1)^2\). The consecutive ratio is \(14(m+2)^3/[(m+1)^3(m-1)]<1/2\). The whole remainder is bounded by \(2T_{100}<3\cdot10^{-30}\).

## Interval calculation

The verifier takes outward-rounded Bessel and trigonometric values from MPFR, using exactly represented dyadic input arguments. It handles the incident phase \(r_0\cos\theta_0\) by evaluating at a dyadic midpoint and adding the argument uncertainty by the Lipschitz bound. Subsequent interval endpoints use rational arithmetic with optional outward dyadic rounding. For the whole-box Hessian, bound \(|H_j(r)|\) by the endpoint value \(|J_j(r_0-h)|+|Y_j(r_0-h)|\) in each retained order, using Nicholson monotonicity. [MPFR rounding and special functions](https://www.mpfr.org/mpfr-current/mpfr.html)

Put \(f=(\Re U,\Im U)\) and \(M=\left(\begin{smallmatrix}1738&-255\\1107&342\end{smallmatrix}\right)\). The verifier bounds \(\|f(r_0,\theta_0)\|_\infty<7\cdot10^{-11}\) and \(\|Df(r_0,\theta_0)-M\|_\infty<0.6\) in the induced matrix norm. On the full box its complex Hessian entries \(rr,r\theta,\theta\theta\) have magnitudes below \(1781000000,\ 275000000,\ 45680000\), respectively. The map \(x\mapsto x-M^{-1}f(x)\) consequently has Lipschitz constant less than \(1/50\), and its central displacement plus \(h/50\) is less than \(h\). It has a unique fixed point in the square. The same derivative bound makes \(Df\) invertible there.

At the true wall the Bessel Wronskian gives \(i\pi U_r(2,\theta)=\sum_m\epsilon_m i^m\cos(m\theta)/H_m(2)\). The verifier bounds this series at \(\theta_0\) and its angular Lipschitz constant on the box. The respective tails after order 99 are at most \(4/98!\) and \(400/98!\), from \(b_m\ge(m-2)!\) and the consecutive ratios. The resulting modulus exceeds \(1/100\) throughout the angular interval. [Wronskian](https://dlmf.nist.gov/10.5.E3)

From the repository root, run the following command. It uses Python 3, the system MPFR shared library and the local MPFR helper from [the guard verifier](29-guard-check.py).

```sh
python3 scratchpad/unconditional-round/54-disk-check.py
```

The verified output is

```text
k=1, disk radius=2, r and theta center numerators over 2^45: 5844085834622 10580563781511
box radius: 2^-30
center residual infinity norm < 7e-11
box Hessian (rr, r-theta, theta-theta) < (1781000000, 275000000, 45680000)
tail after orders 0 through 99 < 3e-30
physical wall in the same angular interval: |i*pi*U_r(2,theta)| > 1/100
contraction constant < 1/50; unique transverse zero in box
```
