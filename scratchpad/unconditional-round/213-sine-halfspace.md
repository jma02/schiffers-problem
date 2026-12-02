# One shared sine coefficient excludes 25 opposite support pairs at 2.21

Scale the wavenumber to one, center the native disk at the expansion origin, and normalize the prescribed plane to \(e^{ix}\). Let \(d=b_{1,s}\) be the coefficient in the scattered term \(2dH_1^{(1)}(r)\sin\theta\). If a native obstacle fits in the **closed disk of radius 2.21**, a supporting contact in any of the five upper regions below requires \(\Im d>0\). In a reflected lower region it requires \(\Im d<0\). Thus no upper region can contain a contact simultaneously with any of the five lower regions for the same experiment. Positions and nonnegative curvatures can vary independently. The planar sound-soft, connected-exterior, one-sided \(C^{1,\mathrm{Dini}}\) hypotheses are those of the native-radius certificate. [Contact verifier](213-sine-halfspace.py) · [Wall regularity](172-walls.md)

Each upper region consists of nine closed polar cells about the stated point, at fixed listed normal. The radial grid spacing is \((59/2)/2^{14}\), and the angular spacing is \(2\pi/2^{15}\). Outward signed determinants with the angular boundary rays and exact squared-distance inequalities verify that every sample point is interior to its region.

| Face | Outward normal | Interior point | Additional subdivision depth |
|---:|---|---|---:|
| 4 | \((3/32,1)\) | \((11/8,917/256)\) | 0 |
| 5 | \((-9/32,1)\) | \((-7/16,1785/512)\) | 3 |
| 8 | \((1/4,1)\) | \((37/16,433/128)\) | 2 |
| 16 | \((0,1)\) | \((1,463/128)\) | 2 |
| Trim | \((1/8,1)\) | \((13/8,453/128)\) | 1 |

## The signed energy test

Write \(s_n=Y_n(a)/J_n(a)\), \(t_n=\lambda-s_n\), with weights \(w_0=1\), \(w_n=2\) for \(n>0\). The scalar native trace energy plus \(\lambda\) times the optical identity gives the upper bound zero on the sum of
\[
 w_n\{t_n|b_{n,j}|^2+2\Re(\ell_{n,j} b_{n,j})\},\qquad
 \ell_{n,c}=(\lambda-i)(-i)^n/2,\qquad \ell_{n,s}=0.
\]
To exclude a contact with \(\Im d\le0\), add \(2\gamma\Im d\le0\), \(\gamma\ge0\). This changes only \(\ell_{1,s}\), to \(-i\gamma/2\). Positive orders have \(t_n>0\) at every chosen multiplier. The monopole remains a free complex variable even when \(t_0\le0\). [Native trace identities](180-quadrature-budget.md)

For homogeneous coordinates \(h=(1,b_0)^t\), choose an arbitrary complex matrix \(V\) of three rows and two columns. At a supporting wall the three readings \(U,U_\tau,(1-\rho)U_{\tau\tau}-\rho U_v\) vanish for some \(0\le\rho\le1\). Add twice the real part of their pairing with \(Vh\). Write \(p,C_n,S_n\) for their incident and cosine/sine symbol columns, with the angular weight factored out. Completing the positive-order squares gives the necessary inequality
\[
 t_0|b_0|^2+2\Re(\ell_{0,c} b_0)
 +2\Re((Vh)^*(p+C_0 b_0))
 -\sum_{n>0}\frac{2}{t_n}
   \left(|\ell_{n,c}+(Vh)^*C_n|^2+
         |\ell_{n,s}+(Vh)^*S_n|^2\right)\le0.
\]
Its left side is a Hermitian quadratic form on \(h\). For the endpoint calculation the choices of \(V,\gamma,\lambda\) are fixed on each box and curvature subinterval. Positivity of the two-by-two matrix at both curvature endpoints excludes the closed subinterval by concavity for every fixed \(b_0\). Through order 16, the verifier encloses the diagonals and complex off-diagonal of each matrix. In the tail it uses \(\|h_0v_0+h_1v_1\|^2\le2\sum_j|h_j|^2\|v_j\|^2\) and the full four-power Fourier majorants. Reflection preserves the incidence and maps \(d\) to \(-d\), giving the opposite sign at each of the reflected lower regions. [Free-monopole method](208-conditional-monopole.md) · [All-order derivative bounds](172-jet-cert.py)

## Screening rigid copies of the polygon

At \(a=2.20\) the [floating-point screen](213-rigid-screen.py) tests rigid copies of the earlier polygon including its trim. Choose the physical branch \(\Im d\ge0\) and move the polygon upward. This relaxes the upper faces, where the opposite-sign result permits contacts on this branch, and tightens their reflected lower faces. The other sign uses the reflected polygon. Any full proof that covers a rigid copy inherits its original Dirichlet count by isometry. The axial tests must cover both signs of the physical ordinate. A translated gauge can be centered at the translated origin, with the usual active-face cone inequalities written relative to that center. [Polygon and spectral count](204-face-cones.md)

The screen samples nine positions on each active boundary segment and 17 curvature parameters at each position, including zero and the compactified upper endpoint. It tests optical and real-phase multipliers with a sign-constrained linear penalty on \(d\). It minimizes over the two real monopole coordinates by a Schur complement, then chooses a nonnegative sine penalty. It uses angular orders through 16. In addition to five vertical translations from zero to \(1/32\), it samples three rotations and translations. The rotation with \(\tan(\theta/2)=1/256\) and upward translation \(1/64\) gives a positive finite-order test at all 5,202 sampled readings, with the smallest reported Schur complement above 0.0503. This is a candidate geometry for the sign-dependent method. It still requires all-order interval bounds over every contact outside the polygon. The [unrestricted 2.20 polygon proof](208-conditional-monopole.md) uses a different enclosure. At 2.21 the rigorous conclusion here is the five local sign constraints and their 25 pairwise exclusions.

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/213-sine-halfspace.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/213-rigid-screen.py --rotate
```
