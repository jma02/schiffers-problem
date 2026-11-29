# A fixed asymmetric dipole wall and the Taylor coefficients of an external disk array

We sought a smooth central obstacle whose two real interior Dirichlet modes could be continued to the field of an external sound-soft disk array under a single traveling plane wave. The geometric and field-matching conditions can be tested independently in this construction.

## An exactly double second eigenvalue at a specified deformation amplitude

Put $j=j_{1,1}$ and $\epsilon=0.009$. In units of $j/k$, specify a convex oval by its support function
\[
 h(t)=H+u\cos2t+v\sin2t+\epsilon p(t),\qquad
 p(t)=\cos3t+0.61\cos(4t+\pi/7).
\]
There are real controls $H,u,v$, with $u^2+v^2<0.1^2$, for which the second and third Dirichlet eigenvalues of this dimensionless oval are exactly $j^2$ and are isolated from their neighbors. Its physical rescaling has the desired eigenvalue $k^2$. The shape has no nonidentity Euclidean isometry. Its Steiner point is the origin by absence of first harmonics. The third and fourth harmonics have no common nonidentity rotation. A mirror axis at angle $\alpha$ would require $3\alpha\in\pi\mathbb Z$ and $4\alpha+\pi/7\in\pi\mathbb Z$, which are incompatible.

Here are quantitative details of the existence argument. For each $(u,v)$ in the closed control disk, adjust the mean $H$ to impose $(\lambda_2+\lambda_3)/2=j^2$. Adding a constant support height strictly enlarges the convex domain, so the eigenvalue average decreases strictly and continuously. Bracketing by disks gives a unique continuous choice with $|H-1|\le \sqrt{u^2+v^2}+0.01449$. All walls are strictly convex since $h+h''\ge0.88551-0.3-8\epsilon-15(0.61)\epsilon>0$. The first and fourth eigenvalues stay apart from the selected cluster. For instance after division of support heights by $H$ the whole family lies between disks of radii $0.870$ and $1.130$. Use $\lambda_1(B_1)<6$, $3.8<j<3.84$ and $\lambda_4(B_1)>25$ in Dirichlet domain monotonicity. All real eigenspaces can be identified inside a fixed $L^2$ space by zero extension, with continuous spectral projections as long as the levels stay separated.

On the parameter circle write $(u,v)=0.1(\cos2\varphi,\sin2\varphi)$, $0\le\varphi\le\pi$. Divide heights by $H$ and set $s=0.1/H$, so $0.0897<s<0.1130$. Compare the resulting domain to the ellipse $E$ of semiaxes $1+s,1-s$ and long-axis angle $\varphi$. The reference support is $\sqrt{1+2s\cos(2t-2\varphi)+s^2}$. The difference from $1+s\cos(2t-2\varphi)$ is at most $s^2/[2(1-s)]$ by rationalizing the square root. Including the perturbation $\epsilon p/H$ sandwiches every convex interpolation of the two supports between $(1-\delta)E$ and $(1+\delta)E$, for $\delta=0.027$. We check that the two dipole levels of $E$ stay separated throughout this interpolation.

After pullback of $E$ to the disk along its axes the operator is $-a\partial_{xx}-b\partial_{yy}$ with $a=(1+s)^{-2}$, $b=(1-s)^{-2}$. The disk dipoles $f_x=J_1(jr)\cos t$, $f_y=J_1(jr)\sin t$ have Rayleigh quotients $r_x=j^2(3a+b)/4$ and $r_y=j^2(a+3b)/4$. In the odd-$y$, even-$x$ sector the second eigenvalue is at least $36a$, since the next two candidate disk frequencies are $j_{1,2}$ and $j_{3,1}$, both larger than 6. The normalized squared residual at $f_y$ is $(b-a)^2 j^4(1-8/j^2)/16$. Indeed $\partial_{xx}f_y=(j^2/4)(-J_1(jr)\sin t+J_3(jr)\sin3t)$. The radial squared-integral ratio of $J_3$ and $J_1$ on this disk is $1-8/j^2$ by the Bessel product integral and recurrences at $J_1(j)=0$. The cosine mode derivative instead has $-3J_1(jr)\cos t$ in its fundamental order. [Bessel recurrences](https://dlmf.nist.gov/10.6.i) · [Bessel integrals](https://dlmf.nist.gov/10.22) · [Bessel zeros](https://dlmf.nist.gov/10.21)

The variational upper bound in the odd-$x$, even-$y$ sector is $r_x$. Temple's inequality bounds the lowest odd-$y$, even-$x$ level below by $r_y-\|(L-r_y)f_y\|^2/[(36a-r_y)\|f_y\|^2]$. Using the preceding interval for $s$ gives $r_x/j^2<0.951$, $r_y/j^2>1.106$, and a subtraction less than $0.008 j^2$. More explicitly the endpoints can be bounded using $0.807<a<0.843$, $1.206<b<1.272$, and $j^2<3.84^2$. The first and fourth ellipse levels lie outside this pair by comparison with the disk using $a,b$. Thus $\lambda_2(E)$ is the odd-$x$ branch in axes along the ellipse and $\lambda_3(E)/\lambda_2(E)>1.15$. This exceeds $[(1+\delta)/(1-\delta)]^2<1.115$. Domain monotonicity now proves simplicity all along the boundary interpolation.

As $\varphi$ increases through a half-turn, a continuous normalized long-axis mode of $E$ changes sign. It can be chosen positive in the $x>0$ half-ellipse and extended oddly, since it is the lowest odd-$x$ mode. Equivalently choose its sign continuously while the axis lengths vary along an interval and then rotate by $\varphi$. The line of second eigenfunctions on the ellipse parameter loop is consequently nonorientable. The interpolation above preserves simplicity, so the second eigenline on the actual boundary loop is also nonorientable. A globally simple second level on the control disk would extend this line bundle over a contractible space, which is impossible. Somewhere inside, $\lambda_2=\lambda_3$. The mean constraint gives the exact value and the spectral gap gives multiplicity exactly two.

This existence result is independent of the exterior illumination and of numerical tuning. It locates a true doublet within the specified control disk. By itself it does not certify that a particular floating-point parameter triple is an exact root or give a uniqueness theorem inside that disk.

## Matching a finite number of coefficients with a traveling wave

We next fix the numerically tuned oval at $k=8.9427588342$. Eliminating all but the two dipole coefficients in the central Bessel trace matrix gives the controls $(H-1,u,v)=(0.00036918301875265,0.00001147322261976,0.00000524377507845)$. The two reconstructed interior fields have maximum tested boundary residual $1.50\times10^{-15}$ at central order 50. The preceding existence argument encloses an exact doublet on the whole control disk. The tighter enclosure for the separate thirteen-owner candidate is given in the [local doublet proof](exact-doublet-within-the-peripheral-candidate.md).

Use the central basis $J_{|m|}(kr)e^{imt}/a_m$, where $a_m=(j/2)^{|m|}/|m|!$. We take the dipole coefficients of the physical one-wave field and use them to pick a linear combination of the two interior modes. Each other complex coefficient of their difference then gives two real conditions. Varying the radii and centers of each exterior sound-soft disk and the one incidence angle supplies the control parameters. The program differentiates the Graf addition equations with respect to all these controls. It also preserves two independent bulk quadratures on $kr=1.84$. The two endpoints below use the same fixed oval. [Solver](counterexample_tuned_dipole_array.py) · [Saved physical arrays](counterexample_tuned_dipole_jets.json)

| Number of disks | Highest matched order | Coefficient discrepancy through that order | First omitted order, coefficient norm | Actual native wall RMS | Actual native wall maximum | Relative error of best two-mode normal derivative fit |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 3 | $9.72\times10^{-15}$ | 4, $0.1620$ | 0.10961 | 0.20451 | 0.05392 |
| 18 | 5 | $5.81\times10^{-14}$ | 6, $0.12184$ | 0.07366 | 0.12150 | 0.04606 |

At owner multipole order 34 and central order 50 the two measured bulk RMS amplitudes are 3.0250, and both minor-to-major quadrature ratios are 0.3600. The smallest physical gaps between disks are 0.2302 and 0.1063. The physical obstacle traces at 127 fresh angles per disk have maxima $1.13\times10^{-13}$ and $3.54\times10^{-9}$ respectively. Direct evaluation of the plane wave plus outgoing multipoles on 1,001 fresh central wall locations agrees with its central Bessel series within $1.4\times10^{-14}$ in both cases. The augmented matching Jacobian at these records has smallest singular value 0.291 and 0.0529, respectively, in the program's stated coordinates. Attempts to reach order six with these starts left a residual.

The central wall in this particular experiment has an algebraic parametrization in $e^{it}$ because $h$ is a finite trigonometric polynomial. The repository's classification of algebraic rival walls against a native array of disjoint disks applies to this entire seven- and eighteen-disk experiment. It excludes complete analytic continuation to an exact counterexample here. The thirteen-owner case uses noncircular native walls. [Disk-array algebraic-patch result](../Schiffer_Ansh/scratchpad/disk-array-one-algebraic-patch-per-wall.md)

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_tuned_dipole_array.py --order 34 --central 50 --verify scratchpad/counterexample_tuned_dipole_jets.json
```

## Fixed doublet and thirteen noncircular physical owners

We repeated the coefficient experiment at the much closer [thirteen-owner candidate](counterexample_peripheral_exact_doublet_candidate.json). Its centrally inserted wall has a certified exact dipole doublet within physical distance $1.86\times10^{-14}$. We use the printed central wall in the numerical tests. Each of the thirteen owners has 11 real shape coefficients. The wave, its incidence, the inserted wall and both complex dipole amplitudes are held fixed during each continuation to numerical accuracy. The two complex auxiliary loads vanish at the endpoints of the bordered calculation. We checked the physical unbordered field independently with a combined-layer boundary integral and re-evaluated its entire angular jet by Fourier projection on two interior circles. [Coefficient matching and independent check](counterexample_peripheral_fixed_dipole_jets.py) · [Exact-doublet enclosure](exact-doublet-within-the-peripheral-candidate.md)

The linearization at the original tuned record gives the following joint result for the orders through $d$, excluding $\pm1$ by definition. Rows are normalized to unit Euclidean norm before computing the reported condition number. The least-norm step is computed in the 143 physical shape parameters before their bounded tanh radius map. For a consistent system of full row rank, this minimum-Euclidean-norm step is independent of positive row scalings.

| $d$ | Seed discrepancy at $\pm d$ | Cumulative condition number | Largest coefficient of least-norm step | Total Euclidean norm of step |
|---:|---:|---:|---:|---:|
| 6 | $5.07\times10^{-8}$ | 861 | $1.01\times10^{-7}$ | $4.18\times10^{-7}$ |
| 9 | $1.69\times10^{-8}$ | 1,038 | $8.22\times10^{-5}$ | $2.60\times10^{-4}$ |
| 10 | $3.90\times10^{-7}$ | 1,265 | 0.0125 | 0.0514 |
| 11 | $1.54\times10^{-7}$ | 1,658 | 0.0343 | 0.1007 |
| 12 | $9.07\times10^{-6}$ | 1,780 | 4.03 | 16.49 |
| 14 | $7.47\times10^{-6}$ | 17,604 | 119.6 | 483.65 |

In particular every solution of the full linearized degree-12 system requires at least one pre-tanh coefficient of magnitude at least $16.48/\sqrt{143}>1.37$, using the displayed rounded norm conservatively. The radius map has natural scale 0.12. The index-12 increase concerns the local efficiency of these particular controls. It leaves open paths involving large finite changes or other shape coordinates.

Staging the nonlinear solve reaches degrees 9 and 11. The maxima of the coefficient changes from the original geometry are $8.22\times10^{-5}$ and $0.03556$. The MFS-generated records had physical coefficient mismatches around $7.4\times10^{-11}$ in independent quadrature. One subsequent step used the physical combined-field residual and the original shape Jacobian, changing both records by at most $1.1\times10^{-9}$ in any owner coefficient. At 128 and 160 fresh quadrature nodes per owner, two independent extraction circles give joint errors below $6.3\times10^{-15}$ for degree nine and $8.3\times10^{-15}$ for degree eleven. The first omitted pair has norm $3.824\times10^{-7}$ for degree nine and $9.347\times10^{-6}$ for degree eleven. The full physical wall RMS values at those records are $9.22814\times10^{-6}$ and $9.37082\times10^{-6}$ respectively. In both cases the physical bulk RMS is 3.00327 and the quadrature ratio is 0.49512. Higher jet matching leaves a substantial residual in the full complex wall trace. [Degree-nine record](counterexample_peripheral_fixed_dipole_jet9.json) · [Degree-eleven record](counterexample_peripheral_fixed_dipole_jet11.json)

```sh
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_peripheral_fixed_dipole_jets.py --nodes 49 69
OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_peripheral_fixed_dipole_jets.py --verify scratchpad/counterexample_peripheral_fixed_dipole_jet11.json --degree 11 --nodes 96 128
```
