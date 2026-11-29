# Analytic surrounding walls for the asymmetric insert

Replacing the two inward faces by globally analytic loops removes their fourth-derivative seams. For the explicit pair below, inserting the asymmetric oval changes the far-field pattern of one unit traveling wave by approximately **0.217%** in relative angular RMS. Both obstacles have connected exteriors. The four finite characteristic ends still project into surrounding material.

## The pair

For each of two loops let \(P_j(t)=10^{-10}\sum_{m=-128}^{128}(a_{jm}+i b_{jm})e^{imt}\). The two arrays give the integer pairs in increasing order of \(m\). The surrounding solids are the bounded open regions enclosed by \(S(P_j(t))\), where \(S(x+iy)=x+0.012\sin(4y)+iy\). The first obstacle is their union. The second obstacle also contains the open region enclosed by the central exponential-curvature oval from the one-percent asymmetric trial. The physical wave is \(e^{ik(x\cos\alpha+y\sin\alpha)}\), where \(k=3.8317059702665555\) and \(\alpha=2\pi(247+0.31)/384\). [Integer coefficients](analytic_pair_trial_coefficients.json) · [Central oval and scaling](two-inward-faces-on-the-asymmetric-resonant-insert.md)

The coefficients come from 2,048 samples on each of the fitted inward-face loops. We multiply the discrete Fourier coefficients by \(\exp[-(0.022m)^2/2]\), retain degrees through 128, round, then apply the shear. The rounded coefficients define the surrounding shapes exactly. A scan on 800 nodes per component selected the incidence out of 384 directions, subject to chamber RMS above 0.61 and quadrature ratio above 0.155.

## Geometry checks

On 8,192 closed parameter cells per loop the checker encloses the pre-shear curves by Taylor disks. A bound on the fourth derivative follows by summing the absolute Fourier coefficients with weights \(m^4\). For two overlapping disks it bounds the velocity variation across both parameter cells. The least lower bounds on the tangent projection are 0.00147 and 0.16769. This checks local regularity and excludes self-intersections. Separate component enclosures and integer polygon winding checks show the filled components are disjoint and avoid the disk of radius 1.62. The shear has an explicit inverse and moves points by at most 0.012. Thus the final owners avoid the disk of radius 1.608, while the central oval lies in the radius-1.22 disk.

The verifier also pulls the interval enclosures for all four decay endpoints back by the exact inverse shear and checks their winding in the two pre-shear polygons. Endpoint 0 lies in the first owner, while endpoints 1, 2 and 3 lie in the second. These tests cover the previous coefficient box and the indicated orientation and scale intervals. Establishing the earlier closed parameter barrier for the new shapes would require a separate check. [Endpoint enclosures](counterexample_exponential_end_access.py)

## One-wave holdouts

The central curve in the scattering computation uses the existing finite Fourier approximation to the numerically tuned oval. The relative discrepancy is the RMS of the difference divided by the RMS of the native pattern, over 1,201 observation angles. Each holdout changes the surrounding-wall quadrature nodes and their phase. An independent solution with the negative native trace prescribed on the insert agrees with direct subtraction to within \(7\times10^{-14}\) in the discrete far-field normalization.

| Nodes per surrounding solid | Relative far-field RMS | Native trace RMS on insert | Chamber RMS | Quadrature ratio |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 0.00215406 | 0.0628640 | 1.06534 | 0.164962 |
| 1,400 | 0.00217157 | 0.0628386 | 1.06604 | 0.165059 |
| 1,800 | 0.00216905 | 0.0628432 | 1.06590 | 0.165043 |
| 2,200 | 0.00216946 | 0.0628425 | 1.06593 | 0.165046 |

The discrete measurements give evidence of distinct scattering patterns. A certified positive lower bound on the exact discrepancy would require a forward-solver error bound. [Reproduction script](analytic_pair_trial.py)

```sh
OPENBLAS_NUM_THREADS=1 uv run --with numpy==2.2.6 --with scipy==1.15.3 --with mpmath python scratchpad/analytic_pair_trial.py --geometry --scan --nodes 1000 1400 1800 2200
```
