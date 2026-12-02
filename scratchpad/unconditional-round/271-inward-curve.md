# An inward forward correction for the shifted roof at 2.27

Let \(Y\) be the physical 2.225 spline. On the axial interval of the 2.26 comparison, set \(G(x)=Y(x-1/8)+f(x)\). The correction \(f\) starts with zero height and zero slope. Integrate the following successive constant second derivatives. Every interval not listed has zero second derivative. [Shifted comparison](265-shifted-roof.py)

| Abscissa interval | \(f''\) |
| --- | ---: |
| \([3/2,7/4]\) | \(-1/32\) |
| \([7/4,2]\) | \(-7/64\) |
| \([2,9/4]\) | \(0\) |
| \([9/4,5/2]\) | \(3/64\) |
| \([5/2,23/8]\) | \(11/128\) |
| \([23/8,13/4]\) | \(251/5760\) |
| \([13/4,15/4]\) | \(0\) |
| \([15/4,17/4]\) | \(-193/3840\) |
| \([45/8,183/32]\) | \(-1/8\) |

At the interior bottleneck \(67/32\), the correction has height \(-79/8192\) and slope \(-9/256\). At \(17/4\), both the height and slope return exactly to zero. At the end of the final curvature change, \(183/32\), the height is \(-9/16384\) and the slope is \(-3/256\). Continuing that slope to the right cap gives height \(-3885/2097152\). All breakpoints are existing shifted-panel boundaries. An exact rational check verifies \(G''\le0\), equality of height and slope across all 102 panels, and \(-289/11264\le f\le0\). It checks every possible interior quadratic extremum. Every tangent remains strictly outside the native radius-2.27 disk, with a conservative squared-distance lower bound greater than 10.92. Thus the region bounded by \(\pm G\) lies within the shifted spectral comparison already used at 2.26. [Exact geometry](271-inward-curve.py)

Near \(x=2.1\), the numerical phase-bank margin favored a decrease in slope. At \(x=2.09375\) on the right of the knot its centered finite differences were approximately \(+7.09,-9.61,+0.10\) per unit of height, slope and second derivative. The negative curvature accumulated between \(3/2\) and 2 produces the favorable negative slope across the bottleneck. On the left side of the front knot \(x=183/32\), the corresponding sensitivities were approximately \(+4.68,+4.80,-2.01\). There the short downward-curvature change itself supplies the principal gain. These slopes describe the finite sampled model.

A separate nominal order-24 calculation optimized an adverse continuous monopole direction and added locally optimized phase rows. Each column applies its stated change independently to the unmodified graph. The final column uses the actual corrected height, slope and curvature together. The minima at these sites occurred at the curvature floor among the three tested fractions 0, 0.055 and 0.13.

| Contact abscissa | Original | Height +1/64 | Slope −1/64 | Second derivative −1/16 | Integrated correction |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 7/4, left | −0.0247 | 0.1125 | 0.0775 | 0.1460 | 0.0969 |
| 67/32, right | −0.1798 | −0.0506 | −0.0146 | −0.1337 | 0.1151 |
| 9/4, left | −0.1151 | 0.0072 | 0.0544 | −0.0809 | 0.1567 |
| 183/32, left | −0.0761 | −0.0081 | −0.1420 | 0.0407 | 0.0929 |
| Right cap | 0.2869 | 0.3893 | 0.2002 | 0.3847 | 0.2089 |

On the corrected roof, a nonlinear screening pass at the endpoints and midpoint of every panel 50–101, three vertical offsets and seven curvature fractions gave minimum sampled projective score 0.08415 on the left of \(183/32\), followed by 0.09831 on the left of \(7/4\). Independent outward checks closed the complete curvature continuum on the two boxes ending at these abscissas with horizontal width and vertical-offset range both \(1/1024\). [Forward interval verifier](271-forward-roof.py) · [Phase and optical rows](271-forward-rows.json)


At native radius \(227/100\), the complete forward verification in \(W=(69/64)Q\) closed all 41 consecutive panels covering \([11/8,47759/8192]\), including the full vertical contact range above the unshifted-in-height graph \(G\). It accepted 5,254 Cartesian rectangles, 40,613 curvature leaves and 7,951,995 projective subdivision nodes on those accepted rectangles. Each forward row uses the integer encoding \((128\lambda,1024\eta,64k)\). The unchanged prefix \(x<11/8\) requires its own physical contact bounds. [Full forward manifest](271-forward-replay.tsv)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/271-forward-roof.py --jobs 16
```
