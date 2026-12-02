# The unshifted rear graph through native radius 2.27

Let \(Y\) be the original fitted graph of 237, with **zero vertical offset**, and let \(Q\) be the undilated preliminary polygon of 245. At native radius \(a=227/100\), a maximizing upper contact to \(Y\) is excluded on the full region
\[
 -89/32\le x\le-21/16,\qquad y\ge Y(x),\qquad (x,y)\in (69/64)Q .
\]
The pressure, tangent and supporting second-derivative conditions use the actual graph slope and every curvature parameter from the geometric floor through 1. The result is unsigned and allows arbitrary complex outgoing monopole. It applies to each smaller native radius, including 2.24 and 2.25, by testing the enclosing disk of radius 2.27. The reflected statement holds for the lower graph. The larger polygon is independently known to contain all candidates through radius 2.25. At radius 2.27 the result proved here concerns the displayed contact region. [Larger polygon](253-three-modes.md) A uniqueness endpoint also requires the complementary graph and polygon guards and an enclosing two-mode region. [Spline](237-native-radius.md) · [Contact and projective test](254-rear-projective.md)

## Nominal minimization with a common monopole

Compute the positive-order completion through order 24 using midpoints of point enclosures, retaining all three real homogeneous coordinates \(h=(1,\Re(b_0-c),\Im(b_0-c))\), with \(c=-9/8-3i/8\). For 187 optical/phase choices let \(H_j\) denote the resulting numerical symmetric matrices. For each sampled position and curvature solve the epigraph problem
\[
 \min_{h,t} t,\qquad h^th=1,\quad h^tH_jh\le t\quad(1\le j\le187).
\]
Three local constrained minimizations start from the best direction in each of the three projective charts of a \(25\)-by-\(25\) direction grid. The code reevaluates all rows at each final normalized vector. Ten abscissas include the one-sided limits at the tight rear knots. At each it tests the left curvature floor, 1 and a set of intermediate curvatures. The smallest observed values are

| Native radius | Abscissa | Curvature parameter | Observed common-monopole value |
|---|---:|---:|---:|
| 2.24 | \(-21/16\) | 0.17168331 | 1.190194 |
| 2.25 | \(-21/16\) | 0.17168331 | 0.971343 |
| 2.27 | \(-5/2\) | 0.05677970 | 0.463770 |

These floating-point values are upper estimates for each finite-bank projective minimum. Angular truncation, the finite sampling in position and curvature, and the local optimizer are used only for selecting witnesses. [Minimization code](258-nominal-minimax.py) · [All 30 site/radius results](258-nominal.tsv)

## Interval exclusion

Ten fixed optical/phase triples suffice for an independent interval proof. The per-row multiplier is a real-affine function of the physical monopole. The proposal solve at a curvature midpoint adds 4% of the Gram diagonal below \(\rho=0.34\) and 20% above. Its accuracy has no bearing on acceptance. The verifier applies the order-24 finite matrices, the geometric tail estimates for all omitted orders, the four-corner graph interpolation error, and a common-row Bernstein test on the three projective charts. At each location and curvature there is a finite family of lower forms with
\[
 \min_{h\ne0}\max_j \frac{h^t H_jh}{h^th}>2^{-12}.
\]
The widened-polygon proof accepted 2,442 spatial tiles and 11,360 curvature intervals, with 936,369 projective chart nodes on accepted tiles. The independent original-\(Q\) verification needed 1,063 tiles, 6,011 curvature intervals and 572,068 chart nodes. [Replay table](258-rear-replay.tsv)

All the boxes start at \(y-Y(x)=0\). Exact polygon caps bound the upper offset and all outward searches include the one-sided curvature at panel endpoints. [Verifier](258-unshifted-rear.py) · [Ten energy rows](258-rear-rows.json) · [Parent interval calculation](254-rear-projective.md)

At the unshifted knot point \((-5/2,Y(-5/2))\) with \(\rho=19/128\), a single finite order-14 rank-two moment satisfies the optical identity in mean and all three wall readings on both atoms. The curvature is strictly above the left panel's floor. With the trace normalization in 251, averaging gives the following upper bounds on the smallest eigenvalue of **every** individual normalized lower matrix: \(-0.39930\) at 2.24, \(-0.63907\) at 2.25 and \(-1.19003\) at 2.27. The strict obstructions persist into the open panel by continuity. The projective test enforces a common rank-one physical monopole across the different rows and yields strict exclusion even there. [Moment argument](251-rear-lift.md) · [Finite coefficient witness](258-moment.json)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/258-nominal-minimax.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/258-unshifted-rear.py --moment
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/258-unshifted-rear.py --all --widen 69/64 --jobs 3
```
