# Separate characteristic paths exclude the moving seventeen-body insertion

For the [physical26 degree-45 insertion](counterexample_moving_seventeen_physical26.json) and the [original band-24 fit](counterexample_moving_seventeen_band24_fit45.json), adding the central solid to its native configuration changes the full far field for every traveling plane wave at positive frequency. The proof includes the printed motions and shapes of all seventeen native solids. It also covers central walls obtained by adding arbitrary real trigonometric polynomials under the perturbation bounds below.

Write $R(t)$ for the physical-radius Laurent polynomial of the central wall, $f=tR$, $g=R/t$. The argument uses $f$ and $\bar g$ as the physical projections. The geometry scale is $15.15242348805328$. In the dimensionless radius, allow all degree-zero through degree-two real coefficient modifications of total absolute sum at most $10^{-4}$, together with any finite-degree modification with real coefficient sum weighted by $3.5^m$ at most $0.0005$. The additions are applied to each printed wall independently.

For walls of this type, a common continuation path from the physical wall to the parameter pole at infinity contradicts a traveling incident wave. The compact-source Hankel layer grows at most polynomially times $\exp(C|t|^N)$, whereas the prescribed incoming plane grows at least as $\exp(c|t|^{N+1})$ on a suitable terminal ray, with $N$ the degree of $R$. The separate paths below establish the required **joint** path, even though one straight radial segment need not keep both projections clear. [Complete outgoing-kernel proof](complex-wall-escape-for-the-band20-doublets.md)

## Exact geometric tests

The rational verifier bounds each native radial graph about its actual translated center. Its degree-ten real Fourier series in the tanh parametrization is bounded on the angular mesh $e^{i\theta}=\pm(1+iq)/(1-iq)$, $q=j/1024$, $-1024\le j\le1024$, using rational arithmetic. Every angle is within $1/1024$ of the mesh and the angular derivative bound is $3$. Monotonicity of tanh and an exponential-series remainder then bound the full physical radius, including the printed uniform logarithmic scaling of each body. Rotations preserve this bound. [Native geometry](counterexample_moving_owner_control.py) · [Rational verifier](counterexample_seventeen_characteristic_escape.py)

| Record | All physical owner radii below | Both projected moduli below on $1\le|t|\le1.3$ | Rational $q$ for the $g$-only ray | Minimum projected modulus on the full outer circle exceeds |
|---|---:|---:|---:|---:|
| physical26 | 0.184029 | 0.329121 | $-24764/100000$ | 688307 |
| band24 fit45 | 0.184024 | 0.329116 | $-7312/100000$ | 30276 |

There are seventeen pairwise disjoint auxiliary disks of any common radius $a\in(0.18415,0.1843)$ about the actual moved centers. They all lie in the annulus $0.82<|x|<1.2$. Both inner-annulus and outer-circle bounds in the table include both permitted perturbations. The outer bound comes from strict dominance by the original degree-45 term on $|t|=3.5$, which also gives windings $46$ and $44$ for $f$ and $g$ about zero on this circle. On $1\le s\le3.5$, $t=s(1-q^2+2iq)/(1+q^2)$, the track $\overline{g(t)}$ is more than $0.1845$ from all moved centers including the allowed low modes. Adding the weighted coefficient perturbation changes that track by less than $3.5(0.0005)/15.15242348805328$, preserving distance $>0.1843$. Reproduce these bounds from the repository root.

~~~sh
python scratchpad/counterexample_seventeen_characteristic_escape.py
~~~

## Why testing the second coordinate alone suffices here

Take a generic auxiliary radius $a$ in the stated interval so all boundary preimages under $f$ and $g$ are regular. The rationals have poles at infinity because the positive winding on $|t|=3.5$ forces the new degree to be at least $45$. No forbidden preimage meets $1\le|t|\le1.3$. Beyond that annulus, the preimages of the different physical coordinate tests are disjoint. For simultaneous hits one would have
$$
 1.69\le |t|^2=|f/g|\le 1.2/0.82<1.47 .
$$
The preimages for distinct owners in each single coordinate are already disjoint by the disjoint disks. Thus the full forbidden boundary outside $|t|=1$ consists of disjoint smooth Jordan curves, each belonging to a **single** owner and a **single** coordinate.

If the seed circle and infinity were separated, there would be a boundary curve $L$ surrounding that circle. Its assigned coordinate $H=f$ or $g$ has zero winding about zero on $L$, since its values lie in an individual off-origin disk (or its conjugate). If $H=f$, this is impossible by the argument principle: $f$ has winding $+1$ on the physical circle and has no poles between that circle and $L$. If $H=g$, then $L$ misses the whole circle $|t|=3.5$ by the outer modulus test. If $L$ encloses that circle, apply the argument principle to the positive winding of $g$ on it. Otherwise the $g$-only ray constructed above crosses $L$, contradicting its certified clearance. Every possible separating curve is excluded. The seed therefore reaches infinity with both coordinates simultaneously clear of the native material.
