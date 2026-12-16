# Signs from the gap to the exterior disk

The [standing wave argument](sign-changes-through-a-surrounding-layer.md) used a small far field. In the [shrinking layer problem](a-thin-layer-with-one-opening.md) the exterior limiting field is instead the total field of a sound-soft disk. We test how much information goes in the reverse direction, from the gap out to that disk.

**Necessary condition.** Use the latter problem at its order 1 and 20 crossing with the same disk inclusions, arbitrary common material in $c-\epsilon_n\le r\le c+\epsilon_n$, $\epsilon_n\to0$, and $Z_1(c)Z_{20}(c)\ne0$. Take two fixed distinct directions, including the possibility of opposites. Let $g_j$ be the radial derivative at $c$ of the complex disk total field for direction $d_j$.

If matches occur for every $n$, there is a real two-dimensional subspace $L\subset\mathbb C^2$ such that for **every** nonzero $(\alpha,\beta)\in L$ the real function
$$
                    \Re(\alpha g_1+\beta g_2)                      \tag{1}
$$
has at least 40 zeros counted with multiplicity. There is no bound on the widths, lengths, or turning of paths through the material layer.

## Proof

The [single-incident result](a-thin-layer-with-one-opening.md), Sections 1–2, gives smooth convergence of the two physical fields $U_{j,n}$ of the smaller configuration on compact subsets of $r>c$ to the corresponding disk fields. The real and imaginary parts of those limiting fields are independent. Indeed a zero real part of a complex combination forces the real incident part to vanish by decay at infinity. The scattered combination would then have zero real part, so be incoming as well as outgoing and hence zero. The complex incident sum would have to vanish on the circle. This is impossible for two distinct directions with nontrivial coefficients since $e^{i(d_1-d_2)\cdot x}$ is nonconstant on the circle. By the same argument and continuation from zero Cauchy data, (1) cannot vanish identically for nonzero coefficients.

For each $n$ use the four real coefficients of $\Re(\alpha U_{1,n}+\beta U_{2,n})$. Impose orthogonality in the moving gap to the two real order-one modes of the limiting gap, extended by their radial formulas. These are two real linear conditions. Select a two-plane in their kernel and pass to a limiting two-plane $L$ by compactness. Fix any unit coefficient vector in $L$ and approximate it by unit vectors on the selected planes. Let $w_n$ be the corresponding real fields. Their gap norms $h_n$ are nonzero for large $n$ by continuation and the nonzero exterior limit.

On compact subsets of $a<r<c$ we have, after extraction,
$$
              w_n/h_n \longrightarrow
                 Z_{20}(r)(A\cos(20\theta)+B\sin(20\theta))
                                                                    \tag{2}
$$
smoothly with $(A,B)\ne(0,0)$. Indeed the gap extensions by zero have a strong $L^2$ limit of norm one by the eigenfunction identity and compactness. The two orthogonality conditions remove order one. The [sequential doubling estimate](planar-doubling-along-fluid-paths.md), Sections 1 and 4, applies before normalization by the nonzero exterior limit. It propagates the normalized convergence from the interior of the gap. The value at $c$ of the right hand side thus has 40 alternating sign intervals.

Fix small $\delta>0$, let $s=c-\delta$, $R=c+\delta$, and take $n$ sufficiently large depending on $\delta$. On $r=s$ select 40 closed disjoint arcs of fixed positive angular length, one strictly inside each interval just found. There $w_n/h_n$ has the indicated sign and modulus at least a fixed $\eta>0$. On the entire inner circle its value and radial derivative are bounded by a fixed constant. These constants are independent of small $\delta$ by (2), with $n$ chosen afterwards.

Every selected arc is attached to a component of $\{w_n\ne0\}$ in $s<r<R$ reaching a nonzero point at $R$. Otherwise restrict $w_n/h_n$ to that component and extend by zero to give $f$. Its outer trace is zero. Testing just as in [the proof of (3)](sign-changes-through-a-surrounding-layer.md) gives
$$
      \int_{s<r<R}(|\nabla f|^2-f^2)\,dx
                  =-\int_{r=s} f\partial_r(w_n/h_n)\,dS=O(1).
$$
On every radial interval $\int_s^R f^2\,dr\le 4\delta^2\int_s^R |f_r|^2\,dr$. Thus for small $\delta$ the left side is at least half the radial energy. By Cauchy–Schwarz on the selected arc $J$ this is at least $s\eta^2 |J|/(4\delta)$ where $|J|$ is its angular length. This contradicts the uniform bound.

The 40 components are distinct. An arc in a single component joining points of two same-sign intervals at the inner circle would separate one of the intervening opposite intervals from the outer circle. This follows by inverting the annulus and using planar separation. Hence 40 disjoint paths to the outer circle preserve the alternating circular order. There are at least 40 zeros on $r=R$.

For fixed $\delta$ the unnormalized traces $w_n(R,\cdot)/\delta$ converge smoothly to the real disk combination there divided by $\delta$. As $\delta\downarrow0$ this last function converges smoothly to (1) by the Dirichlet condition. Take a diagonal sequence. The analytic nonzero limit has at least 40 zeros counted with multiplicity, since near a zero of order $l$ the approximants have at most $l$ distinct zeros by Rolle's theorem, and away from all zeros they eventually have none. This proves the claim.

## Numerical test

At $c=b^2/a\approx34.470972331$, the [experiment](sample_disk_signs.py) uses angular orders through 139 and 4096 points on the circle. For incidence at angle zero the Fourier coefficients used, up to one positive factor, are $i^{|j|-1}/H^{(1)}_{|j|}(c)$ by the disk formula in [Section 1](a-thin-layer-with-one-opening.md). The second direction is rounded to the nearest mesh rotation. We count strict sign switches between successive samples. For 35 common phases and 31 relative phases with unit amplitudes, selected ranges were

| Angle in degrees | Smallest count | Largest count |
| --- | ---: | ---: |
| 60 | 48 | 60 |
| 90 | 46 | 54 |
| 120 | 44 | 48 |
| 150 | 42 | 48 |
| 180 | 42 | 48 |

A second grid with six different amplitude ratios also had smallest count 42 for opposite directions. These are finite samples with floating point Fourier transforms. They give no certified minimum over the coefficient space.

**What worked.** The short radial energy estimate forces **each** sign interval to reach the exterior, even when transmission is very small. Taking the angular order-one kernel before passing to the limit gives an entire two-plane for this test.

**What failed.** The sampled counts already exceed the necessary 40. Transport of the signs of a single real combination at a time gives no numerical contradiction here. It also leaves open how the paths for different coefficient vectors can be arranged simultaneously.
