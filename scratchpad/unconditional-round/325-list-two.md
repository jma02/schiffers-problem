# A four-candidate bound from one wave at true radius 2.368

Suppose a planar sound-soft obstacle fits in a disk of radius \(2.368/k\). Fix the wavenumber and incident plane wave. At most **four** compact one-sided \(C^{1,\mathrm{Dini}}\) obstacles with connected exterior give its full complex far field. At most three of them have connected material. The disk bounds only the true obstacle. Rivals can have any size and any number of material components.

Scale to \(k=1\). Let \(Q\) be the seven-face polygon with reflected lower faces proposed in [the spectral margin calculation](315-list-two.md). Apply the radius-32 guard at the true radius \(296/125\). Starting inside that disk, two support tests give \(x<10.5\) and \(|y|<7\) on every candidate. These two checks close on 87,282 polar boxes. Then test the upper and axial faces of \((9/8)Q\), using the coarse rectangle and the cones where the corresponding face could realize the largest dilation about the origin. Reflection across the incident axis handles the lower faces. All 15 panels of this stage close, on 144,986 polar boxes through depth six. The disk itself lies inside every face. The maximum-dilation argument therefore places every matching obstacle inside \((9/8)Q\). [Support tests and cone argument](231-list-two.md)

Counting on \(Q\) at threshold \((9/8)^2\) bounds the Dirichlet count on \((9/8)Q\) through one by scaling. The square cut-cell calculation on 18,313 upper-half cells gives at most five even and three odd modes. The comparison tree in [Theorem 1](../../finite_list_short.tex) puts one distinct bounded chamber of a single field in the filled union of the family for each edge of the chosen path. Chambers from growth of the common exterior lie in that filled union; the replacement chambers lie inside original material components. The convex polygon contains this whole union. Each chamber supplies two independent real pressure modes at one and a strictly lower ground state. Thus a path has length at most \(\lfloor8/3\rfloor=2\). A binary tree of that depth has at most four leaves. On connected candidates one path has length at least the number of candidates minus one, giving the separate bound of three.

The complete explicit two-candidate certificate at \(2.367\) also gives a qualitative extension to its right. The checks above give a numerical endpoint for the four-candidate bound. On the undilated \(Q\) the corresponding upper counts are three even and two odd. Certifying all of its wall supports at \(2.368\) would reduce the bound there to two. A separate count gives the same upper counts on \((513/512)Q\), leaving a small allowance for any remaining wall tests. One chamber with three modes can still fit in either of these five-mode enclosures.

To replay the four-candidate proof from the repository root, run

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/325-list-two.py --four-candidates --jobs 12
```

The verifier also accepts a panel index from 0 through 98. Omitting both options requests every stage for the undilated polygon.

At the review checkpoint, 75 of its 99 panels had passed on 670,796 boxes. All 34 panels for the first two dilations had passed. The final enclosure still needed indices 34–40, 59–64, 68–76, 85 and 97 at their original face heights. A five-mode count for the proposed polygon alone cannot certify the two-candidate endpoint.

## Six modes and a second prescribed direction

All 19 panels at the next dilation \(33/32\) also close, on 358,527 further polar boxes through depth eight. The upper counts through \((33/32)^2\) on \(Q\) are four even and two odd. Thus at most six modes through one fit in the smaller enclosure \((33/32)Q\). Use `--six-modes` to replay both enclosing stages and this count.

Each bounded chamber used by the tree meets the line through the disk center parallel to the incident direction. Otherwise the entire chamber would lie in one open half of the symmetric enclosure. Its ground state and two real pressure fields extended by zero into that half and then oddly reflected would span three odd trials with Rayleigh quotient at most one. The odd count is at most two.

In addition, **any two distinct prescribed incident directions identify the obstacle at this radius**, using Theorem 1.1 of the November 2026 preprint of Chen, Long and Zhang. Their Dirichlet multiplicity bounds \(m(\lambda_2)\le3\) and \(m(\lambda_3)\le3\) apply to any bounded connected planar open set, including one with holes or irregular boundary. We use the stated theorem as an external input. [Theorem 1.1, equations (1.3)–(1.4)](https://arxiv.org/pdf/2611.39408#page=3)

If a pair agreed at both directions, the four real pressure fields would lie in the Dirichlet eigenspace at one on a single connected discrepancy component. They are independent by continuation to infinity. For opposite incidences any dependence would make a nonzero standing plane vanish on the obstacle wall, which is impossible for a bounded regular closed solid with interior. The ground state on the discrepancy is simple. By the cited multiplicity bounds the fourfold eigenvalue could first occur only at index four or later, giving at least seven modes through one. Extending their trials and the lower modes by zero contradicts the six-mode enclosure. The same reasoning applies to arbitrary regular closed walls with connected exteriors: the wall tests enclose the native chambers by testing their analytic contacts outside the native disk, and hence enclose the other solid by variational recovery. [Independence for opposite directions](228-simple-agreement.md) · [Variational enclosure and recovery](312-rough-recovery.md)
