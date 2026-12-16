# Prescribed intermediate angles at the crossing of orders 1 and 179

Use the radii and geometrical assumptions of [Theorem 1 on close prescribed waves](two-prescribed-waves-with-no-minimum-angle.md). In particular this concerns two planar sound-soft configurations with central components close to disks of scaled radii $164.509256\ldots$ and $189.642299\ldots$ under parallel inclusions. Common material is allowed anywhere in the thin band about the larger circle, disjoint from the larger central obstacle. Only the full complex patterns for two chosen plane waves are used.

**Theorem.** The conclusion of distinction holds also for angles in a neighborhood of each of the following values,
$$
       30^\circ,\ 45^\circ,\ 60^\circ,\ 90^\circ,
                        120^\circ,\ 135^\circ,\ 150^\circ.
$$
One positive geometric tolerance works for all the indicated neighborhoods. This includes any two orthogonal incident directions.

**Proof.** Rotate the first direction to angle zero. Let $R+iI$ be the normal derivative of its total field for the larger limiting disk, with the same positive factor suppressed as in [the disk calculation](canceling-the-low-mode-with-two-prescribed-waves.md#2-the-coefficient-space-and-the-annulus). For each indicated $\alpha$ the [certificate](check_prescribed_intermediate_angles.py) bounds the number of zeros with multiplicities in a full turn of every nonzero real combination of
$$
                    R(\theta),\quad I(\theta),\quad R(\theta-\alpha).
$$
In the table $(A,\sigma)$ refers to combinations
$$
                (1-x)(A+yB)+x\sigma R(\theta-\alpha),
       \qquad 0\le x\le1,\quad -1\le y\le1
$$
with $B$ the other one of $R,I$. This covers every nonzero coefficient triple up to scaling.

| angle in degrees | $(R,-1)$ | $(R,+1)$ | $(I,-1)$ | $(I,+1)$ |
|---:|---:|---:|---:|---:|
| 30 | 352 | 346 | 349 | 351 |
| 45 | 335 | 346 | 346 | 357 |
| 60 | 326 | 347 | 343 | 347 |
| 90 | 345 | 346 | 354 | 344 |
| 120 | 324 | 329 | 346 | 341 |
| 135 | 320 | 319 | 337 | 352 |
| 150 | 320 | 322 | 337 | 342 |

Here are the details needed to reproduce the bounds. Use the [cubic Bernstein enclosures](two-prescribed-waves-with-no-minimum-angle.md#3-checking-7-including-cancellations) with $N=6144$ and Taylor degree 24. The radius box, Fourier cutoff, tail bounds and outward integer scale are unchanged. The first $N/2+1$ cells have centers from zero through $\pi$. Obtain the rest by reflection since $R,I$ are even. Reflection reverses the four Bernstein coefficients and multiplies them by $(-1)^r$ for derivative order $r$. For $j=0,\ldots,N-1$ use the cell of $R$ with index
$$
                     j-\frac{N\alpha}{2\pi}\pmod{N}
$$
for the third entry, with $\alpha$ in radians. This is an exact integer shift in all seven cases.

Run the [nested Rolle count](canceling-the-low-mode-with-two-prescribed-waves.md#3-certifying-all-combinations-by-rolles-theorem) on this one linear list of cells, combining corresponding Bernstein entries before testing signs as in the cubic calculation. Thus we use the closed interval $[-\pi/N,2\pi-\pi/N]$ and omit adjacency across its cut. Counting a zero at the cut twice can only increase the bound. The code bisects the interval of $y$ unless all orders through ten certify a bound below 358. For each column it prints the number of final intervals, the maximum bound and the largest denominator used. Only the middle entries are tabulated.

Every column passes the strict inequality. In the [low-mode proposition](canceling-the-low-mode-with-two-prescribed-waves.md#1-a-criterion-for-a-general-pair-of-circular-limits) take the three rows above and $M=179$. Canceling the two real order-one modes would leave a solution of pure order 179, with 358 strict sign changes. This contradicts the table and proves distinction on an open neighborhood of each indicated pair. Rotations and reflections give the angular statement. Take the minimum of the seven positive geometric tolerances. $\square$

**What worked.** Exact rotations on the common grid leave just the coefficient intervals to cover. A second run at $N=12288$, Taylor degree 25, scale $2^{128}$ and precisions 830 and 200 bits gave full-turn upper bounds of 350, 357, 348, 352, 350, 351 and 340 in table order.

**What did not suffice.** Direct sign sampling found counts at most 320 on the tested grid but could miss multiple zeros. A preliminary enclosure with 4096 cells and a denominator limit of 256 was inconclusive at 22.5°, 11.25° and 5.625°. The seven neighborhoods proved here have no explicit widths. Even together with the results for [nearby](two-prescribed-waves-with-no-minimum-angle.md) and [nearly opposite](canceling-the-low-mode-with-two-prescribed-waves.md) waves, the proof does not cover every angle.
