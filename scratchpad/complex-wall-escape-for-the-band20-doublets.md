# A complex continuation excludes silent doublets near both band-20 insertions

For the native 13-body configurations, **adding either certified nearby band-20 doublet changes the full far field**. This holds for every traveling plane wave of positive frequency. The two central walls are the [degree-18 insertion](counterexample_peripheral_band20_304.json) and the [degree-40 fitted insertion](counterexample_peripheral_band20_304_fit40.json), with their exact mean and quadrupole corrections covered by the [doublet enclosure](exact-doublets-near-the-band16-and-band18-insertions.md). The argument also covers changes in the native obstacles and changes of arbitrarily high finite degree in the central wall, under the geometric bounds below.

The native material may be any admissible sound-soft configuration contained in the thirteen closed disks of radius $0.229744$ centered at the thirteenth roots of unity. The [native parametrization](counterexample_peripheral_shapes.py) uses base radius $0.8\sin(\pi/13)$ and a radial factor bounded above by $1.2$, so every body lies strictly inside its indicated disk.

Write $k_0=12.092744389588$ for the fixed **geometric** scale and $j=j_{1,1}$. Let $j+h(\theta)$ be the printed dimensionless radial graph of the specified central insertion. The new graph may be
$$
 R(e^{i\theta})=[j+h(\theta)+b(\theta)+v(\theta)]/k_0 ,
$$
where $b$ is real of degree at most two with the sum of the absolute values of its real Fourier coefficients at most $10^{-4}$. For the real trigonometric polynomial $v=v_0+\sum_{m\ge1}(v_{c,m}\cos m\theta+v_{s,m}\sin m\theta)$, allow any finite degree with
$$
 |v_0|+\sum_{m\ge1}(|v_{c,m}|+|v_{s,m}|)T^m\le 10^{-3},
 \qquad
 T=\begin{cases}2.8&\text{degree-40 base},\\7&\text{degree-18 base}.\end{cases}
$$
These inequalities preserve positive radius and disjointness from the material disks. In particular the exact doublets supplied by the three-control proof all lie in this class. Resolving more interior eigenfunction coefficients or changing owner shapes inside the stated disks cannot realize a silent wall within this parameter class.

## An exterior access path for both characteristic coordinates

Continue the radial polynomial as a Laurent polynomial in $t$ by $e^{im\theta}=t^m$. Its complexified characteristic coordinates are
$$
 f(t)=tR(t),\qquad g(t)=R(t)/t .
$$
On $|t|=1$, $f=x+iy$ and $g=x-iy$ for the real physical central wall. In the proof the two *projected physical points* are $f(t)$ and $\overline{g(t)}$. Away from the unit circle they generally differ. The union of the thirteen enclosing disks is invariant under conjugation, so testing $g$ against that union suffices as well.

With $v=0$, the [standard-library rational verifier](counterexample_laurent_escape_certificate.py) finds a simultaneous access ray $t=s\xi$, $1\le s\le T$, where $\xi=(1-q^2+2iq)/(1+q^2)$.

| Base wall | $q$ | $T$ | Certified distance of both projections from every disk center, including all allowed $b$ |
|---|---:|---:|---:|
| degree 40 | $-14141/10000$ | $14/5$ | $>0.231$ |
| degree 18 | $-6889/10000$ | $7$ | $>0.231$ |

For $v\ne0$, the additional displacement on this segment is at most $T\,10^{-3}/k_0$ for either projection. Both distances remain greater than $0.2304$. On the **whole circle** $|t|=T$, the positive-degree leading term of the base radial polynomial dominates the sum of the moduli of all its remaining terms, including all permitted $b$ and $v$ on this circle. More precisely the verifier lower-bounds the difference of these moduli divided by $T$ by $2$. Thus $|f|,|g|>2$ there, and the winding numbers of $f,g$ about zero on that circle are respectively $D+1,D-1$, for the base degree $D=40$ or $18$.

To reproduce these strict inequalities from the exact decimal walls, run

~~~sh
python scratchpad/counterexample_laurent_escape_certificate.py
~~~

On each subinterval $[l,u]$, the verifier bounds the variation of each projected Laurent polynomial from its midpoint by the half-length times the coefficientwise bound on its radial derivative. The numerical work consists of rational arithmetic, with explicit enclosures for $j$, the disk centers and each coefficient rounded for midpoint evaluation. The proof covers every parameter of both tracks. At $|t|=T$, the full-angle bound uses the triangle inequality on Laurent coefficients.

### Why additional finite harmonics cannot trap the path beyond $T$

The maps $f,g$ with the chosen $v$ are nonconstant rational maps. Their winding numbers on $|t|=T$ already force the maximum degree $N$ of $R$ to satisfy $N\ge D$. In particular both maps have poles at infinity. Pick a common auxiliary radius $a$ strictly between $0.229744$ and $0.2304$ such that every level set $|f-c|=a$ and $|g-c|=a$, for the thirteen centers $c$, is regular. Only finitely many radii are ruled out by critical values. The resulting preimages in $|t|\ge T$ are compact, with boundary a finite union of smooth simple closed curves wholly in $|t|>T$. The disk preimages for distinct centers of the same coordinate are disjoint because the center spacing is $2\sin(\pi/13)>0.47$. The two coordinates cannot both be in any enclosing disks there. Otherwise
$$
 |f/g|\le (1+a)/(1-a)<2,
 \qquad |f/g|=|t|^2\ge 2.8^2 .
$$
The possible common zeros $f=g=0$ lie outside every enclosing disk.

If the circle $|t|=T$ and infinity belonged to different components of the complement of these preimages, at least one of their disjoint Jordan boundary curves would surround that circle. This follows directly from the decomposition of the plane by finitely many disjoint Jordan curves. Orient that boundary curve $L$ counterclockwise. Its corresponding coordinate $H=f$ or $g$ takes values on a circle $|H-c|=a$ contained in a disk avoiding zero, so its winding along $L$ about zero is zero. Yet $H$ is holomorphic between $|t|=T$ and $L$, and has a positive winding on the inner circle. The argument principle gives
$$
 \operatorname{wind}(H(L),0)=
 \operatorname{wind}(H(T e^{i\theta}),0)
 +\#\{\text{zeros of }H\text{ in the intervening annulus}\}>0.
$$
This proves the claimed access to infinity. For a fixed finite Laurent polynomial, a sufficiently large whole parameter circle and all points outside it already avoid the compact preimages. We can therefore extend the initial straight parameter segment by a finite piecewise smooth path, then an arc to any desired terminal direction, followed by a straight ray to infinity.

## The obstruction for a prescribed incoming plane wave

Suppose the native total field $U$ vanished on the central wall. Equivalently, equality of the full far fields before and after insertion would imply this trace condition by Rellich uniqueness and continuation in the common exterior. Since the central wall and the native obstacles are disjoint, the native outgoing single layer represents $U-e^{ikd\cdot x}$ in a neighborhood of that wall and throughout the native exterior. Its density on the native boundaries is, up to the normal sign, the total Neumann trace. For $C^2$ native boundaries its absolute integral is finite. The harmonic analysis here uses the actual incident frequency $k>0$, independently of the geometric scale $k_0$.

For a physical source $p=p_x+ip_y$, the kernel on the complex wall depends on
$$
 Q_p(t)=(f(t)-p)(g(t)-\bar p).
$$
At the real initial arc this is the positive squared distance to the source. Along the common parameter path just proved, neither factor vanishes for any source. Starting with the physical positive determination, continue $\log Q_p$ along this **same path** for every source. On compact pieces positive separation and bounded length give uniform control of the logarithm, for instance by integrating $Q_p'/Q_p$ with its initial value. Local kernels and their integrals are analytic in the path parameter. The incoming term on the same curve is the entire expression
$$
 I(t)=\exp\!\left(\frac{ik}{2}\big(e^{-i\alpha} f(t)+e^{i\alpha}g(t)\big)\right),
 \qquad d=(\cos\alpha,\sin\alpha).
$$
The analytic total on the curve vanishes on the initial physical arc. Its continuation is zero along the entire selected path by the identity theorem.

Let $c_N\ne0$ denote the highest Laurent coefficient of $R$. Along $t=re^{i\phi}$ at the terminal end,
$$
 f(t)=c_Nt^{N+1}(1+O(r^{-1})),\qquad
 g(t)=c_Nt^{N-1}(1+O(r^{-1})).
$$
Choose $\phi$ so $\Re(i e^{-i\alpha}c_N e^{i(N+1)\phi})>0$. For all sufficiently large $r$, $|I(t)|\ge \exp(c r^{N+1})$ with $c>0$. At the same points $Q_p(t)=c_N^2t^{2N}(1+O(r^{-1}))$ uniformly over native sources. The continued logarithm on this ray has magnitude $O(1+\log r)$, uniformly in $p$. Indeed its imaginary part stays bounded on the compact initial path, and the normalized remainder lies in a fixed disk about one at the tail.

For completeness, the continued outgoing kernel has the form $A_k(Q)+B_k(Q)\log Q$, where $A_k,B_k$ are entire. Their power series are bounded in modulus by
$$
 C_k\sum_{\ell\ge0}(1+\ell)\frac{(k^2|Q|/4)^\ell}{(\ell!)^2}
 \ \le\ C_k(1+\sqrt{|Q|})\exp(k\sqrt{|Q|}).
$$
The first estimate follows from the $J_0,Y_0$ series and $1+1/2+\cdots+1/\ell\le\ell$. For the second, bound the diagonal terms by the full product of two exponential series, and similarly weight one series by $\ell$. This holds on every continued logarithmic determination and avoids any angular restriction on Hankel asymptotics. [Bessel power series](https://dlmf.nist.gov/10.2.E2) · [Neumann logarithmic series](https://dlmf.nist.gov/10.8.E2)

The continued scattered field therefore has magnitude at most a polynomial in $r$ times $\exp(Cr^N)$. It cannot cancel the larger incident term. This contradiction excludes a silent insertion. The general unequal-pole growth argument was established in [the earlier algebraic-wall analysis](algebraic-wall-arcs-and-collapsing-rivals.md). The simultaneous access certificate and its stability under arbitrarily high finite harmonics are the geometric steps specific to these configurations.

The true nearby interior doublet gives two independent interior solutions. The argument rules out any combination whose continuation has the prescribed incoming plane and has all outgoing sources on these native obstacles. It does not locate individual singularities of either interior solution. An infinite non-Laurent analytic limit can have different ends, and convergence in a real $C^2$ norm does not imply the weighted coefficient bound used here.
